#include "alphabet.hpp"
#include "fasta.hpp"
#include "seeding.hpp"
#include "align.hpp"
#include "stats.hpp"
#include "pssm.hpp"

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <string>
#include <vector>
#include <unordered_map>
#include <algorithm>
#include <sys/stat.h>
#include <omp.h>

namespace kestrel {

struct Config {
    int seed_weight = -1;          // -1 = auto (5 for compact & medium DBs, 5/57 for ultra-large DBs)
    int num_passes = -1;           // -1 = auto (4 for compact DBs, 3 for multi-million DBs)
    int num_seeds = -1;            // -1 = auto
    int q_step = -1;               // -1 = auto
    int k_nbr = -1;                // -1 = auto
    int strong_k = -1;             // -1 = auto
    int strong_min_sc = -1;        // -1 = auto
    int min_same_dt = -1;          // -1 = auto
    int min_seed_score = -1;       // -1 = auto
    int single_win_trigger = -1;   // -1 = auto
    int ungapped_trigger = -1;     // -1 = auto
    int max_chain_dd = -1;         // -1 = auto (12 for compact DBs, 0 2-slot u64 for large DBs)
    int enable_recip = 1;          // bidirectional sequence-profile fusion when queries overlap DB
    double ug_frac = -1.0;         // fraction of min required gapped score for dynamic ungapped filter
    int short_q_thresh = 75;       // single-seed window rescue active for queries < 75 aa
    double b50_mix = 0.70;         // 30% BLOSUM62 + 70% rescaled BLOSUM50
    double comp_scale = 0.65;      // local compositional bias strength
    double rev_beta = 0.60;        // excess reversed-query alignment subtraction factor
    double rev_c_thresh = 2.8;     // Gumbel scale units above null mu before rev subtraction
    double pssm_evalue_p1 = 1.0e-3;// E-value inclusion threshold in Pass 1 -> Pass 2
    double pssm_evalue_p2 = 5.0e-4;// E-value inclusion threshold in Pass 2 -> Pass 3
    double pssm_evalue_p3 = 3.0e-4;// E-value inclusion threshold in Pass 3 -> Pass 4
    double p2_penalty_bits = 0.38; // mild multiple-testing offset per extra pass
    double max_evalue = 2.0;       // reporting E-value cutoff (preserves AUC1/FDR1, cuts random probe hits)
    double sim_min_ndb = 0.0;      // optional override for scale simulation testing
    uint32_t max_hits_per_query = 4000;
    uint32_t internal_heap_cap = 6000;
    size_t db_chunk_seqs = 250000;
    size_t db_chunk_residues = 100ULL * 1024ULL * 1024ULL;

    void resolve_for_db_size(uint64_t db_bytes) {
        if (db_bytes <= (128ULL << 20)) {
            // Compact / domain DB scale (e.g. ~15k all-against-all)
            if (seed_weight < 0) seed_weight = 5;
            if (num_passes < 0) num_passes = 4;
            if (num_seeds < 0) num_seeds = 2;
            if (q_step < 0) q_step = 1;
            if (k_nbr < 0) k_nbr = (seed_weight == 5) ? 145 : 320;
            if (strong_k < 0) strong_k = (seed_weight == 5) ? 64 : 24;
            if (strong_min_sc < 0) strong_min_sc = 28;
            if (min_same_dt < 0) min_same_dt = 2;
            if (min_seed_score < 0) min_seed_score = (seed_weight == 5) ? 28 : 36;
            if (single_win_trigger < 0) single_win_trigger = 38;
            if (ungapped_trigger < 0) ungapped_trigger = 38;
            if (max_chain_dd < 0) max_chain_dd = 12;
            if (ug_frac < 0.0) ug_frac = 0.33;
        } else if (db_bytes <= (4000ULL << 20)) {
            // Medium full-length DB scale (e.g. ~6.7M proteins, 2h cap)
            if (seed_weight < 0) seed_weight = 5;
            if (num_passes < 0) num_passes = 2;
            if (num_seeds < 0) num_seeds = 2;
            if (q_step < 0) q_step = 2;
            if (k_nbr < 0) k_nbr = (seed_weight == 5) ? 120 : 135;
            if (strong_k < 0) strong_k = 0;
            if (strong_min_sc < 0) strong_min_sc = 42;
            if (min_same_dt < 0) min_same_dt = 2;
            if (min_seed_score < 0) min_seed_score = (seed_weight == 6) ? 38 : 28;
            if (single_win_trigger < 0) single_win_trigger = 50;
            if (ungapped_trigger < 0) ungapped_trigger = 60;
            if (max_chain_dd < 0) max_chain_dd = 0;
            if (ug_frac < 0.0) ug_frac = 0.46;
        } else {
            // Ultra-large full-length DB scale (e.g. ~30.4M proteins, 24h cap)
            if (seed_weight < 0) seed_weight = 5;
            if (num_passes < 0) num_passes = 3;
            if (num_seeds < 0) num_seeds = 2;
            if (q_step < 0) q_step = 1;
            if (k_nbr < 0) k_nbr = (seed_weight == 5) ? 110 : 135;
            if (strong_k < 0) strong_k = 0;
            if (strong_min_sc < 0) strong_min_sc = 43;
            if (min_same_dt < 0) min_same_dt = 2;
            if (min_seed_score < 0) min_seed_score = (seed_weight == 6) ? 38 : 28;
            if (single_win_trigger < 0) single_win_trigger = 52;
            if (ungapped_trigger < 0) ungapped_trigger = 62;
            if (max_chain_dd < 0) max_chain_dd = 0;
            if (ug_frac < 0.0) ug_frac = 0.47;
        }
    }

    static Config from_env(uint64_t db_bytes) {
        Config c;
        if (const char* s = std::getenv("KESTREL_WEIGHT")) c.seed_weight = std::atoi(s);
        if (const char* s = std::getenv("KESTREL_PASSES")) c.num_passes = std::atoi(s);
        if (const char* s = std::getenv("KESTREL_SEEDS")) c.num_seeds = std::atoi(s);
        if (const char* s = std::getenv("KESTREL_Q_STEP")) c.q_step = std::atoi(s);
        if (const char* s = std::getenv("KESTREL_K_NBR")) c.k_nbr = std::atoi(s);
        if (const char* s = std::getenv("KESTREL_STRONG_K")) c.strong_k = std::atoi(s);
        if (const char* s = std::getenv("KESTREL_STRONG_MIN")) c.strong_min_sc = std::atoi(s);
        if (const char* s = std::getenv("KESTREL_SAME_DT")) c.min_same_dt = std::atoi(s);
        if (const char* s = std::getenv("KESTREL_MIN_SEED")) c.min_seed_score = std::atoi(s);
        if (const char* s = std::getenv("KESTREL_SINGLE_WIN")) c.single_win_trigger = std::atoi(s);
        if (const char* s = std::getenv("KESTREL_UNGAPPED")) c.ungapped_trigger = std::atoi(s);
        if (const char* s = std::getenv("KESTREL_CHAIN_DD")) c.max_chain_dd = std::atoi(s);
        if (const char* s = std::getenv("KESTREL_RECIP")) c.enable_recip = std::atoi(s);
        if (const char* s = std::getenv("KESTREL_UG_FRAC")) c.ug_frac = std::atof(s);
        if (const char* s = std::getenv("KESTREL_SHORT_Q")) c.short_q_thresh = std::atoi(s);
        if (const char* s = std::getenv("KESTREL_B50_MIX")) c.b50_mix = std::atof(s);
        if (const char* s = std::getenv("KESTREL_COMP_SCALE")) c.comp_scale = std::atof(s);
        if (const char* s = std::getenv("KESTREL_REV_BETA")) c.rev_beta = std::atof(s);
        if (const char* s = std::getenv("KESTREL_REV_C")) c.rev_c_thresh = std::atof(s);
        if (const char* s = std::getenv("KESTREL_PSSM_EVAL")) {
            c.pssm_evalue_p1 = std::atof(s);
            c.pssm_evalue_p2 = c.pssm_evalue_p1 * 0.5;
            c.pssm_evalue_p3 = c.pssm_evalue_p1 * 0.3;
        }
        if (const char* s = std::getenv("KESTREL_P2_PEN")) c.p2_penalty_bits = std::atof(s);
        if (const char* s = std::getenv("KESTREL_MAX_EVAL")) c.max_evalue = std::atof(s);
        if (const char* s = std::getenv("KESTREL_SIM_NDB")) c.sim_min_ndb = std::atof(s);
        uint64_t eff_bytes = std::max(db_bytes, static_cast<uint64_t>(c.sim_min_ndb * 380.0));
        c.resolve_for_db_size(eff_bytes);
        return c;
    }
};

struct CandidateHit {
    double prelim_neg_log2_ev;
    uint32_t target_len;
    std::string target_id;
};

struct PssmCandidateSeq {
    double prelim_neg_log2_ev;
    std::string target_id;
    std::vector<uint8_t> seq;
};

template <typename T>
struct BoundedMinHeap {
    std::vector<T> items;
    double min_val = -1e9;

    static bool min_cmp(const T& a, const T& b) {
        if (a.prelim_neg_log2_ev != b.prelim_neg_log2_ev) {
            return a.prelim_neg_log2_ev > b.prelim_neg_log2_ev;
        }
        return a.target_id < b.target_id;
    }

    void push_bounded(T&& h, uint32_t cap) {
        if (items.size() < cap) {
            items.push_back(std::move(h));
            if (items.size() == cap) {
                std::make_heap(items.begin(), items.end(), min_cmp);
                min_val = items.front().prelim_neg_log2_ev;
            }
        } else if (h.prelim_neg_log2_ev > min_val) {
            std::pop_heap(items.begin(), items.end(), min_cmp);
            items.back() = std::move(h);
            std::push_heap(items.begin(), items.end(), min_cmp);
            min_val = items.front().prelim_neg_log2_ev;
        }
    }
};

// 16-byte full mini-chaining state for compact DBs
struct alignas(16) QueryHitState {
    uint16_t gen = 0;
    uint8_t  hit_cnt = 0;
    uint8_t  flags = 0;
    int16_t  diag0 = 0;
    uint16_t tpos0 = 0;
    int16_t  diag1 = 32767;
    uint16_t tpos1 = 0;
    int16_t  seg0_sc = -1;
    uint16_t pad = 0;
};
static_assert(sizeof(QueryHitState) == 16, "QueryHitState must be 16 bytes");

struct ThreadHitBuf {
    uint32_t global_qid;
    double prelim_neg_log2_ev;
    uint32_t chunk_tid;
    uint8_t for_pssm;
};

template <int WEIGHT>
void run_batch_stream(
    const std::vector<uint32_t>& batch_qids,
    const SequenceBank& q_bank,
    const std::vector<std::vector<int8_t>>& cur_aa_profs,
    const std::vector<std::vector<uint8_t>>& q_rep_masks,
    const std::vector<StripedQueryProfile>& cur_striped,
    const std::vector<StripedQueryProfile>& cur_rev_striped,
    const std::vector<QueryStats>& cur_stats,
    StreamingFastaReader& db_reader,
    SequenceBank& db_chunk,
    const Config& cfg,
    int pass_num_seeds,
    int pass_q_step,
    int num_threads,
    bool need_pssm_cands,
    double pass_pen,
    double est_min_db_seqs,
    bool count_this_stream,
    bool& db_counted,
    uint64_t& total_db_seqs,
    double& total_db_eff_len,
    std::vector<BoundedMinHeap<CandidateHit>>& q_heaps,
    std::vector<BoundedMinHeap<PssmCandidateSeq>>& q_pssm_heaps,
    double cur_pssm_eval
) {
    const uint32_t n_batch = static_cast<uint32_t>(batch_qids.size());

    std::vector<uint64_t> short_q_bits((n_batch + 63U) / 64U, 0ULL);
    std::vector<uint64_t> batch_pm_off(n_batch + 1, 0ULL);
    std::vector<int32_t>  batch_qlen(n_batch, 0);
    uint64_t tot_pm_bytes = 0;
    for (uint32_t lq = 0; lq < n_batch; ++lq) {
        uint32_t gq = batch_qids[lq];
        int ql = cur_striped[gq].q_len;
        batch_qlen[lq] = ql;
        batch_pm_off[lq] = tot_pm_bytes;
        tot_pm_bytes += static_cast<uint64_t>(ql) * 32ULL;
        if (ql < cfg.short_q_thresh) {
            short_q_bits[lq >> 6] |= (1ULL << (lq & 63U));
        }
    }
    batch_pm_off[n_batch] = tot_pm_bytes;
    std::vector<int8_t> batch_pos_major(tot_pm_bytes);
    for (uint32_t lq = 0; lq < n_batch; ++lq) {
        uint32_t gq = batch_qids[lq];
        const auto& pm = cur_striped[gq].pos_major;
        if (!pm.empty()) {
            std::memcpy(batch_pos_major.data() + batch_pm_off[lq], pm.data(), pm.size());
        }
    }

    const int* soff1  = (WEIGHT == 5) ? K5_SEED1_OFFSETS : (WEIGHT == 57 ? K57_SEED1_OFFSETS : K6_SEED1_OFFSETS);
    const int  sspan1 = (WEIGHT == 5) ? K5_SEED1_SPAN    : (WEIGHT == 57 ? K57_SEED1_SPAN    : K6_SEED1_SPAN);
    const int* soff2  = (WEIGHT == 5) ? K5_SEED2_OFFSETS : (WEIGHT == 57 ? K57_SEED2_OFFSETS : K6_SEED2_OFFSETS);
    const int  sspan2 = (WEIGHT == 5) ? K5_SEED2_SPAN    : (WEIGHT == 57 ? K57_SEED2_SPAN    : K6_SEED2_SPAN);

    QuerySeedIndex<WEIGHT> seed_idx1;
    seed_idx1.build_subset(
        batch_qids, q_bank, cur_aa_profs, q_rep_masks,
        soff1, sspan1, cfg.k_nbr, cfg.min_seed_score, pass_q_step, cfg.strong_k, cfg.strong_min_sc, num_threads, 0
    );

    QuerySeedIndex<WEIGHT> seed_idx2;
    if (pass_num_seeds >= 2) {
        const int phase2 = (pass_q_step >= 2) ? 1 : 0;
        seed_idx2.build_subset(
            batch_qids, q_bank, cur_aa_profs, q_rep_masks,
            soff2, sspan2, cfg.k_nbr, cfg.min_seed_score, pass_q_step, cfg.strong_k, cfg.strong_min_sc, num_threads, phase2
        );
    }

    constexpr double INV_LN2 = 1.4426950408889634074;
    std::vector<float> q_req_base(n_batch, 0.0f);
    std::vector<float> q_inv_lam(n_batch, 5.0f);

    db_reader.rewind();

    while (db_reader.read_chunk(db_chunk, cfg.db_chunk_seqs, cfg.db_chunk_residues)) {
        const uint32_t n_targets = db_chunk.num_seqs;
        if (count_this_stream) {
            total_db_seqs += n_targets;
            double chunk_eff = 0.0;
            for (uint32_t t = 0; t < n_targets; ++t) {
                chunk_eff += std::max(12.0, static_cast<double>(db_chunk.len(t)) - 25.0);
            }
            total_db_eff_len += chunk_eff;
        }

        double known_ndb = db_counted ? static_cast<double>(total_db_seqs)
                                      : std::max(est_min_db_seqs, static_cast<double>(total_db_seqs));
        if (cfg.sim_min_ndb > known_ndb) known_ndb = cfg.sim_min_ndb;

        double prelim_floor = std::log2(known_ndb / cfg.max_evalue) - (db_counted ? 0.1 : 1.5);
        double pssm_prelim_floor = std::log2(known_ndb / std::max(cur_pssm_eval * 6.0, 1e-6)) - 2.0;

        for (uint32_t lq = 0; lq < n_batch; ++lq) {
            uint32_t gq = batch_qids[lq];
            const auto& qs = cur_stats[gq];
            double qf = prelim_floor;
            if (q_heaps[gq].items.size() >= cfg.internal_heap_cap) {
                qf = std::max(qf, q_heaps[gq].min_val);
            }
            double inv_lb = 1.0 / (qs.lambda_g * INV_LN2);
            double log2_km = std::log2(qs.K_g * qs.eff_qlen);
            q_req_base[lq] = static_cast<float>((qf + pass_pen + log2_km) * inv_lb);
            q_inv_lam[lq]  = static_cast<float>(inv_lb);
        }

        std::vector<std::vector<ThreadHitBuf>> tl_hits(num_threads);

        #pragma omp parallel num_threads(num_threads)
        {
            int tid = omp_get_thread_num();
            auto& my_hits = tl_hits[tid];
            my_hits.reserve(8192);

            const bool use_u64_state = (cfg.max_chain_dd <= 0);
            std::vector<QueryHitState> q_state(use_u64_state ? 1U : n_batch);
            // 64-bit 2-diagonal-slot L2-resident state (51 KB for 6,400 queries, zero store-forwarding stalls!):
            // [63..54]=gen10, [53]=sw_done, [52]=has_d1, [51..39]=d0_13, [38..29]=tp0_10, [28..16]=d1_13, [15..6]=tp1_10
            std::vector<uint64_t> q_state_u64(use_u64_state ? n_batch : 1U, 0ULL);
            uint16_t cur_gen = 1;
            uint64_t cur_gen10 = 1ULL;
            std::vector<int32_t> t_kmers1;
            std::vector<int32_t> t_kmers2;
            t_kmers1.reserve(2048);
            t_kmers2.reserve(2048);
            AlignWorkspace ws;

            const uint64_t* sq_bits = short_q_bits.data();
            const int8_t*   pm_base = batch_pos_major.data();
            const uint64_t* pm_off  = batch_pm_off.data();
            const int32_t*  ql_arr  = batch_qlen.data();
            const float*    req_b   = q_req_base.data();
            const float*    inv_l   = q_inv_lam.data();
            uint64_t*       u64_arr = q_state_u64.data();

            #pragma omp for schedule(dynamic, 64)
            for (uint32_t t_idx = 0; t_idx < n_targets; ++t_idx) {
                const uint8_t* t_seq = db_chunk.seq(t_idx);
                const int t_len = static_cast<int>(db_chunk.len(t_idx));
                if (t_len < sspan1) continue;

                if (use_u64_state) {
                    if (++cur_gen10 == 1024ULL) {
                        std::memset(u64_arr, 0, static_cast<size_t>(n_batch) * sizeof(uint64_t));
                        cur_gen10 = 1ULL;
                    }
                } else {
                    if (++cur_gen == 0) {
                        std::memset(q_state.data(), 0, q_state.size() * sizeof(QueryHitState));
                        cur_gen = 1;
                    }
                }

                double n_eff = std::max(12.0, static_cast<double>(t_len) - 25.0);
                double log2_neff = std::log2(n_eff);
                float  f_log2_neff = static_cast<float>(log2_neff);

                auto get_req_ug = [&](uint32_t local_q) -> int {
                    int s_req = static_cast<int>(req_b[local_q] + f_log2_neff * inv_l[local_q]);
                    int dyn_ug = std::min(135, static_cast<int>(cfg.ug_frac * static_cast<double>(s_req)));
                    return std::max(cfg.ungapped_trigger, dyn_ug);
                };

                auto run_gapped_core = [&](uint32_t local_q) {
                    uint32_t global_q = batch_qids[local_q];
                    const auto& qp = cur_striped[global_q];
                    const auto& qs = cur_stats[global_q];

                    int fwd_sc = sw_avx2(qp, t_seq, t_len, ws);
                    double log2_kmn = std::log2(qs.K_g * qs.eff_qlen) + log2_neff;
                    double prelim = qs.lambda_g * INV_LN2 * static_cast<double>(fwd_sc) - log2_kmn - pass_pen;

                    double q_floor = prelim_floor;
                    if (q_heaps[global_q].items.size() >= cfg.internal_heap_cap) {
                        q_floor = std::max(q_floor, q_heaps[global_q].min_val);
                    }
                    if (prelim < q_floor) return;

                    if (cfg.rev_beta > 0.0) {
                        int rev_sc = sw_avx2(cur_rev_striped[global_q], t_seq, t_len, ws);
                        double mu_qt = (log2_kmn / INV_LN2) / qs.lambda_g;
                        double rev_thresh = mu_qt + cfg.rev_c_thresh / qs.lambda_g;
                        if (static_cast<double>(rev_sc) > rev_thresh) {
                            double excess = static_cast<double>(rev_sc) - rev_thresh;
                            int adj_sc = std::max(0, static_cast<int>(std::lround(fwd_sc - cfg.rev_beta * excess)));
                            prelim = qs.lambda_g * INV_LN2 * static_cast<double>(adj_sc) - log2_kmn - pass_pen;
                            if (prelim < q_floor) return;
                        }
                    }

                    uint8_t want_pssm = (need_pssm_cands && prelim >= pssm_prelim_floor) ? 1 : 0;
                    my_hits.push_back({global_q, prelim, t_idx, want_pssm});
                };

                auto run_gapped_candidate = [&](uint32_t local_q, QueryHitState& st) {
                    st.flags |= 1;
                    run_gapped_core(local_q);
                };

                auto check_strong_window_u64 = [&](uint32_t local_q, int qp_pos, int tp) -> bool {
                    int qlen = ql_arr[local_q];
                    const int8_t* pm = pm_base + pm_off[local_q];
                    int w_lo = -std::min({2, qp_pos, tp});
                    int w_hi = std::min({10, qlen - qp_pos, t_len - tp});
                    int win_sc = 0;
                    for (int k = w_lo; k < w_hi; ++k) {
                        win_sc += pm[(static_cast<size_t>(qp_pos + k) << 5) + t_seq[tp + k]];
                    }
                    if (win_sc >= cfg.single_win_trigger) {
                        auto ug = ungapped_extend_raw(pm, qlen, t_seq, t_len, qp_pos, tp, 26);
                        if (ug.score >= get_req_ug(local_q)) {
                            u64_arr[local_q] |= (1ULL << 53);
                            run_gapped_core(local_q);
                            return true;
                        }
                    }
                    return false;
                };

                auto check_strong_window = [&](uint32_t local_q, int qp_pos, int tp, QueryHitState& st) -> bool {
                    int qlen = ql_arr[local_q];
                    const int8_t* pm = pm_base + pm_off[local_q];
                    int w_lo = -std::min({2, qp_pos, tp});
                    int w_hi = std::min({10, qlen - qp_pos, t_len - tp});
                    int win_sc = 0;
                    for (int k = w_lo; k < w_hi; ++k) {
                        win_sc += pm[(static_cast<size_t>(qp_pos + k) << 5) + t_seq[tp + k]];
                    }
                    if (win_sc >= cfg.single_win_trigger) {
                        auto ug = ungapped_extend_raw(pm, qlen, t_seq, t_len, qp_pos, tp);
                        st.seg0_sc = static_cast<int16_t>(std::min(ug.score, 32767));
                        if (ug.score >= get_req_ug(local_q)) {
                            run_gapped_candidate(local_q, st);
                            return true;
                        }
                    }
                    return false;
                };

                auto scan_seed_stream_u64 = [&](const QuerySeedIndex<WEIGHT>& sidx, const int soff[6], int sspan, int seed_num, std::vector<int32_t>& t_kmers) {
                    if (t_len < sspan) return;
                    QuerySeedIndex<WEIGHT>::extract_target_kmers(t_seq, t_len, soff, sspan, t_kmers);
                    const int n_kpos = static_cast<int>(t_kmers.size());
                    const uint32_t* idx_offsets  = sidx.offsets.data();
                    const uint32_t* idx_postings = sidx.postings.data();
                    const int min_same_dt = (cfg.min_same_dt >= 4) ? cfg.min_same_dt : ((seed_num == 2) ? 0 : cfg.min_same_dt);
                    const uint64_t gen_sh = cur_gen10 << 54;

                    for (int tp = 0; tp < n_kpos; ++tp) {
                        if (tp + 16 < n_kpos && t_kmers[tp + 16] >= 0) {
                            __builtin_prefetch(&idx_offsets[t_kmers[tp + 16]], 0, 1);
                        }
                        if (tp + 8 < n_kpos && t_kmers[tp + 8] >= 0) {
                            uint32_t pk = static_cast<uint32_t>(t_kmers[tp + 8]);
                            uint32_t pb = idx_offsets[pk];
                            uint32_t pe = idx_offsets[pk + 1];
                            if (pb < pe) {
                                __builtin_prefetch(&idx_postings[pb], 0, 0);
                                if (pb + 16 < pe) __builtin_prefetch(&idx_postings[pb + 16], 0, 0);
                            }
                        }

                        int32_t km = t_kmers[tp];
                        if (km < 0) continue;
                        uint32_t p_beg = idx_offsets[km];
                        uint32_t p_end = idx_offsets[km + 1];
                        const uint64_t tp10 = static_cast<uint64_t>(tp) & 0x3FFULL;

                        for (uint32_t p = p_beg; p < p_end; ++p) {
                            uint32_t packed  = idx_postings[p];
                            uint32_t local_q = unpack_qid(packed);
                            int      qp_pos  = static_cast<int>(unpack_qpos(packed));
                            uint64_t s       = u64_arr[local_q];
                            uint64_t d13     = static_cast<uint64_t>(qp_pos - tp) & 0x1FFFULL;

                            if ((s >> 54) != cur_gen10) {
                                u64_arr[local_q] = gen_sh | (d13 << 39) | (tp10 << 29);
                                if (__builtin_expect(unpack_strong(packed) || ((sq_bits[local_q >> 6] >> (local_q & 63U)) & 1ULL), 0)) {
                                    check_strong_window_u64(local_q, qp_pos, tp);
                                }
                                continue;
                            }
                            if (s & (1ULL << 53)) continue;

                            uint64_t d0_13 = (s >> 39) & 0x1FFFULL;
                            int raw0 = static_cast<int>((tp10 - ((s >> 29) & 0x3FFULL)) & 0x3FFULL);
                            int adt0 = (raw0 <= 512) ? raw0 : (1024 - raw0);
                            bool same_d = (d13 == d0_13 && adt0 >= min_same_dt && adt0 <= 75);

                            if (!same_d && (s & (1ULL << 52))) {
                                uint64_t d1_13 = (s >> 16) & 0x1FFFULL;
                                if (d13 == d1_13) {
                                    int raw1 = static_cast<int>((tp10 - ((s >> 6) & 0x3FFULL)) & 0x3FFULL);
                                    int adt1 = (raw1 <= 512) ? raw1 : (1024 - raw1);
                                    if (adt1 >= min_same_dt && adt1 <= 75) same_d = true;
                                }
                            }

                            if (__builtin_expect(same_d, 0)) {
                                int qlen = ql_arr[local_q];
                                const int8_t* pm = pm_base + pm_off[local_q];
                                int w_lo = -std::min({2, qp_pos, tp});
                                int w_hi = std::min({8, qlen - qp_pos, t_len - tp});
                                int core_sc = 0;
                                for (int k = w_lo; k < w_hi; ++k) {
                                    core_sc += pm[(static_cast<size_t>(qp_pos + k) << 5) + t_seq[tp + k]];
                                }
                                if (core_sc >= 12) {
                                    auto ug = ungapped_extend_raw(pm, qlen, t_seq, t_len, qp_pos, tp, 26);
                                    if (ug.score >= get_req_ug(local_q)) {
                                        u64_arr[local_q] = s | (1ULL << 53);
                                        run_gapped_core(local_q);
                                        continue;
                                    }
                                }
                            }

                            if (__builtin_expect(unpack_strong(packed) != 0, 0)) {
                                if (check_strong_window_u64(local_q, qp_pos, tp)) {
                                    continue;
                                }
                            }

                            if (d13 != d0_13) {
                                u64_arr[local_q] = gen_sh | (1ULL << 52) | (d13 << 39) | (tp10 << 29) | ((s >> 23) & 0x1FFFFFC0ULL);
                            } else if (adt0 > 20) {
                                u64_arr[local_q] = gen_sh | (d13 << 39) | (tp10 << 29) | (s & ((1ULL << 52) | 0x1FFFFFC0ULL));
                            }
                        }
                    }
                };

                auto scan_seed_stream = [&](const QuerySeedIndex<WEIGHT>& sidx, const int soff[6], int sspan, int seed_num, std::vector<int32_t>& t_kmers) {
                    if (t_len < sspan) return;
                    QuerySeedIndex<WEIGHT>::extract_target_kmers(t_seq, t_len, soff, sspan, t_kmers);
                    const int n_kpos = static_cast<int>(t_kmers.size());
                    const uint32_t* idx_offsets  = sidx.offsets.data();
                    const uint32_t* idx_postings = sidx.postings.data();
                    const int min_same_dt = (cfg.min_same_dt >= 6) ? cfg.min_same_dt : ((seed_num == 2) ? 0 : cfg.min_same_dt);

                    for (int tp = 0; tp < n_kpos; ++tp) {
                        if (tp + 16 < n_kpos && t_kmers[tp + 16] >= 0) {
                            __builtin_prefetch(&idx_offsets[t_kmers[tp + 16]], 0, 1);
                        }
                        if (tp + 8 < n_kpos && t_kmers[tp + 8] >= 0) {
                            uint32_t pk = static_cast<uint32_t>(t_kmers[tp + 8]);
                            uint32_t pb = idx_offsets[pk];
                            if (pb < idx_offsets[pk + 1]) {
                                __builtin_prefetch(&idx_postings[pb], 0, 1);
                            }
                        }

                        int32_t km = t_kmers[tp];
                        if (km < 0) continue;
                        uint32_t p_beg = idx_offsets[km];
                        uint32_t p_end = idx_offsets[km + 1];

                        for (uint32_t p = p_beg; p < p_end; ++p) {
                            uint32_t packed  = idx_postings[p];
                            uint32_t local_q = unpack_qid(packed);
                            int      qp_pos  = static_cast<int>(unpack_qpos(packed));

                            QueryHitState& st = q_state[local_q];
                            if (st.gen == cur_gen && st.flags) continue;

                            int diag = std::clamp(qp_pos - tp, -32760, 32760);

                            if (st.gen != cur_gen) {
                                st.gen     = cur_gen;
                                st.hit_cnt = 1;
                                st.flags   = 0;
                                st.diag0   = static_cast<int16_t>(diag);
                                st.tpos0   = static_cast<uint16_t>(std::min(tp, 65535));
                                st.diag1   = 32767;
                                st.seg0_sc = -1;

                                if (__builtin_expect(unpack_strong(packed) || ((sq_bits[local_q >> 6] >> (local_q & 63U)) & 1ULL), 0)) {
                                    check_strong_window(local_q, qp_pos, tp, st);
                                }
                                continue;
                            }

                            if (st.hit_cnt < 255) ++st.hit_cnt;
                            int adt0 = std::abs(tp - static_cast<int>(st.tpos0));
                            int adt1 = (st.diag1 != 32767) ? std::abs(tp - static_cast<int>(st.tpos1)) : 0;
                            bool same_d0 = (diag == st.diag0 && adt0 >= min_same_dt && adt0 <= 75);
                            bool same_d1 = (st.diag1 != 32767 && diag == st.diag1 && adt1 >= min_same_dt && adt1 <= 75);

                            if (same_d0 || same_d1) {
                                int qlen = ql_arr[local_q];
                                const int8_t* pm = pm_base + pm_off[local_q];
                                auto ug = ungapped_extend_raw(pm, qlen, t_seq, t_len, qp_pos, tp);
                                if (ug.score >= get_req_ug(local_q)) {
                                    run_gapped_candidate(local_q, st);
                                    continue;
                                }
                            }

                            const int max_dd = cfg.max_chain_dd;
                            constexpr int MAX_CHAIN_ADT = (WEIGHT == 5) ? 85 : 62;
                            int ref_diag = 32767, ref_tpos = 0;
                            if (max_dd > 0) {
                                int dd0 = std::abs(diag - static_cast<int>(st.diag0));
                                if (dd0 >= 1 && dd0 <= max_dd && adt0 >= 3 && adt0 <= MAX_CHAIN_ADT) {
                                    ref_diag = st.diag0;
                                    ref_tpos = st.tpos0;
                                } else if (st.diag1 != 32767) {
                                    int dd1 = std::abs(diag - static_cast<int>(st.diag1));
                                    if (dd1 >= 1 && dd1 <= max_dd && adt1 >= 3 && adt1 <= MAX_CHAIN_ADT) {
                                        ref_diag = st.diag1;
                                        ref_tpos = st.tpos1;
                                    }
                                }
                            }

                            if (ref_diag != 32767) {
                                int ref_qpos = ref_diag + ref_tpos;
                                int qa = (tp >= ref_tpos) ? ref_qpos : qp_pos;
                                int ta = (tp >= ref_tpos) ? ref_tpos : tp;
                                int qb = (tp >= ref_tpos) ? qp_pos   : ref_qpos;
                                int tb = (tp >= ref_tpos) ? tp       : ref_tpos;

                                if (qb - qa >= 3 && tb - ta >= 3 && qa >= 0 && qb < ql_arr[local_q] && tb < t_len) {
                                    int qlen = ql_arr[local_q];
                                    const int8_t* pm = pm_base + pm_off[local_q];
                                    int req_ug = get_req_ug(local_q);

                                    auto ug_cur = ungapped_extend_raw(pm, qlen, t_seq, t_len, qp_pos, tp);
                                    if (ug_cur.score >= req_ug) {
                                        run_gapped_candidate(local_q, st);
                                        continue;
                                    }
                                    if (ug_cur.score >= 22) {
                                        int oa_q = (tp >= ref_tpos) ? qa : qb;
                                        int oa_t = (tp >= ref_tpos) ? ta : tb;
                                        auto ug_oth = ungapped_extend_raw(pm, qlen, t_seq, t_len, oa_q, oa_t);
                                        const auto& ug_lo = (tp >= ref_tpos) ? ug_oth : ug_cur;
                                        const auto& ug_hi = (tp >= ref_tpos) ? ug_cur : ug_oth;
                                        int best_ug = std::max(ug_lo.score, ug_hi.score);
                                        if (ug_lo.score > 0 && ug_hi.q_start > ug_lo.q_end && ug_hi.t_start > ug_lo.t_end) {
                                            int dq = ug_hi.q_start - ug_lo.q_end;
                                            int dt = ug_hi.t_start - ug_lo.t_end;
                                            int indel = std::abs(dq - dt);
                                            int chain_sc = ug_lo.score + ug_hi.score - (GAP_OPEN + GAP_EXT * indel);
                                            if (chain_sc > best_ug) best_ug = chain_sc;
                                        }
                                        if (best_ug >= req_ug) {
                                            run_gapped_candidate(local_q, st);
                                            continue;
                                        }
                                    }
                                }
                            }

                            if (__builtin_expect(unpack_strong(packed) != 0, 0)) {
                                if (check_strong_window(local_q, qp_pos, tp, st)) {
                                    continue;
                                }
                            }

                            if (diag != st.diag0) {
                                st.diag1 = st.diag0;
                                st.tpos1 = st.tpos0;
                                st.diag0 = static_cast<int16_t>(diag);
                                st.tpos0 = static_cast<uint16_t>(std::min(tp, 65535));
                                st.seg0_sc = -1;
                            } else if (adt0 > 20) {
                                st.tpos0 = static_cast<uint16_t>(std::min(tp, 65535));
                                st.seg0_sc = -1;
                            }
                        }
                    }
                };

                if (use_u64_state) {
                    scan_seed_stream_u64(seed_idx1, soff1, sspan1, 1, t_kmers1);
                    if (pass_num_seeds >= 2) {
                        scan_seed_stream_u64(seed_idx2, soff2, sspan2, 2, t_kmers2);
                    }
                } else {
                    scan_seed_stream(seed_idx1, soff1, sspan1, 1, t_kmers1);
                    if (pass_num_seeds >= 2) {
                        scan_seed_stream(seed_idx2, soff2, sspan2, 2, t_kmers2);
                    }
                }
            }
        }

        // Sharded lock-free merge into per-query heaps
        #pragma omp parallel num_threads(num_threads)
        {
            int shard = omp_get_thread_num();
            for (int t = 0; t < num_threads; ++t) {
                for (const auto& h : tl_hits[t]) {
                    if (static_cast<int>(h.global_qid % num_threads) != shard) continue;
                    CandidateHit ch;
                    ch.prelim_neg_log2_ev = h.prelim_neg_log2_ev;
                    ch.target_len         = db_chunk.len(h.chunk_tid);
                    ch.target_id          = db_chunk.name(h.chunk_tid);
                    q_heaps[h.global_qid].push_bounded(std::move(ch), cfg.internal_heap_cap);

                    if (h.for_pssm) {
                        PssmCandidateSeq pcs;
                        pcs.prelim_neg_log2_ev = h.prelim_neg_log2_ev;
                        pcs.target_id          = db_chunk.name(h.chunk_tid);
                        const uint8_t* ts      = db_chunk.seq(h.chunk_tid);
                        uint32_t tl            = db_chunk.len(h.chunk_tid);
                        pcs.seq.assign(ts, ts + tl);
                        q_pssm_heaps[h.global_qid].push_bounded(std::move(pcs), 112U);
                    }
                }
            }
        }
    }

    if (count_this_stream) {
        db_counted = true;
    }
}

} // namespace kestrel

int main(int argc, char** argv) {
    using namespace kestrel;

    if (argc == 2 && std::strcmp(argv[1], "--self-test") == 0) {
        NullCalibrationBank bank;
        AlignWorkspace ws;
        int mismatches = 0;
        for (int q = 0; q < 40; ++q) {
            int qlen = 25 + q * 9;
            std::vector<uint8_t> qseq(qlen);
            for (int i = 0; i < qlen; ++i) qseq[i] = bank.seqs[(q * 37 + i) % bank.seqs.size()];
            std::vector<int8_t> prof;
            compute_query_bias_and_profile(qseq.data(), qlen, 0.65, 0.70, prof);
            if (q % 5 == 0) {
                for (auto& v : prof) v = static_cast<int8_t>(std::clamp(v * 2, -15, 30));
            }
            std::vector<uint8_t> goe(qlen, GAP_OE);
            for (int i = 0; i < qlen; ++i) goe[i] = static_cast<uint8_t>(18 + ((q + i) % 9));
            StripedQueryProfile qp;
            qp.build(prof.data(), qlen, goe.data());
            for (int t = 0; t < 30; ++t) {
                int tlen = 20 + t * 11;
                std::vector<uint8_t> tseq(tlen);
                if (t == 0) {
                    tseq = qseq;
                    tlen = qlen;
                } else {
                    for (int i = 0; i < tlen; ++i) tseq[i] = bank.seqs[(t * 53 + i) % bank.seqs.size()];
                }
                int s_ref = sw_scalar(qp, tseq.data(), tlen);
                int s_simd = sw_avx2(qp, tseq.data(), tlen, ws);
                std::vector<uint8_t> msa;
                auto tb = sw_traceback(qp, qseq.data(), tseq.data(), tlen, msa);
                if (s_ref != s_simd || s_ref != tb.score) {
                    std::fprintf(stderr, "MISMATCH q=%d t=%d: scalar=%d avx2=%d tb=%d\n",
                                 q, t, s_ref, s_simd, tb.score);
                    ++mismatches;
                }
            }
        }
        std::printf("Self-test complete: %d mismatches.\n", mismatches);
        return mismatches == 0 ? 0 : 1;
    }

    if (argc < 5) {
        std::fprintf(stderr, "Usage: %s <queries.faa> <db.faa> <out.tsv> <threads>\n", argv[0]);
        return 1;
    }

    const std::string queries_path = argv[1];
    const std::string db_path      = argv[2];
    const std::string out_path     = argv[3];
    const int num_threads          = std::max(1, std::atoi(argv[4]));
    omp_set_num_threads(num_threads);

    struct stat db_st{};
    uint64_t db_file_bytes = 0;
    if (stat(db_path.c_str(), &db_st) == 0 && db_st.st_size > 0) {
        db_file_bytes = static_cast<uint64_t>(db_st.st_size);
    }
    const Config cfg = Config::from_env(db_file_bytes);

    SequenceBank q_bank;
    {
        StreamingFastaReader q_reader(queries_path);
        q_reader.read_chunk(q_bank, 10000000ULL, 1000000000ULL);
    }
    const uint32_t n_queries = q_bank.num_seqs;
    if (n_queries == 0) {
        std::fprintf(stderr, "Error: no sequences in %s\n", queries_path.c_str());
        return 1;
    }

    std::vector<std::vector<int8_t>> cur_aa_profs(n_queries);
    std::vector<std::vector<uint8_t>> cur_gap_oes(n_queries);
    std::vector<std::vector<int8_t>> pass1_aa_profs(n_queries);
    std::vector<std::vector<uint8_t>> q_rep_masks(n_queries);
    std::vector<StripedQueryProfile> cur_striped(n_queries);
    std::vector<StripedQueryProfile> cur_rev_striped(n_queries);
    std::vector<QueryStats> cur_stats(n_queries);
    std::vector<QueryStats> pass1_stats(n_queries);

    std::vector<std::vector<MsaAlignmentRow>> q_msa_archive(n_queries);
    std::vector<std::vector<std::string>> q_msa_seen_ids(n_queries);

    NullCalibrationBank null_bank;

    auto build_striped_and_calibrate = [&](const std::vector<uint32_t>& qids) {
        const size_t n_act = qids.size();
        #pragma omp parallel num_threads(num_threads)
        {
            AlignWorkspace ws;
            std::vector<int8_t> rev_prof;
            std::vector<uint8_t> rev_goe;

            #pragma omp for schedule(dynamic, 8)
            for (size_t idx = 0; idx < n_act; ++idx) {
                uint32_t q = qids[idx];
                int len = static_cast<int>(q_bank.len(q));
                const uint8_t* goe_ptr = cur_gap_oes[q].empty() ? nullptr : cur_gap_oes[q].data();
                cur_striped[q].build(cur_aa_profs[q].data(), len, goe_ptr);

                rev_prof.resize(static_cast<size_t>(ALPHA_SIZE) * len);
                for (int a = 0; a < ALPHA_SIZE; ++a) {
                    for (int j = 0; j < len; ++j) {
                        rev_prof[a * len + j] = cur_aa_profs[q][a * len + (len - 1 - j)];
                    }
                }
                if (goe_ptr && len > 0) {
                    rev_goe.resize(len);
                    for (int j = 0; j < len; ++j) rev_goe[j] = goe_ptr[len - 1 - j];
                    cur_rev_striped[q].build(rev_prof.data(), len, rev_goe.data());
                } else {
                    cur_rev_striped[q].build(rev_prof.data(), len, nullptr);
                }
                cur_stats[q] = calibrate_query_gumbel(cur_aa_profs[q].data(), cur_striped[q], null_bank, ws);
            }
        }
    };

    std::vector<uint32_t> all_qids(n_queries);
    #pragma omp parallel for schedule(dynamic, 16) num_threads(num_threads)
    for (uint32_t q = 0; q < n_queries; ++q) {
        all_qids[q] = q;
        int len = static_cast<int>(q_bank.len(q));
        const uint8_t* seq = q_bank.seq(q);
        compute_query_bias_and_profile(seq, len, cfg.comp_scale, cfg.b50_mix, cur_aa_profs[q]);
        pass1_aa_profs[q] = cur_aa_profs[q];
        compute_repeat_mask(seq, len, q_rep_masks[q]);
    }
    build_striped_and_calibrate(all_qids);
    pass1_stats = cur_stats;

    std::vector<BoundedMinHeap<CandidateHit>> q_heaps(n_queries);
    std::vector<BoundedMinHeap<PssmCandidateSeq>> q_pssm_heaps(n_queries);
    uint64_t total_db_seqs = 0;
    double total_db_eff_len = 0.0;
    bool db_counted = false;
    double est_min_db_seqs = std::max(50.0, static_cast<double>(db_file_bytes) / 480.0);

    StreamingFastaReader db_reader(db_path);
    SequenceBank db_chunk;
    std::vector<uint32_t> active_qids = all_qids;

    for (int pass = 1; pass <= cfg.num_passes; ++pass) {
        if (active_qids.empty()) break;
        const bool need_pssm_cands = (pass < cfg.num_passes);
        const double pass_pen = (pass == 1) ? 0.0 : cfg.p2_penalty_bits * (pass - 1);
        const double cur_pssm_eval = (pass == 1) ? cfg.pssm_evalue_p1
                                   : (pass == 2) ? cfg.pssm_evalue_p2
                                                 : cfg.pssm_evalue_p3;
        // Adaptive multi-pass seed schedule on multi-million DBs:
        // Pass 1: 2 complementary spaced seeds to seed every family MSA
        // Pass 2: 1 spaced seed at dense q_step=1 on active PSSMs
        // Pass 3: 1 spaced seed at conservation-guided q_step=2 for fast twilight convergence
        int pass_seeds = cfg.num_seeds;
        int pass_q_step = cfg.q_step;
        if (cfg.max_chain_dd <= 0) {
            if (pass >= 2 && pass_seeds > 1 && std::getenv("KESTREL_SEEDS") == nullptr) {
                pass_seeds = 1;
            }
            if (pass >= 3 && std::getenv("KESTREL_Q_STEP") == nullptr) {
                pass_q_step = 2;
            }
        }

        for (size_t b_start = 0; b_start < active_qids.size(); b_start += MAX_Q_BATCH) {
            size_t b_end = std::min(active_qids.size(), b_start + MAX_Q_BATCH);
            std::vector<uint32_t> batch_qids(active_qids.begin() + b_start, active_qids.begin() + b_end);
            bool count_this_stream = (!db_counted && b_start == 0);

            if (cfg.seed_weight == 5) {
                run_batch_stream<5>(
                    batch_qids, q_bank, cur_aa_profs, q_rep_masks,
                    cur_striped, cur_rev_striped, cur_stats, db_reader, db_chunk,
                    cfg, pass_seeds, pass_q_step, num_threads, need_pssm_cands, pass_pen, est_min_db_seqs,
                    count_this_stream, db_counted, total_db_seqs, total_db_eff_len,
                    q_heaps, q_pssm_heaps, cur_pssm_eval
                );
            } else if (cfg.seed_weight == 57) {
                run_batch_stream<57>(
                    batch_qids, q_bank, cur_aa_profs, q_rep_masks,
                    cur_striped, cur_rev_striped, cur_stats, db_reader, db_chunk,
                    cfg, pass_seeds, pass_q_step, num_threads, need_pssm_cands, pass_pen, est_min_db_seqs,
                    count_this_stream, db_counted, total_db_seqs, total_db_eff_len,
                    q_heaps, q_pssm_heaps, cur_pssm_eval
                );
            } else {
                run_batch_stream<6>(
                    batch_qids, q_bank, cur_aa_profs, q_rep_masks,
                    cur_striped, cur_rev_striped, cur_stats, db_reader, db_chunk,
                    cfg, pass_seeds, pass_q_step, num_threads, need_pssm_cands, pass_pen, est_min_db_seqs,
                    count_this_stream, db_counted, total_db_seqs, total_db_eff_len,
                    q_heaps, q_pssm_heaps, cur_pssm_eval
                );
            }
        }

        if (total_db_seqs == 0) break;

        if (pass < cfg.num_passes) {
            double log2_ndb = std::log2(static_cast<double>(total_db_seqs));
            double req_prelim = log2_ndb - std::log2(cur_pssm_eval);
            double orphan_prelim = log2_ndb - std::log2(cur_pssm_eval * 3.5);
            std::vector<uint8_t> has_new_pssm(n_queries, 0);

            #pragma omp parallel for schedule(dynamic, 4) num_threads(num_threads)
            for (size_t idx = 0; idx < active_qids.size(); ++idx) {
                uint32_t q = active_qids[idx];
                auto& p_vec = q_pssm_heaps[q].items;
                if (p_vec.empty()) continue;

                std::sort(p_vec.begin(), p_vec.end(), [](const PssmCandidateSeq& a, const PssmCandidateSeq& b) {
                    if (a.target_id != b.target_id) return a.target_id < b.target_id;
                    return a.prelim_neg_log2_ev > b.prelim_neg_log2_ev;
                });
                std::vector<PssmCandidateSeq> uniq;
                std::vector<PssmCandidateSeq> orphan_cands;
                uniq.reserve(p_vec.size());
                const char* qname = q_bank.name(q);
                std::string prev_tid;
                for (size_t i = 0; i < p_vec.size(); ++i) {
                    if (!prev_tid.empty() && p_vec[i].target_id == prev_tid) continue;
                    prev_tid = p_vec[i].target_id;
                    if (prev_tid == qname) continue;
                    if (p_vec[i].prelim_neg_log2_ev >= req_prelim) {
                        uniq.push_back(std::move(p_vec[i]));
                    } else if (pass == 1 && q_msa_archive[q].empty() && p_vec[i].prelim_neg_log2_ev >= orphan_prelim) {
                        orphan_cands.push_back(std::move(p_vec[i]));
                    }
                }
                q_pssm_heaps[q].items.clear();
                q_pssm_heaps[q].min_val = -1e9;

                bool using_orphan_bridge = false;
                if (uniq.empty() && pass == 1 && q_msa_archive[q].empty() && !orphan_cands.empty()) {
                    std::sort(orphan_cands.begin(), orphan_cands.end(), [](const PssmCandidateSeq& a, const PssmCandidateSeq& b) {
                        return a.prelim_neg_log2_ev > b.prelim_neg_log2_ev;
                    });
                    if (orphan_cands.size() > 3) orphan_cands.resize(3);
                    uniq = std::move(orphan_cands);
                    using_orphan_bridge = true;
                }
                if (uniq.empty()) continue;

                std::sort(uniq.begin(), uniq.end(), [](const PssmCandidateSeq& a, const PssmCandidateSeq& b) {
                    return a.prelim_neg_log2_ev > b.prelim_neg_log2_ev;
                });

                int q_len = static_cast<int>(q_bank.len(q));
                const uint8_t* q_seq = q_bank.seq(q);
                auto& archive = q_msa_archive[q];
                auto& seen_ids = q_msa_seen_ids[q];
                int added_this_pass = 0;
                const size_t pass_cap = (pass == 1) ? 80U : (pass == 2 ? 150U : 200U);

                for (const auto& cand : uniq) {
                    if (archive.size() >= pass_cap) break;
                    if (std::find(seen_ids.begin(), seen_ids.end(), cand.target_id) != seen_ids.end()) {
                        continue;
                    }
                    MsaAlignmentRow row;
                    row.score_key = cand.prelim_neg_log2_ev + ((pass == 1 && !using_orphan_bridge) ? 2.0 : 0.0);
                    auto tb = sw_traceback(cur_striped[q], q_seq, cand.seq.data(), static_cast<int>(cand.seq.size()), row.col_aa);
                    int min_req_len = using_orphan_bridge
                        ? std::min(34, std::max(18, std::min(q_len, static_cast<int>(cand.seq.size())) * 2 / 3))
                        : std::min(22, std::max(10, std::min(q_len, static_cast<int>(cand.seq.size())) / 2));
                    if (tb.aln_len < min_req_len) continue;

                    uint32_t aa_mask = 0;
                    int kept_cols = 0;
                    for (uint8_t c : row.col_aa) {
                        if (c < NUM_AA) {
                            aa_mask |= (1U << c);
                            ++kept_cols;
                        }
                    }
                    int req_distinct_aa = using_orphan_bridge ? 7 : 5;
                    if (__builtin_popcount(aa_mask) < req_distinct_aa || kept_cols < min_req_len) continue;

                    seen_ids.push_back(cand.target_id);
                    archive.push_back(std::move(row));
                    ++added_this_pass;
                }

                if (added_this_pass > 0) {
                    std::stable_sort(archive.begin(), archive.end(), [](const MsaAlignmentRow& a, const MsaAlignmentRow& b) {
                        return a.score_key > b.score_key;
                    });
                    std::vector<int8_t> new_pssm;
                    std::vector<uint8_t> new_goe;
                    if (build_pssm_from_msa(q_seq, q_len, pass1_aa_profs[q], archive, cfg.comp_scale, cfg.b50_mix, new_pssm, new_goe)) {
                        if (new_pssm != cur_aa_profs[q] || new_goe != cur_gap_oes[q]) {
                            cur_aa_profs[q] = std::move(new_pssm);
                            cur_gap_oes[q]  = std::move(new_goe);
                            has_new_pssm[q] = 1;
                        }
                    }
                }
            }

            std::vector<uint32_t> next_active;
            next_active.reserve(active_qids.size());
            for (uint32_t q = 0; q < n_queries; ++q) {
                if (has_new_pssm[q]) next_active.push_back(q);
            }
            active_qids = std::move(next_active);
            if (!active_qids.empty()) {
                build_striped_and_calibrate(active_qids);
            }
        }
    }

    if (total_db_seqs == 0) {
        std::fprintf(stderr, "Error: no sequences in %s\n", db_path.c_str());
        return 1;
    }

    double mean_q_eff = 0.0;
    for (uint32_t q = 0; q < n_queries; ++q) mean_q_eff += pass1_stats[q].eff_qlen;
    mean_q_eff /= static_cast<double>(n_queries);
    double mean_t_eff = total_db_eff_len / static_cast<double>(total_db_seqs);
    double n_db_d     = static_cast<double>(total_db_seqs);
    double log2_ndb   = std::log2(n_db_d);
    double log2_search_space = std::log2(n_db_d * mean_q_eff * mean_t_eff);

    // Deduplicate per-query candidate hits first
    struct DedupHit {
        double neg_log2_ev;
        uint32_t t_qid; // UINT32_MAX if target is not one of the queries
        std::string target_id;
    };
    std::vector<std::vector<DedupHit>> q_dedup(n_queries);

    std::unordered_map<std::string, uint32_t> qname_map;
    if (cfg.enable_recip) {
        qname_map.reserve(static_cast<size_t>(n_queries) * 2U);
        for (uint32_t q = 0; q < n_queries; ++q) {
            qname_map.emplace(q_bank.name(q), q);
        }
    }

    uint64_t total_dedup = 0, overlap_dedup = 0;
    #pragma omp parallel for schedule(dynamic, 16) reduction(+:total_dedup, overlap_dedup) num_threads(num_threads)
    for (uint32_t q = 0; q < n_queries; ++q) {
        auto& raw_vec = q_heaps[q].items;
        if (raw_vec.empty()) continue;

        std::sort(raw_vec.begin(), raw_vec.end(), [](const CandidateHit& a, const CandidateHit& b) {
            if (a.target_id != b.target_id) return a.target_id < b.target_id;
            return a.prelim_neg_log2_ev > b.prelim_neg_log2_ev;
        });

        auto& dv = q_dedup[q];
        dv.reserve(raw_vec.size());
        std::string prev_tid;
        for (size_t i = 0; i < raw_vec.size(); ++i) {
            if (!prev_tid.empty() && raw_vec[i].target_id == prev_tid) continue;
            prev_tid = raw_vec[i].target_id;

            uint32_t tq = UINT32_MAX;
            if (cfg.enable_recip) {
                auto it = qname_map.find(prev_tid);
                if (it != qname_map.end() && q_bank.len(it->second) == raw_vec[i].target_len) {
                    tq = it->second;
                    ++overlap_dedup;
                }
            }
            ++total_dedup;
            dv.push_back({raw_vec[i].prelim_neg_log2_ev - log2_ndb, tq, std::move(raw_vec[i].target_id)});
        }
        std::vector<CandidateHit>().swap(raw_vec);
    }

    // Bidirectional sequence-profile fusion when queries substantially overlap database (e.g. all-against-all search!)
    if (cfg.enable_recip && n_queries >= 500 && total_dedup > 0 && overlap_dedup * 2 >= total_dedup) {
        struct RevEdge {
            uint32_t src_q;
            double neg_log2_ev;
        };
        std::vector<std::vector<RevEdge>> incoming(n_queries);

        #pragma omp parallel num_threads(num_threads)
        {
            int shard = omp_get_thread_num();
            for (uint32_t sq = 0; sq < n_queries; ++sq) {
                for (const auto& h : q_dedup[sq]) {
                    if (h.t_qid == UINT32_MAX || h.t_qid == sq) continue;
                    if (static_cast<int>(h.t_qid % num_threads) != shard) continue;
                    incoming[h.t_qid].push_back({sq, h.neg_log2_ev});
                }
            }
        }

        #pragma omp parallel for schedule(dynamic, 16) num_threads(num_threads)
        for (uint32_t q = 0; q < n_queries; ++q) {
            auto& dv = q_dedup[q];
            auto& inc = incoming[q];
            std::sort(inc.begin(), inc.end(), [](const RevEdge& a, const RevEdge& b) {
                return a.src_q < b.src_q;
            });

            std::vector<uint8_t> inc_used(inc.size(), 0);
            for (auto& h : dv) {
                if (h.t_qid == UINT32_MAX || h.t_qid == q) continue;
                auto it = std::lower_bound(inc.begin(), inc.end(), h.t_qid, [](const RevEdge& e, uint32_t id) {
                    return e.src_q < id;
                });
                if (it != inc.end() && it->src_q == h.t_qid) {
                    inc_used[static_cast<size_t>(it - inc.begin())] = 1;
                    double xf = h.neg_log2_ev;
                    double xr = it->neg_log2_ev;
                    double bonus = 0.0;
                    if (xf > 0.0 && xr > 0.0) {
                        bonus = std::min(1.8, 0.18 * std::min(xf, xr));
                    }
                    h.neg_log2_ev = std::max(xf, xr - 0.6) + bonus;
                } else if (h.neg_log2_ev < 6.5 && q_msa_archive[h.t_qid].size() >= 6) {
                    // Mildly demote marginal one-way hit when target's own rich family PSSM did not reciprocate
                    h.neg_log2_ev -= 0.7;
                }
            }

            // Rescue divergent/orphan query hits found strongly by target's family PSSM (E_rev <= 0.025 -> neg_log2_ev >= 5.32)
            for (size_t i = 0; i < inc.size(); ++i) {
                if (inc_used[i]) continue;
                if (inc[i].neg_log2_ev >= 5.32) {
                    uint32_t tq = inc[i].src_q;
                    dv.push_back({inc[i].neg_log2_ev - 1.4, tq, q_bank.name(tq)});
                }
            }
        }
    }

    FILE* out_fp = std::fopen(out_path.c_str(), "wb");
    if (!out_fp) {
        std::fprintf(stderr, "Error: failed to open output %s\n", out_path.c_str());
        return 1;
    }
    std::vector<char> out_buf(4 * 1024 * 1024);
    std::setvbuf(out_fp, out_buf.data(), _IOFBF, out_buf.size());

    struct FinalHit {
        double bitscore;
        double evalue;
        std::string target_id;
    };

    for (uint32_t q = 0; q < n_queries; ++q) {
        auto& dv = q_dedup[q];
        if (dv.empty()) continue;

        std::vector<FinalHit> finals;
        finals.reserve(dv.size());
        for (size_t i = 0; i < dv.size(); ++i) {
            double neg_log2_ev = dv[i].neg_log2_ev;
            double ev = (neg_log2_ev > 950.0) ? 0.0
                      : (neg_log2_ev < -50.0) ? 1e15
                      : std::pow(2.0, -neg_log2_ev);
            if (ev > cfg.max_evalue) continue;

            double bs = std::max(0.0, log2_search_space + neg_log2_ev);
            bs = std::floor(bs * 10000.0 + 0.5) / 10000.0;
            finals.push_back({bs, ev, std::move(dv[i].target_id)});
        }

        std::sort(finals.begin(), finals.end(), [](const FinalHit& a, const FinalHit& b) {
            if (a.bitscore != b.bitscore) return a.bitscore > b.bitscore;
            if (a.evalue != b.evalue) return a.evalue < b.evalue;
            return a.target_id < b.target_id;
        });

        if (finals.size() > cfg.max_hits_per_query) {
            finals.resize(cfg.max_hits_per_query);
        }

        const char* qname = q_bank.name(q);
        char line_buf[1024];
        double prev_ev = 0.0;
        for (size_t i = 0; i < finals.size(); ++i) {
            double ev = finals[i].evalue;
            if (i > 0 && ev < prev_ev) ev = prev_ev;
            prev_ev = ev;
            int n = std::snprintf(line_buf, sizeof(line_buf), "%s\t%s\t%.4e\t%.4f\n",
                                  qname, finals[i].target_id.c_str(), ev, finals[i].bitscore);
            std::fwrite(line_buf, 1, static_cast<size_t>(n), out_fp);
        }
    }

    std::fclose(out_fp);
    return 0;
}
