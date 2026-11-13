#pragma once
#include "alphabet.hpp"
#include "fasta.hpp"
#include <cstdint>
#include <vector>
#include <algorithm>
#include <omp.h>

namespace kestrel {

// Weight-5 spaced seeds (20^5 = 3,200,000 buckets, 12.8 MB L3-resident offsets — optimal for compact DBs)
constexpr int K5_WEIGHT = 5;
constexpr int K5_SEED1_SPAN = 6;
inline constexpr int K5_SEED1_OFFSETS[6] = {0, 1, 3, 4, 5, 0};          // 110111
constexpr int K5_SEED2_SPAN = 7;
inline constexpr int K5_SEED2_OFFSETS[6] = {0, 2, 3, 5, 6, 0};          // 1011011

// Hybrid 5+1 spaced seeds (20^5 * 7 = 22,400,000 buckets, 89.6 MB offsets — full 5-AA PSSM neighborhood
// + 7-class evolutionary anchor at 6th position: 5.7x sparser postings & 32x fewer random double hits!)
constexpr int K57_SEED1_SPAN = 8;
inline constexpr int K57_SEED1_OFFSETS[6] = {0, 1, 3, 4, 6, 7};         // 1101101c
constexpr int K57_SEED2_SPAN = 9;
inline constexpr int K57_SEED2_OFFSETS[6] = {0, 2, 3, 5, 6, 8};         // 10110110c

// Weight-6 spaced seeds (20^6 = 64,000,000 buckets, 256 MB offsets)
constexpr int K6_WEIGHT = 6;
constexpr int K6_SEED1_SPAN = 8;
inline constexpr int K6_SEED1_OFFSETS[6] = {0, 1, 3, 4, 6, 7};          // 11011011
constexpr int K6_SEED2_SPAN = 9;
inline constexpr int K6_SEED2_OFFSETS[6] = {0, 1, 2, 5, 7, 8};          // 111001011

// 7 canonical evolutionary amino-acid clusters for AA_CHARS = "ARNDCQEGHILKMFPSTWYVX":
// 0:{I,L,M,V}, 1:{A,C,S,T}, 2:{R,Q,H,K}, 3:{N,D,E}, 4:{F,W,Y}, 5:{G}, 6:{P}, 7:X
inline constexpr uint8_t AA_CLUSTER7[ALPHA_SIZE] = {
    1, 2, 3, 3, 1, 2, 3, 5, 2, 0,
    0, 2, 0, 4, 6, 1, 1, 4, 4, 0, 7
};

// Packed posting: [31..18] = local_qid (14 bits, up to 16,384 queries/batch)
//                 [17]     = is_strong (1 bit: top-rank seed at query position)
//                 [16..0]  = q_pos     (17 bits, up to 131,071 aa)
constexpr uint32_t MAX_Q_BATCH = 16384U;
constexpr uint32_t MAX_SEED_QPOS = (1U << 17) - 1U;

inline uint32_t pack_posting(uint32_t local_qid, uint32_t is_strong, uint32_t q_pos) {
    return (local_qid << 18) | ((is_strong & 1U) << 17) | q_pos;
}
inline uint32_t unpack_qid(uint32_t p)    { return p >> 18; }
inline uint32_t unpack_strong(uint32_t p) { return (p >> 17) & 1U; }
inline uint32_t unpack_qpos(uint32_t p)   { return p & MAX_SEED_QPOS; }

struct HalfKmer {
    uint16_t code;
    int16_t sc;
};

struct RawPosting {
    uint32_t kmer;
    uint32_t packed;
};

struct ParetoPair { uint8_t i0, i1; };
struct ParetoTriple { uint8_t i0, i1, i2; };

inline const std::vector<ParetoPair>& get_pareto_pairs() {
    static const auto pairs = []() {
        std::vector<ParetoPair> res;
        constexpr int MAX_K = 600;
        for (int i0 = 0; i0 < NUM_AA; ++i0) {
            for (int i1 = 0; i1 < NUM_AA; ++i1) {
                if ((i0 + 1) * (i1 + 1) > MAX_K) break;
                res.push_back({static_cast<uint8_t>(i0), static_cast<uint8_t>(i1)});
            }
        }
        return res;
    }();
    return pairs;
}

inline const std::vector<ParetoTriple>& get_pareto_triples() {
    static const auto triples = []() {
        std::vector<ParetoTriple> res;
        constexpr int MAX_K = 600;
        for (int i0 = 0; i0 < NUM_AA; ++i0) {
            for (int i1 = 0; i1 < NUM_AA; ++i1) {
                if ((i0 + 1) * (i1 + 1) > MAX_K) break;
                for (int i2 = 0; i2 < NUM_AA; ++i2) {
                    if ((i0 + 1) * (i1 + 1) * (i2 + 1) > MAX_K) break;
                    res.push_back({static_cast<uint8_t>(i0), static_cast<uint8_t>(i1), static_cast<uint8_t>(i2)});
                }
            }
        }
        return res;
    }();
    return triples;
}

// MODE = 5  -> 20^5     = 3,200,000  buckets (64  radix bins of 50,000)
// MODE = 57 -> 20^5 * 7 = 22,400,000 buckets (64  radix bins of 350,000)
// MODE = 6  -> 20^6     = 64,000,000 buckets (256 radix bins of 250,000)
template <int MODE>
struct QuerySeedIndex {
    static_assert(MODE == 5 || MODE == 57 || MODE == 6, "MODE must be 5, 57, or 6");
    static constexpr int CORE_W = (MODE == 6) ? 6 : 5;
    static constexpr int FULL_W = (MODE == 5) ? 5 : 6;
    static constexpr uint32_t NUM_KMERS = (MODE == 5) ? 3200000U : (MODE == 57 ? 22400000U : 64000000U);
    static constexpr uint32_t RADIX_BUCKETS = (MODE == 6) ? 256U : 64U;
    static constexpr uint32_t BUCKET_SPAN = NUM_KMERS / RADIX_BUCKETS;

    std::vector<uint32_t> offsets;
    std::vector<uint32_t> postings;

    void build_subset(
        const std::vector<uint32_t>& active_qids,
        const SequenceBank& q_bank,
        const std::vector<std::vector<int8_t>>& q_profiles,
        const std::vector<std::vector<uint8_t>>& q_rep_masks,
        const int seed_offsets[6],
        int seed_span,
        int k_nbr,
        int min_seed_score,
        int q_step,
        int strong_k,
        int strong_min_sc,
        int num_threads,
        int q_phase = 0
    ) {
        const uint32_t n_batch = static_cast<uint32_t>(active_qids.size());
        const auto& pairs   = get_pareto_pairs();
        const auto& triples = get_pareto_triples();

        uint64_t total_q_res = 0;
        for (uint32_t lq = 0; lq < n_batch; ++lq) total_q_res += q_bank.len(active_qids[lq]);
        size_t est_per_tb = static_cast<size_t>(
            (total_q_res * static_cast<uint64_t>(std::max(1, k_nbr))) /
            (static_cast<uint64_t>(std::max(1, q_step)) * static_cast<uint64_t>(num_threads) * RADIX_BUCKETS)
        ) + 256U;

        std::vector<std::vector<std::vector<RawPosting>>> tl_buckets(
            num_threads, std::vector<std::vector<RawPosting>>(RADIX_BUCKETS)
        );

        #pragma omp parallel num_threads(num_threads)
        {
            int tid = omp_get_thread_num();
            auto& my_buckets = tl_buckets[tid];
            for (uint32_t b = 0; b < RADIX_BUCKETS; ++b) {
                my_buckets[b].reserve(est_per_tb);
            }

            std::vector<HalfKmer> left_cands;
            std::vector<HalfKmer> right_cands;
            left_cands.reserve(600);
            right_cands.reserve(600);

            #pragma omp for schedule(dynamic, 16)
            for (uint32_t local_q = 0; local_q < n_batch; ++local_q) {
                uint32_t q_idx = active_qids[local_q];
                int len = static_cast<int>(q_bank.len(q_idx));
                if (len < seed_span) continue;

                const uint8_t* seq   = q_bank.seq(q_idx);
                const int8_t*  prof  = q_profiles[q_idx].data();
                const uint8_t* rmask = q_rep_masks[q_idx].data();
                int max_pos = std::min(len - seed_span, static_cast<int>(MAX_SEED_QPOS));

                auto pos_max_score = [&](int p) -> int {
                    int ms = 0;
                    for (int r = 0; r < FULL_W; ++r) {
                        int col = p + seed_offsets[r];
                        if (seq[col] >= NUM_AA) return -1000;
                        int best = -128;
                        for (int a = 0; a < NUM_AA; ++a) {
                            int sc = prof[a * len + col];
                            if (sc > best) best = sc;
                        }
                        ms += best;
                    }
                    return ms;
                };

                uint8_t sorted_aa[CORE_W][NUM_AA];
                int16_t sorted_sc[CORE_W][NUM_AA];

                int base_pos = std::min(std::max(0, q_phase), std::max(0, max_pos));
                while (base_pos <= max_pos) {
                    int pos = base_pos;
                    if (q_step == 2 && base_pos + 1 <= max_pos) {
                        int s0 = rmask[base_pos]     ? -500 : pos_max_score(base_pos);
                        int s1 = rmask[base_pos + 1] ? -500 : pos_max_score(base_pos + 1);
                        if (s1 > s0) pos = base_pos + 1;
                        base_pos += 2;
                    } else {
                        base_pos += std::max(1, q_step);
                    }

                    bool has_x = false;
                    for (int r = 0; r < FULL_W; ++r) {
                        if (seq[pos + seed_offsets[r]] >= NUM_AA) {
                            has_x = true;
                            break;
                        }
                    }
                    if (has_x) continue;

                    int pos_k = rmask[pos] ? std::min(k_nbr, 4) : k_nbr;
                    if (pos_k <= 0) continue;

                    uint32_t c7_best = 0, c7_sec = 7;
                    if constexpr (MODE == 57) {
                        int col5 = pos + seed_offsets[5];
                        int cl_max[7] = {-128, -128, -128, -128, -128, -128, -128};
                        for (int a = 0; a < NUM_AA; ++a) {
                            uint8_t c = AA_CLUSTER7[a];
                            int sc = prof[a * len + col5];
                            if (sc > cl_max[c]) cl_max[c] = sc;
                        }
                        // Anchor primary cluster on best profile score (tie-break toward query residue's own cluster)
                        uint8_t q_cl = AA_CLUSTER7[seq[col5]];
                        c7_best = q_cl;
                        int best_v = cl_max[q_cl];
                        for (uint32_t c = 0; c < 7; ++c) {
                            if (cl_max[c] > best_v) {
                                best_v = cl_max[c];
                                c7_best = c;
                            }
                        }
                        int sec_v = -128;
                        for (uint32_t c = 0; c < 7; ++c) {
                            if (c == c7_best) continue;
                            if (cl_max[c] > sec_v) {
                                sec_v = cl_max[c];
                                c7_sec = c;
                            }
                        }
                        // Emit secondary evolutionary cluster on top seeds if profile/PSSM has non-negative support (>= +1 quarter-bit)
                        if (sec_v < 1 || rmask[pos]) {
                            c7_sec = 7;
                        }
                    }

                    int max_sum = 0;
                    for (int r = 0; r < CORE_W; ++r) {
                        int col = pos + seed_offsets[r];
                        uint8_t order[NUM_AA];
                        int16_t scs[NUM_AA];
                        for (int a = 0; a < NUM_AA; ++a) {
                            order[a] = static_cast<uint8_t>(a);
                            scs[a] = static_cast<int16_t>(prof[a * len + col]);
                        }
                        for (int i = 1; i < NUM_AA; ++i) {
                            uint8_t oa = order[i];
                            int16_t sv = scs[i];
                            int j = i - 1;
                            while (j >= 0 && scs[j] < sv) {
                                order[j + 1] = order[j];
                                scs[j + 1] = scs[j];
                                --j;
                            }
                            order[j + 1] = oa;
                            scs[j + 1] = sv;
                        }
                        for (int a = 0; a < NUM_AA; ++a) {
                            sorted_aa[r][a] = order[a];
                            sorted_sc[r][a] = scs[a];
                        }
                        max_sum += scs[0];
                    }

                    if (max_sum < min_seed_score) continue;

                    left_cands.clear();
                    right_cands.clear();

                    if constexpr (CORE_W == 5) {
                        for (const auto& pr : pairs) {
                            if ((pr.i0 + 1) * (pr.i1 + 1) > pos_k) break;
                            uint16_t cL = static_cast<uint16_t>(sorted_aa[0][pr.i0] * 20 + sorted_aa[1][pr.i1]);
                            int16_t  sL = static_cast<int16_t>(sorted_sc[0][pr.i0] + sorted_sc[1][pr.i1]);
                            left_cands.push_back({cL, sL});
                        }
                        for (const auto& tr : triples) {
                            if ((tr.i0 + 1) * (tr.i1 + 1) * (tr.i2 + 1) > pos_k) break;
                            uint16_t cR = static_cast<uint16_t>((sorted_aa[2][tr.i0] * 20 + sorted_aa[3][tr.i1]) * 20 + sorted_aa[4][tr.i2]);
                            int16_t  sR = static_cast<int16_t>(sorted_sc[2][tr.i0] + sorted_sc[3][tr.i1] + sorted_sc[4][tr.i2]);
                            right_cands.push_back({cR, sR});
                        }
                    } else {
                        for (const auto& tr : triples) {
                            if ((tr.i0 + 1) * (tr.i1 + 1) * (tr.i2 + 1) > pos_k) continue;
                            uint16_t cL = static_cast<uint16_t>((sorted_aa[0][tr.i0] * 20 + sorted_aa[1][tr.i1]) * 20 + sorted_aa[2][tr.i2]);
                            int16_t  sL = static_cast<int16_t>(sorted_sc[0][tr.i0] + sorted_sc[1][tr.i1] + sorted_sc[2][tr.i2]);
                            left_cands.push_back({cL, sL});

                            uint16_t cR = static_cast<uint16_t>((sorted_aa[3][tr.i0] * 20 + sorted_aa[4][tr.i1]) * 20 + sorted_aa[5][tr.i2]);
                            int16_t  sR = static_cast<int16_t>(sorted_sc[3][tr.i0] + sorted_sc[4][tr.i1] + sorted_sc[5][tr.i2]);
                            right_cands.push_back({cR, sR});
                        }
                    }

                    auto cmp_desc = [](const HalfKmer& a, const HalfKmer& b) { return a.sc > b.sc; };
                    if (static_cast<int>(left_cands.size()) > pos_k) {
                        std::nth_element(left_cands.begin(), left_cands.begin() + pos_k, left_cands.end(), cmp_desc);
                        left_cands.resize(pos_k);
                    }
                    std::sort(left_cands.begin(), left_cands.end(), cmp_desc);

                    if (static_cast<int>(right_cands.size()) > pos_k) {
                        std::nth_element(right_cands.begin(), right_cands.begin() + pos_k, right_cands.end(), cmp_desc);
                        right_cands.resize(pos_k);
                    }
                    std::sort(right_cands.begin(), right_cands.end(), cmp_desc);

                    const int nL = static_cast<int>(left_cands.size());
                    const int nR = static_cast<int>(right_cands.size());

                    auto count_ge = [&](int thresh, int cap) -> int {
                        int cnt = 0;
                        int r_lim = nR - 1;
                        for (int l = 0; l < nL; ++l) {
                            int need = thresh - left_cands[l].sc;
                            while (r_lim >= 0 && right_cands[r_lim].sc < need) --r_lim;
                            if (r_lim < 0) break;
                            cnt += (r_lim + 1);
                            if (cnt > cap) return cnt;
                        }
                        return cnt;
                    };

                    int lo = min_seed_score;
                    int hi = max_sum + 1;
                    while (lo < hi) {
                        int mid = lo + (hi - lo) / 2;
                        if (count_ge(mid, pos_k) > pos_k) lo = mid + 1;
                        else hi = mid;
                    }
                    int strict_T = lo;

                    int strong_T = max_sum + 1;
                    if (strong_k >= pos_k) {
                        strong_T = std::max(min_seed_score, strong_min_sc);
                    } else if (strong_k > 0 && max_sum >= strong_min_sc) {
                        int slo = std::max(strict_T, strong_min_sc), shi = max_sum + 1;
                        while (slo < shi) {
                            int smid = slo + (shi - slo) / 2;
                            if (count_ge(smid, strong_k) > strong_k) slo = smid + 1;
                            else shi = smid;
                        }
                        strong_T = std::max(slo, strong_min_sc);
                    }

                    int sec_T = max_sum + 1;
                    if constexpr (MODE == 57) {
                        if (c7_sec < 7) {
                            int sec_cap = std::max(8, pos_k / 3);
                            int slo = strict_T, shi = max_sum + 1;
                            while (slo < shi) {
                                int smid = slo + (shi - slo) / 2;
                                if (count_ge(smid, sec_cap) > sec_cap) slo = smid + 1;
                                else shi = smid;
                            }
                            sec_T = slo;
                        }
                    }

                    uint32_t packed_weak   = pack_posting(local_q, 0U, static_cast<uint32_t>(pos));
                    uint32_t packed_strong = pack_posting(local_q, 1U, static_cast<uint32_t>(pos));

                    auto push_core = [&](uint32_t core_kmer, int tot) {
                        uint32_t pk = (tot >= strong_T) ? packed_strong : packed_weak;
                        if constexpr (MODE == 57) {
                            uint32_t km1 = core_kmer * 7U + c7_best;
                            my_buckets[km1 / BUCKET_SPAN].push_back({km1, pk});
                            if (c7_sec < 7 && tot >= sec_T) {
                                uint32_t km2 = core_kmer * 7U + c7_sec;
                                my_buckets[km2 / BUCKET_SPAN].push_back({km2, packed_weak});
                            }
                        } else {
                            my_buckets[core_kmer / BUCKET_SPAN].push_back({core_kmer, pk});
                        }
                    };

                    int emitted = 0;
                    for (int l = 0; l < nL; ++l) {
                        int sL = left_cands[l].sc;
                        if (sL + right_cands[0].sc < strict_T) break;
                        uint32_t base_k = static_cast<uint32_t>(left_cands[l].code) * 8000U;
                        for (int r = 0; r < nR; ++r) {
                            int tot = sL + right_cands[r].sc;
                            if (tot < strict_T) break;
                            push_core(base_k + right_cands[r].code, tot);
                            ++emitted;
                        }
                    }
                    int tie_T = strict_T - 1;
                    if (emitted < pos_k && tie_T >= min_seed_score) {
                        for (int l = 0; l < nL && emitted < pos_k; ++l) {
                            int sL = left_cands[l].sc;
                            if (sL + right_cands[0].sc < tie_T) break;
                            uint32_t base_k = static_cast<uint32_t>(left_cands[l].code) * 8000U;
                            for (int r = 0; r < nR && emitted < pos_k; ++r) {
                                int tot = sL + right_cands[r].sc;
                                if (tot < tie_T) break;
                                if (tot == tie_T) {
                                    push_core(base_k + right_cands[r].code, tot);
                                    ++emitted;
                                }
                            }
                        }
                    }
                }
            }
        }

        std::vector<uint64_t> bucket_totals(RADIX_BUCKETS + 1, 0);
        for (uint32_t b = 0; b < RADIX_BUCKETS; ++b) {
            uint64_t s = 0;
            for (int t = 0; t < num_threads; ++t) {
                s += tl_buckets[t][b].size();
            }
            bucket_totals[b + 1] = bucket_totals[b] + s;
        }

        offsets.assign(NUM_KMERS + 1, 0U);
        postings.resize(bucket_totals[RADIX_BUCKETS]);

        #pragma omp parallel for schedule(dynamic, 1) num_threads(num_threads)
        for (uint32_t b = 0; b < RADIX_BUCKETS; ++b) {
            uint32_t k_start = b * BUCKET_SPAN;
            uint64_t p_base  = bucket_totals[b];

            for (int t = 0; t < num_threads; ++t) {
                for (const auto& rp : tl_buckets[t][b]) {
                    offsets[rp.kmer + 1]++;
                }
            }
            uint32_t running = static_cast<uint32_t>(p_base);
            std::vector<uint32_t> write_cur(BUCKET_SPAN);
            for (uint32_t i = 0; i < BUCKET_SPAN; ++i) {
                uint32_t c = offsets[k_start + i + 1];
                write_cur[i] = running;
                running += c;
                offsets[k_start + i + 1] = running;
            }
            for (int t = 0; t < num_threads; ++t) {
                for (const auto& rp : tl_buckets[t][b]) {
                    uint32_t idx = write_cur[rp.kmer - k_start]++;
                    postings[idx] = rp.packed;
                }
                std::vector<RawPosting>().swap(tl_buckets[t][b]);
            }
        }
        offsets[0] = 0U;
    }

    static inline void extract_target_kmers(
        const uint8_t* seq,
        int len,
        const int seed_offsets[6],
        int seed_span,
        std::vector<int32_t>& out_kmers
    ) {
        int n_pos = len - seed_span + 1;
        if (n_pos <= 0) {
            out_kmers.clear();
            return;
        }
        out_kmers.resize(n_pos);
        for (int i = 0; i < n_pos; ++i) {
            if constexpr (MODE == 5) {
                uint8_t a0 = seq[i + seed_offsets[0]];
                uint8_t a1 = seq[i + seed_offsets[1]];
                uint8_t a2 = seq[i + seed_offsets[2]];
                uint8_t a3 = seq[i + seed_offsets[3]];
                uint8_t a4 = seq[i + seed_offsets[4]];
                if (a0 >= NUM_AA || a1 >= NUM_AA || a2 >= NUM_AA || a3 >= NUM_AA || a4 >= NUM_AA) {
                    out_kmers[i] = -1;
                } else {
                    uint32_t cL = static_cast<uint32_t>(a0) * 20U + a1;
                    uint32_t cR = (static_cast<uint32_t>(a2) * 20U + a3) * 20U + a4;
                    out_kmers[i] = static_cast<int32_t>(cL * 8000U + cR);
                }
            } else if constexpr (MODE == 57) {
                uint8_t a0 = seq[i + seed_offsets[0]];
                uint8_t a1 = seq[i + seed_offsets[1]];
                uint8_t a2 = seq[i + seed_offsets[2]];
                uint8_t a3 = seq[i + seed_offsets[3]];
                uint8_t a4 = seq[i + seed_offsets[4]];
                uint8_t a5 = seq[i + seed_offsets[5]];
                if (a0 >= NUM_AA || a1 >= NUM_AA || a2 >= NUM_AA ||
                    a3 >= NUM_AA || a4 >= NUM_AA || a5 >= NUM_AA) {
                    out_kmers[i] = -1;
                } else {
                    uint32_t cL = static_cast<uint32_t>(a0) * 20U + a1;
                    uint32_t cR = (static_cast<uint32_t>(a2) * 20U + a3) * 20U + a4;
                    uint32_t core = cL * 8000U + cR;
                    out_kmers[i] = static_cast<int32_t>(core * 7U + AA_CLUSTER7[a5]);
                }
            } else {
                uint8_t a0 = seq[i + seed_offsets[0]];
                uint8_t a1 = seq[i + seed_offsets[1]];
                uint8_t a2 = seq[i + seed_offsets[2]];
                uint8_t a3 = seq[i + seed_offsets[3]];
                uint8_t a4 = seq[i + seed_offsets[4]];
                uint8_t a5 = seq[i + seed_offsets[5]];
                if (a0 >= NUM_AA || a1 >= NUM_AA || a2 >= NUM_AA ||
                    a3 >= NUM_AA || a4 >= NUM_AA || a5 >= NUM_AA) {
                    out_kmers[i] = -1;
                } else {
                    uint32_t cL = (static_cast<uint32_t>(a0) * 20U + a1) * 20U + a2;
                    uint32_t cR = (static_cast<uint32_t>(a3) * 20U + a4) * 20U + a5;
                    out_kmers[i] = static_cast<int32_t>(cL * 8000U + cR);
                }
            }
        }
    }
};

} // namespace kestrel
