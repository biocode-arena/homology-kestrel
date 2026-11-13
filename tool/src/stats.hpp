#pragma once
#include "alphabet.hpp"
#include "align.hpp"
#include <cmath>
#include <vector>
#include <cstdint>
#include <algorithm>

namespace kestrel {

struct QueryStats {
    double lambda_g = STD_LAMBDA_GAPPED;
    double K_g      = STD_K_GAPPED;
    double H_g      = STD_H_GAPPED;
    double eff_qlen = 100.0;
};

// Solve exact Karlin-Altschul ungapped lambda for a specific query profile:
// (1 / valid_cols) * sum_{j} sum_{a=0..19} BG_FREQ[a] * exp(lambda * prof[a, j]) = 1
inline double solve_ungapped_lambda(const int8_t* aa_major_prof, int q_len) {
    if (q_len <= 0) return STD_LAMBDA_UNGAPPED;

    // Check average expected score < 0
    double exp_sc = 0.0;
    int valid_cols = 0;
    for (int j = 0; j < q_len; ++j) {
        double col_e = 0.0;
        int max_c = -100;
        for (int a = 0; a < NUM_AA; ++a) {
            int sc = aa_major_prof[a * q_len + j];
            col_e += BG_FREQ[a] * sc;
            if (sc > max_c) max_c = sc;
        }
        if (max_c > 0) {
            exp_sc += col_e;
            ++valid_cols;
        }
    }
    if (valid_cols == 0 || exp_sc >= -1e-4) {
        return STD_LAMBDA_UNGAPPED;
    }

    double lo = 0.01 / SCORE_SCALE;
    double hi = 1.20 / SCORE_SCALE;
    for (int iter = 0; iter < 36; ++iter) {
        double mid = 0.5 * (lo + hi);
        double ex_tbl[64]; // sc in [-16, 47]
        for (int s = -16; s <= 47; ++s) {
            ex_tbl[s + 16] = std::exp(mid * static_cast<double>(s));
        }
        double sum = 0.0;
        for (int j = 0; j < q_len; ++j) {
            int max_c = -100;
            double csum = 0.0;
            for (int a = 0; a < NUM_AA; ++a) {
                int sc = std::clamp(static_cast<int>(aa_major_prof[a * q_len + j]), -16, 47);
                if (sc > max_c) max_c = sc;
                csum += BG_FREQ[a] * ex_tbl[sc + 16];
            }
            if (max_c > 0) sum += csum;
        }
        double f = sum / static_cast<double>(valid_cols);
        if (f > 1.0) hi = mid;
        else         lo = mid;
    }
    return 0.5 * (lo + hi);
}

// Pre-generated random null sequences (256 sequences of length 200 drawn from BG_FREQ)
// Used for fast HMMER3-style per-query empirical Gumbel calibration (~25 us per query!)
struct NullCalibrationBank {
    static constexpr int N_SEQS = 256;
    static constexpr int SEQ_LEN = 200;
    std::vector<uint8_t> seqs; // N_SEQS * SEQ_LEN

    NullCalibrationBank() : seqs(N_SEQS * SEQ_LEN) {
        double cdf[NUM_AA];
        double s = 0.0;
        for (int a = 0; a < NUM_AA; ++a) {
            s += BG_FREQ[a];
            cdf[a] = s;
        }
        cdf[NUM_AA - 1] = 1.0;

        uint64_t rng = 0x9E3779B97F4A7C15ULL;
        auto next_u01 = [&]() -> double {
            rng ^= rng >> 12;
            rng ^= rng << 25;
            rng ^= rng >> 27;
            uint64_t v = rng * 2685821657736338717ULL;
            return (v >> 11) * (1.0 / 9007199254740992.0);
        };

        for (int i = 0; i < N_SEQS * SEQ_LEN; ++i) {
            double u = next_u01();
            int a = 0;
            while (a < NUM_AA - 1 && u > cdf[a]) ++a;
            seqs[i] = static_cast<uint8_t>(a);
        }
    }
};

inline QueryStats calibrate_query_gumbel(
    const int8_t* aa_major_prof,
    const StripedQueryProfile& qp,
    const NullCalibrationBank& null_bank,
    AlignWorkspace& ws
) {
    QueryStats qs;
    const int q_len = qp.q_len;
    if (q_len <= 0) return qs;

    // 1. Analytical ungapped lambda -> proportional gapped lambda prior
    double lambda_u = solve_ungapped_lambda(aa_major_prof, q_len);
    double prior_lambda_g = STD_LAMBDA_GAPPED * (lambda_u / STD_LAMBDA_UNGAPPED);
    prior_lambda_g = std::clamp(prior_lambda_g, 0.06, 0.30);

    // 2. Empirical gapped Smith-Waterman simulation on 256 random sequences of length 200
    double sum_s = 0.0;
    double sum_s2 = 0.0;
    for (int r = 0; r < NullCalibrationBank::N_SEQS; ++r) {
        const uint8_t* rseq = null_bank.seqs.data() + r * NullCalibrationBank::SEQ_LEN;
        int sc = sw_avx2(qp, rseq, NullCalibrationBank::SEQ_LEN, ws);
        double dsc = static_cast<double>(sc);
        sum_s  += dsc;
        sum_s2 += dsc * dsc;
    }
    double mean_s = sum_s / NullCalibrationBank::N_SEQS;
    double var_s  = std::max(1.0, (sum_s2 / NullCalibrationBank::N_SEQS) - mean_s * mean_s);

    // Method-of-moments Gumbel scale: pi / sqrt(6 * var)
    constexpr double PI = 3.14159265358979323846;
    constexpr double EULER_GAMMA = 0.5772156649015328606;
    double emp_lambda_g = PI / std::sqrt(6.0 * var_s);
    emp_lambda_g = std::clamp(emp_lambda_g, 0.5 * prior_lambda_g, 1.5 * prior_lambda_g);

    // Shrink empirical lambda toward analytical prior (65% analytical, 35% empirical) for low variance + gap awareness
    qs.lambda_g = 0.65 * prior_lambda_g + 0.35 * emp_lambda_g;

    // Fit exact Gumbel location mu = mean_s - gamma / lambda_g
    double mu = mean_s - EULER_GAMMA / qs.lambda_g;

    // Effective lengths using edge-effect correction l_edge ~ ln(K * m * n) / H
    double edge = std::min({static_cast<double>(q_len) * 0.5, static_cast<double>(NullCalibrationBank::SEQ_LEN) * 0.5, 28.0});
    double m_eff_sim = std::max(10.0, static_cast<double>(q_len) - edge);
    double n_eff_sim = std::max(10.0, static_cast<double>(NullCalibrationBank::SEQ_LEN) - edge);

    // Since mu = ln(K_g * m_eff_sim * n_eff_sim) / lambda_g:
    double K_est = std::exp(qs.lambda_g * mu) / (m_eff_sim * n_eff_sim);
    qs.K_g = std::clamp(K_est, 0.002, 0.50);
    qs.eff_qlen = std::max(12.0, static_cast<double>(q_len) - 25.0);
    return qs;
}

// Compute database-level E-value and strictly monotonic calibrated bitscore
inline void compute_evalue_and_bitscore(
    int raw_score,
    const QueryStats& qs,
    uint32_t t_len,
    double n_db_seqs,
    double log2_search_space, // log2(n_db_seqs * mean_q_eff * mean_t_eff)
    double& out_evalue,
    double& out_bitscore
) {
    double n_eff = std::max(12.0, static_cast<double>(t_len) - 25.0);
    // log2(K * m' * n' * N_db) - lambda * S / ln(2)
    constexpr double INV_LN2 = 1.4426950408889634074;
    double lambda_bits = qs.lambda_g * INV_LN2 * static_cast<double>(raw_score);
    double log2_space  = std::log2(qs.K_g * qs.eff_qlen * n_eff * n_db_seqs);
    double neg_log2_ev = lambda_bits - log2_space; // = -log2(E)

    // Calibrated bitscore: log2(M_search / E) = log2(M_search) + neg_log2_ev
    out_bitscore = std::max(0.0, log2_search_space + neg_log2_ev);

    if (neg_log2_ev > 950.0) {
        out_evalue = 0.0;
    } else if (neg_log2_ev < -50.0) {
        out_evalue = 1e15;
    } else {
        out_evalue = std::pow(2.0, -neg_log2_ev);
    }
}

} // namespace kestrel
