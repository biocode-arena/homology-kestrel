#pragma once
#include "alphabet.hpp"
#include <vector>
#include <cmath>
#include <cstdint>
#include <algorithm>

namespace kestrel {

struct MsaAlignmentRow {
    double score_key = 0.0;
    std::vector<uint8_t> col_aa; // size q_len, 0..19 or 255 for gap/unaligned
};

// Build a Profile-HMM-inspired PSSM + position-specific gap-open vector in SCORE_SCALE=2 units
inline bool build_pssm_from_msa(
    const uint8_t* q_seq,
    int q_len,
    const std::vector<int8_t>& pass1_aa_prof,
    const std::vector<MsaAlignmentRow>& hits_msa,
    double comp_scale,
    double b50_mix,
    std::vector<int8_t>& out_pssm_prof,
    std::vector<uint8_t>& out_gap_oe
) {
    out_pssm_prof = pass1_aa_prof;
    out_gap_oe.assign(static_cast<size_t>(std::max(1, q_len)), static_cast<uint8_t>(GAP_OE));
    if (q_len <= 0 || hits_msa.empty()) return false;

    std::vector<std::vector<uint8_t>> msa;
    msa.reserve(65);
    {
        std::vector<uint8_t> q_row(q_len, 255);
        for (int j = 0; j < q_len; ++j) {
            if (q_seq[j] < NUM_AA) q_row[j] = q_seq[j];
        }
        msa.push_back(std::move(q_row));
    }

    auto is_redundant = [&](const std::vector<uint8_t>& cand, int max_pct_id) -> bool {
        for (const auto& existing : msa) {
            int shared = 0, ident = 0;
            for (int j = 0; j < q_len; ++j) {
                uint8_t a = cand[j];
                uint8_t b = existing[j];
                if (a < NUM_AA && b < NUM_AA) {
                    ++shared;
                    if (a == b) ++ident;
                }
            }
            if (shared >= 18 && ident * 100 > shared * max_pct_id) {
                return true;
            }
        }
        return false;
    };

    // Tier 1: Diverse representatives (<= 68% pairwise identity) so intermediate homologs are never crowded out
    std::vector<size_t> deferred_close;
    deferred_close.reserve(hits_msa.size());
    for (size_t idx = 0; idx < hits_msa.size(); ++idx) {
        if (msa.size() >= 64) break;
        if (!is_redundant(hits_msa[idx].col_aa, 68)) {
            msa.push_back(hits_msa[idx].col_aa);
        } else {
            deferred_close.push_back(idx);
        }
    }
    // Tier 2: Backfill up to 56 sequences using <= 92% identity if family diversity is narrow
    for (size_t idx : deferred_close) {
        if (msa.size() >= 56) break;
        if (!is_redundant(hits_msa[idx].col_aa, 92)) {
            msa.push_back(hits_msa[idx].col_aa);
        }
    }

    const int n_rows = static_cast<int>(msa.size());
    if (n_rows <= 1) return false;

    // Solve exact ungapped lambda for blended substitution prior
    double lo = 0.05, hi = 0.80;
    for (int it = 0; it < 36; ++it) {
        double mid = 0.5 * (lo + hi);
        double f = 0.0;
        for (int a = 0; a < NUM_AA; ++a)
            for (int b = 0; b < NUM_AA; ++b)
                f += BG_FREQ[a] * BG_FREQ[b] * std::exp(mid * blended_sub_score(a, b, b50_mix));
        if (f > 1.0) hi = mid; else lo = mid;
    }
    const double lambda_u_prior = 0.5 * (lo + hi);
    double exp_s[NUM_AA][NUM_AA];
    for (int a = 0; a < NUM_AA; ++a) {
        for (int b = 0; b < NUM_AA; ++b) {
            exp_s[a][b] = std::exp(lambda_u_prior * blended_sub_score(a, b, b50_mix));
        }
    }

    // Track internal MSA coverage vs internal deletions (distinguishing internal indels from local ends)
    std::vector<int> row_first(n_rows, q_len), row_last(n_rows, -1);
    for (int m = 0; m < n_rows; ++m) {
        for (int j = 0; j < q_len; ++j) {
            if (msa[m][j] < NUM_AA) {
                if (j < row_first[m]) row_first[m] = j;
                if (j > row_last[m])  row_last[m]  = j;
            }
        }
    }

    std::vector<std::array<int, NUM_AA>> col_counts(q_len);
    std::vector<int> col_r(q_len, 0);
    std::vector<int> col_cov(q_len, 0);
    std::vector<int> col_span_rows(q_len, 0); // rows whose [first..last] spans column j
    std::vector<int> col_int_del(q_len, 0);   // rows with an internal deletion at j or j+1

    for (int j = 0; j < q_len; ++j) {
        col_counts[j].fill(0);
        for (int m = 0; m < n_rows; ++m) {
            uint8_t a = msa[m][j];
            if (a < NUM_AA) {
                if (col_counts[j][a] == 0) ++col_r[j];
                ++col_counts[j][a];
                ++col_cov[j];
            }
            if (row_first[m] <= j && j <= row_last[m]) {
                ++col_span_rows[j];
                if (a >= NUM_AA || (j + 1 <= row_last[m] && msa[m][j + 1] >= NUM_AA)) {
                    ++col_int_del[j];
                }
            }
        }
    }

    std::vector<double> raw_pssm(static_cast<size_t>(NUM_AA) * q_len, 0.0);
    std::vector<bool> has_msa_col(q_len, false);

    constexpr int HENIKOFF_WIN = 15;
    constexpr double PSEUDO_BETA = 7.5;

    std::vector<double> weights(n_rows, 0.0);

    for (int j = 0; j < q_len; ++j) {
        if (col_cov[j] <= 1 || q_seq[j] >= NUM_AA) continue;
        has_msa_col[j] = true;

        int w_lo = std::max(0, j - HENIKOFF_WIN);
        int w_hi = std::min(q_len - 1, j + HENIKOFF_WIN);

        double w_sum = 0.0;
        for (int m = 0; m < n_rows; ++m) {
            if (msa[m][j] >= NUM_AA) {
                weights[m] = 0.0;
                continue;
            }
            double w = 0.0;
            int c_cnt = 0;
            for (int c = w_lo; c <= w_hi; ++c) {
                uint8_t a = msa[m][c];
                if (a < NUM_AA && col_r[c] > 0) {
                    w += 1.0 / static_cast<double>(col_r[c] * col_counts[c][a]);
                    ++c_cnt;
                }
            }
            weights[m] = (c_cnt > 0) ? (w / c_cnt) : 1.0;
            w_sum += weights[m];
        }
        if (w_sum <= 0.0) continue;
        for (int m = 0; m < n_rows; ++m) weights[m] /= w_sum;

        constexpr double MIN_QUERY_ANCHOR = 0.12;
        if (weights[0] < MIN_QUERY_ANCHOR) {
            double scale_rest = (1.0 - MIN_QUERY_ANCHOR) / std::max(1e-9, 1.0 - weights[0]);
            weights[0] = MIN_QUERY_ANCHOR;
            for (int m = 1; m < n_rows; ++m) weights[m] *= scale_rest;
        }

        double q_obs[NUM_AA] = {0.0};
        for (int m = 0; m < n_rows; ++m) {
            uint8_t a = msa[m][j];
            if (a < NUM_AA) q_obs[a] += weights[m];
        }

        double r_sum = 0.0;
        int r_cols = 0;
        for (int c = w_lo; c <= w_hi; ++c) {
            if (col_cov[c] > 1) {
                r_sum += static_cast<double>(col_r[c]);
                ++r_cols;
            }
        }
        double n_eff = (r_cols > 0) ? (r_sum / r_cols) : 1.0;
        n_eff = std::clamp(n_eff, 1.0, static_cast<double>(col_cov[j]));
        double alpha = std::max(0.0, n_eff - 1.0);

        double g[NUM_AA];
        double g_sum = 0.0;
        for (int a = 0; a < NUM_AA; ++a) {
            double s = 0.0;
            for (int b = 0; b < NUM_AA; ++b) {
                s += q_obs[b] * exp_s[a][b];
            }
            g[a] = BG_FREQ[a] * s;
            g_sum += g[a];
        }
        if (g_sum > 0.0) {
            for (int a = 0; a < NUM_AA; ++a) g[a] /= g_sum;
        }

        double col_max_sc = -100.0;
        for (int a = 0; a < NUM_AA; ++a) {
            double p_a = (alpha * q_obs[a] + PSEUDO_BETA * g[a]) / (alpha + PSEUDO_BETA);
            double sc_raw = std::log(std::max(1e-9, p_a / BG_FREQ[a])) / lambda_u_prior;
            raw_pssm[a * q_len + j] = sc_raw;
            if (sc_raw > col_max_sc) col_max_sc = sc_raw;
        }

        // Calibrated position-specific gap_open+ext penalty (mild [21..26] range preserves Gumbel scale stability):
        if (col_span_rows[j] >= 4) {
            double del_frac = static_cast<double>(col_int_del[j]) / static_cast<double>(col_span_rows[j]);
            int goe = GAP_OE;
            if (del_frac > 0.10) {
                int reduction = static_cast<int>(std::lround(3.0 * std::min(1.0, del_frac / 0.40)));
                goe = std::max(21, GAP_OE - reduction);
            } else if (col_int_del[j] == 0 && col_span_rows[j] >= 5 && col_max_sc >= 6.0) {
                goe = GAP_OE + 2; // 26 inside strict secondary-structure core
            }
            out_gap_oe[j] = static_cast<uint8_t>(goe);
        }
    }

    constexpr int COMP_WIN = 20;
    for (int j = 0; j < q_len; ++j) {
        if (!has_msa_col[j]) continue;

        double bg_e = 0.0;
        for (int a = 0; a < NUM_AA; ++a) {
            bg_e += BG_FREQ[a] * raw_pssm[a * q_len + j];
        }

        int lo_w = std::max(0, j - COMP_WIN);
        int hi_w = std::min(q_len - 1, j + COMP_WIN);
        double loc_sum = 0.0;
        int loc_cnt = 0;
        for (int k = lo_w; k <= hi_w; ++k) {
            if (k == j) continue;
            uint8_t xk = q_seq[k];
            if (xk < NUM_AA) {
                loc_sum += raw_pssm[xk * q_len + j];
                ++loc_cnt;
            }
        }
        double delta = 0.0;
        if (loc_cnt > 0 && comp_scale > 0.0) {
            delta = comp_scale * (-(loc_sum / loc_cnt) + bg_e);
            delta = std::clamp(delta, -2.5, 1.0);
        }

        for (int a = 0; a < NUM_AA; ++a) {
            double sc = SCORE_SCALE * (raw_pssm[a * q_len + j] + delta);
            int isc = static_cast<int>(std::lround(sc));
            isc = std::clamp(isc, -15, 32);
            out_pssm_prof[a * q_len + j] = static_cast<int8_t>(isc);
        }
        out_pssm_prof[UNKNOWN_AA * q_len + j] = static_cast<int8_t>(-1 * SCORE_SCALE);
    }
    return true;
}

} // namespace kestrel
