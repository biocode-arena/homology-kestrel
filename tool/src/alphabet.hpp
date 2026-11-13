#pragma once
#include <cstdint>
#include <cstring>
#include <cmath>
#include <algorithm>
#include <array>
#include <vector>

namespace kestrel {

constexpr int NUM_AA = 20;
constexpr int UNKNOWN_AA = 20;
constexpr int ALPHA_SIZE = 21;
constexpr int SCORE_SCALE = 2; // Quarter-bit precision

// Standard order: A R N D C Q E G H I L K M F P S T W Y V (0..19), X=20
inline constexpr char AA_CHARS[22] = "ARNDCQEGHILKMFPSTWYVX";

inline const std::array<uint8_t, 256>& aa_table() {
    static const auto tbl = []() {
        std::array<uint8_t, 256> t{};
        t.fill(UNKNOWN_AA);
        auto set_both = [&](char c, uint8_t idx) {
            t[static_cast<unsigned char>(c)] = idx;
            if (c >= 'A' && c <= 'Z') {
                t[static_cast<unsigned char>(c - 'A' + 'a')] = idx;
            }
        };
        for (int i = 0; i < NUM_AA; ++i) {
            set_both(AA_CHARS[i], static_cast<uint8_t>(i));
        }
        set_both('U', 4);  // Selenocysteine -> C
        set_both('O', 11); // Pyrrolysine -> K
        set_both('J', 10); // Leu/Ile -> L
        set_both('B', 3);  // Asp/Asn -> D
        set_both('Z', 6);  // Glu/Gln -> E
        return t;
    }();
    return tbl;
}

// Robinson & Robinson (1991) background frequencies (normalized)
inline constexpr double BG_FREQ[NUM_AA] = {
    0.07805, 0.05129, 0.04487, 0.05364, 0.01925,
    0.04264, 0.06295, 0.07377, 0.02199, 0.05142,
    0.09019, 0.05744, 0.02243, 0.03856, 0.05203,
    0.07120, 0.05841, 0.01330, 0.03216, 0.06441
};

// Exact NCBI BLOSUM62 (half-bit units)
inline constexpr int8_t BLOSUM62_RAW[ALPHA_SIZE][ALPHA_SIZE] = {
    {  4, -1, -2, -2,  0, -1, -1,  0, -2, -1, -1, -1, -1, -2, -1,  1,  0, -3, -2,  0, -1},
    { -1,  5,  0, -2, -3,  1,  0, -2,  0, -3, -2,  2, -1, -3, -2, -1, -1, -3, -2, -3, -1},
    { -2,  0,  6,  1, -3,  0,  0,  0,  1, -3, -3,  0, -2, -3, -2,  1,  0, -4, -2, -3, -1},
    { -2, -2,  1,  6, -3,  0,  2, -1, -1, -3, -4, -1, -3, -3, -1,  0, -1, -4, -3, -3, -1},
    {  0, -3, -3, -3,  9, -3, -4, -3, -3, -1, -1, -3, -1, -2, -3, -1, -1, -2, -2, -1, -1},
    { -1,  1,  0,  0, -3,  5,  2, -2,  0, -3, -2,  1,  0, -3, -1,  0, -1, -2, -1, -2, -1},
    { -1,  0,  0,  2, -4,  2,  5, -2,  0, -3, -3,  1, -2, -3, -1,  0, -1, -3, -2, -2, -1},
    {  0, -2,  0, -1, -3, -2, -2,  6, -2, -4, -4, -2, -3, -3, -2,  0, -2, -2, -3, -3, -1},
    { -2,  0,  1, -1, -3,  0,  0, -2,  8, -3, -3, -1, -2, -1, -2, -1, -2, -2,  2, -3, -1},
    { -1, -3, -3, -3, -1, -3, -3, -4, -3,  4,  2, -3,  1,  0, -3, -2, -1, -3, -1,  3, -1},
    { -1, -2, -3, -4, -1, -2, -3, -4, -3,  2,  4, -2,  2,  0, -3, -2, -1, -2, -1,  1, -1},
    { -1,  2,  0, -1, -3,  1,  1, -2, -1, -3, -2,  5, -1, -3, -1,  0, -1, -3, -2, -2, -1},
    { -1, -1, -2, -3, -1,  0, -2, -3, -2,  1,  2, -1,  5,  0, -2, -1, -1, -1, -1,  1, -1},
    { -2, -3, -3, -3, -2, -3, -3, -3, -1,  0,  0, -3,  0,  6, -4, -2, -2,  1,  3, -1, -1},
    { -1, -2, -2, -1, -3, -1, -1, -2, -2, -3, -3, -1, -2, -4,  7, -1, -1, -4, -3, -2, -1},
    {  1, -1,  1,  0, -1,  0,  0,  0, -1, -2, -2,  0, -1, -2, -1,  4,  1, -3, -2, -2, -1},
    {  0, -1,  0, -1, -1, -1, -1, -2, -2, -1, -1, -1, -1, -2, -1,  1,  5, -2, -2,  0, -1},
    { -3, -3, -4, -4, -2, -2, -3, -2, -2, -3, -2, -3, -1,  1, -4, -3, -2, 11,  2, -3, -1},
    { -2, -2, -2, -3, -2, -1, -2, -3,  2, -1, -1, -2, -1,  3, -3, -2, -2,  2,  7, -1, -1},
    {  0, -3, -3, -3, -1, -2, -2, -3, -3,  3,  1, -2,  1, -1, -2, -2,  0, -3, -1,  4, -1},
    { -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1}
};

// Exact NCBI BLOSUM50 (third-bit units, stronger remote homology signal)
inline constexpr int8_t BLOSUM50_RAW[ALPHA_SIZE][ALPHA_SIZE] = {
    {  5, -2, -1, -2, -1, -1, -1,  0, -2, -1, -2, -1, -1, -3, -1,  1,  0, -3, -2,  0, -1},
    { -2,  7, -1, -2, -4,  1,  0, -3,  0, -4, -3,  3, -2, -3, -3, -1, -1, -3, -1, -3, -1},
    { -1, -1,  7,  2, -2,  0,  0,  0,  1, -3, -4,  0, -2, -4, -2,  1,  0, -4, -2, -3, -1},
    { -2, -2,  2, 8, -4,  0,  2, -1, -1, -4, -4, -1, -4, -5, -1,  0, -1, -5, -3, -4, -1},
    { -1, -4, -2, -4, 13, -3, -3, -3, -3, -2, -2, -3, -2, -2, -4, -1, -1, -5, -3, -1, -1},
    { -1,  1,  0,  0, -3,  7,  2, -2,  1, -3, -2,  2,  0, -4, -1,  0, -1, -1, -1, -3, -1},
    { -1,  0,  0,  2, -3,  2,  6, -3,  0, -4, -3,  1, -2, -3, -1, -1, -1, -3, -2, -3, -1},
    {  0, -3,  0, -1, -3, -2, -3,  8, -2, -4, -4, -2, -3, -4, -2,  0, -2, -3, -3, -4, -1},
    { -2,  0,  1, -1, -3,  1,  0, -2, 10, -4, -3,  0, -1, -1, -2, -1, -2, -3,  2, -4, -1},
    { -1, -4, -3, -4, -2, -3, -4, -4, -4,  5,  2, -3,  2,  0, -3, -3, -1, -3, -1,  4, -1},
    { -2, -3, -4, -4, -2, -2, -3, -4, -3,  2,  5, -3,  3,  1, -4, -3, -1, -2, -1,  1, -1},
    { -1,  3,  0, -1, -3,  2,  1, -2,  0, -3, -3,  6, -2, -4, -1,  0, -1, -3, -2, -3, -1},
    { -1, -2, -2, -4, -2,  0, -2, -3, -1,  2,  3, -2,  7,  0, -3, -2, -1, -1,  0,  1, -1},
    { -3, -3, -4, -5, -2, -4, -3, -4, -1,  0,  1, -4,  0,  8, -4, -3, -2,  1,  4, -1, -1},
    { -1, -3, -2, -1, -4, -1, -1, -2, -2, -3, -4, -1, -3, -4, 10, -1, -1, -4, -3, -3, -1},
    {  1, -1,  1,  0, -1,  0, -1,  0, -1, -3, -3,  0, -2, -3, -1,  5,  2, -4, -2, -2, -1},
    {  0, -1,  0, -1, -1, -1, -1, -2, -2, -1, -1, -1, -1, -2, -1,  2,  5, -3, -2,  0, -1},
    { -3, -3, -4, -5, -5, -1, -3, -3, -3, -3, -2, -3, -1,  1, -4, -4, -3, 15,  2, -3, -1},
    { -2, -1, -2, -3, -3, -1, -2, -3,  2, -1, -1, -2,  0,  4, -3, -2, -2,  2,  8, -1, -1},
    {  0, -3, -3, -4, -1, -3, -3, -4, -4,  4,  1, -3,  1, -1, -3, -2,  0, -3, -1,  5, -1},
    { -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1}
};

// Blended evolutionary substitution score in half-bit scale (b50_mix=0.70 ~ BLOSUM53/VTML160)
inline double blended_sub_score(int a, int b, double b50_mix = 0.70) {
    if (a >= NUM_AA || b >= NUM_AA) return -1.0;
    return (1.0 - b50_mix) * static_cast<double>(BLOSUM62_RAW[a][b])
         + b50_mix * (0.73 * static_cast<double>(BLOSUM50_RAW[a][b]));
}

constexpr int GAP_OPEN = 11 * SCORE_SCALE;
constexpr int GAP_EXT  = 1 * SCORE_SCALE;
constexpr int GAP_OE   = GAP_OPEN + GAP_EXT; // 24

constexpr double STD_LAMBDA_GAPPED   = 0.267 / SCORE_SCALE;
constexpr double STD_K_GAPPED        = 0.041;
constexpr double STD_H_GAPPED        = 0.140;
constexpr double STD_LAMBDA_UNGAPPED = 0.31761 / SCORE_SCALE;

inline void compute_query_bias_and_profile(
    const uint8_t* seq,
    int len,
    double comp_scale,
    double b50_mix,
    std::vector<int8_t>& out_prof_flat
) {
    out_prof_flat.assign(ALPHA_SIZE * len, static_cast<int8_t>(-1 * SCORE_SCALE));
    if (len <= 0) return;

    double mat[NUM_AA][NUM_AA];
    double bg_exp[NUM_AA];
    for (int a = 0; a < NUM_AA; ++a) {
        double s = 0.0;
        for (int b = 0; b < NUM_AA; ++b) {
            mat[a][b] = blended_sub_score(a, b, b50_mix);
            s += BG_FREQ[b] * mat[a][b];
        }
        bg_exp[a] = s;
    }

    constexpr int WIN = 20;
    for (int i = 0; i < len; ++i) {
        uint8_t xi = seq[i];
        if (xi >= NUM_AA) {
            for (int a = 0; a < ALPHA_SIZE; ++a) {
                out_prof_flat[a * len + i] = static_cast<int8_t>(-1 * SCORE_SCALE);
            }
            continue;
        }
        int lo = std::max(0, i - WIN);
        int hi = std::min(len - 1, i + WIN);
        double sum_s = 0.0;
        int cnt = 0;
        for (int j = lo; j <= hi; ++j) {
            if (j == i) continue;
            uint8_t xj = seq[j];
            if (xj < NUM_AA) {
                sum_s += mat[xi][xj];
                ++cnt;
            }
        }
        double delta = 0.0;
        if (cnt > 0 && comp_scale > 0.0) {
            delta = comp_scale * (-(sum_s / static_cast<double>(cnt)) + bg_exp[xi]);
            delta = std::clamp(delta, -2.5, 1.0);
        }

        for (int a = 0; a < NUM_AA; ++a) {
            double sc = SCORE_SCALE * (mat[a][xi] + delta);
            int isc = static_cast<int>(std::lround(sc));
            isc = std::clamp(isc, -15, 32);
            out_prof_flat[a * len + i] = static_cast<int8_t>(isc);
        }
        out_prof_flat[UNKNOWN_AA * len + i] = static_cast<int8_t>(-1 * SCORE_SCALE);
    }
}

inline void compute_repeat_mask(const uint8_t* seq, int len, std::vector<uint8_t>& mask) {
    mask.assign(len, 0);
    if (len < 10) return;
    constexpr int W = 12;
    for (int i = 0; i <= len - W; ++i) {
        int counts[ALPHA_SIZE] = {0};
        int max_c = 0;
        for (int k = 0; k < W; ++k) {
            uint8_t c = seq[i + k];
            int v = ++counts[c];
            if (c < NUM_AA && v > max_c) max_c = v;
        }
        bool rep = (max_c >= 7);
        if (!rep) {
            for (int p = 1; p <= 6 && i - p >= 0; ++p) {
                int s = 0;
                for (int k = 0; k < W; ++k) {
                    s += BLOSUM62_RAW[seq[i + k]][seq[i + k - p]];
                }
                if (s >= 38) {
                    rep = true;
                    break;
                }
            }
        }
        if (rep) {
            for (int k = 0; k < W; ++k) mask[i + k] = 1;
        }
    }
}

} // namespace kestrel
