#pragma once
#include "alphabet.hpp"
#include <cstdint>
#include <vector>
#include <algorithm>
#include <cstring>
#ifdef __AVX2__
#include <immintrin.h>
#endif

namespace kestrel {

struct UngappedSeg {
    int score;
    int q_start, q_end;
    int t_start, t_end;
};

#ifdef __AVX2__
struct alignas(32) SimdVec256 {
    __m256i v;
};
#endif

struct StripedQueryProfile {
    int q_len = 0;
    uint8_t bias = 0;
    int n_stripes_u8 = 0;
    int n_stripes_i16 = 0;

    // Position-major profile: [j * 32 + aa] for L1-sequential ungapped extension & scalar SW
    std::vector<int8_t> pos_major;
    // Position-specific gap_open + gap_ext penalty per query column j
    std::vector<uint8_t> gap_oe_pos;

#ifdef __AVX2__
    std::vector<SimdVec256> prof_u8;     // [aa * n_stripes_u8 + s]
    std::vector<SimdVec256> gap_oe_u8;   // [n_stripes_u8]
    std::vector<SimdVec256> prof_i16;    // [aa * n_stripes_i16 + s]
    std::vector<SimdVec256> gap_oe_i16;  // [n_stripes_i16]
#endif

    void build(const int8_t* aa_major_prof, int len, const uint8_t* custom_gap_oe = nullptr) {
        q_len = len;
        pos_major.assign(static_cast<size_t>(len) * 32U, static_cast<int8_t>(-1 * SCORE_SCALE));
        gap_oe_pos.resize(std::max(1, len), static_cast<uint8_t>(GAP_OE));
        if (custom_gap_oe && len > 0) {
            std::memcpy(gap_oe_pos.data(), custom_gap_oe, static_cast<size_t>(len));
        }

        int min_sc = 0;
        for (int a = 0; a < ALPHA_SIZE; ++a) {
            for (int j = 0; j < len; ++j) {
                int sc = aa_major_prof[a * len + j];
                pos_major[static_cast<size_t>(j) * 32U + a] = static_cast<int8_t>(sc);
                if (sc < min_sc) min_sc = sc;
            }
        }
        bias = static_cast<uint8_t>(std::max(0, -min_sc));

#ifdef __AVX2__
        n_stripes_u8 = std::max(1, (len + 31) / 32);
        prof_u8.resize(static_cast<size_t>(ALPHA_SIZE) * n_stripes_u8);
        gap_oe_u8.resize(n_stripes_u8);
        alignas(32) uint8_t tmp_u8[32];
        for (int a = 0; a < ALPHA_SIZE; ++a) {
            for (int s = 0; s < n_stripes_u8; ++s) {
                for (int k = 0; k < 32; ++k) {
                    int j = k * n_stripes_u8 + s;
                    int sc = (j < len) ? aa_major_prof[a * len + j] : -static_cast<int>(bias);
                    int bsc = sc + static_cast<int>(bias);
                    tmp_u8[k] = static_cast<uint8_t>(std::clamp(bsc, 0, 255));
                }
                prof_u8[static_cast<size_t>(a) * n_stripes_u8 + s].v =
                    _mm256_load_si256(reinterpret_cast<const __m256i*>(tmp_u8));
            }
        }
        for (int s = 0; s < n_stripes_u8; ++s) {
            for (int k = 0; k < 32; ++k) {
                int j = k * n_stripes_u8 + s;
                tmp_u8[k] = (j < len) ? gap_oe_pos[j] : static_cast<uint8_t>(GAP_OE);
            }
            gap_oe_u8[s].v = _mm256_load_si256(reinterpret_cast<const __m256i*>(tmp_u8));
        }

        n_stripes_i16 = std::max(1, (len + 15) / 16);
        prof_i16.resize(static_cast<size_t>(ALPHA_SIZE) * n_stripes_i16);
        gap_oe_i16.resize(n_stripes_i16);
        alignas(32) int16_t tmp_i16[16];
        for (int a = 0; a < ALPHA_SIZE; ++a) {
            for (int s = 0; s < n_stripes_i16; ++s) {
                for (int k = 0; k < 16; ++k) {
                    int j = k * n_stripes_i16 + s;
                    tmp_i16[k] = (j < len) ? static_cast<int16_t>(aa_major_prof[a * len + j])
                                           : static_cast<int16_t>(-32);
                }
                prof_i16[static_cast<size_t>(a) * n_stripes_i16 + s].v =
                    _mm256_load_si256(reinterpret_cast<const __m256i*>(tmp_i16));
            }
        }
        for (int s = 0; s < n_stripes_i16; ++s) {
            for (int k = 0; k < 16; ++k) {
                int j = k * n_stripes_i16 + s;
                tmp_i16[k] = (j < len) ? static_cast<int16_t>(gap_oe_pos[j])
                                       : static_cast<int16_t>(GAP_OE);
            }
            gap_oe_i16[s].v = _mm256_load_si256(reinterpret_cast<const __m256i*>(tmp_i16));
        }
#endif
    }
};

inline UngappedSeg ungapped_extend_raw(
    const int8_t* pm,
    int q_len,
    const uint8_t* t_seq,
    int t_len,
    int q_anchor,
    int t_anchor,
    int x_drop = 32
) {
    int cur = 0, best_r = 0, r_steps = 0;
    int max_r = std::min(q_len - q_anchor, t_len - t_anchor);
    for (int k = 0; k < max_r; ++k) {
        cur += pm[(static_cast<size_t>(q_anchor + k) << 5) + t_seq[t_anchor + k]];
        if (cur > best_r) {
            best_r = cur;
            r_steps = k + 1;
        } else if (best_r - cur > x_drop) {
            break;
        }
    }

    cur = 0;
    int best_l = 0, l_steps = 0;
    int max_l = std::min(q_anchor, t_anchor);
    for (int k = 1; k <= max_l; ++k) {
        cur += pm[(static_cast<size_t>(q_anchor - k) << 5) + t_seq[t_anchor - k]];
        if (cur > best_l) {
            best_l = cur;
            l_steps = k;
        } else if (best_l - cur > x_drop) {
            break;
        }
    }

    int q_st = q_anchor - l_steps;
    int t_st = t_anchor - l_steps;
    int len_seg = l_steps + r_steps;
    if (len_seg <= 0) {
        return {0, q_anchor, q_anchor - 1, t_anchor, t_anchor - 1};
    }
    return {best_l + best_r, q_st, q_st + len_seg - 1, t_st, t_st + len_seg - 1};
}

inline UngappedSeg ungapped_extend(
    const StripedQueryProfile& qp,
    const uint8_t* t_seq,
    int t_len,
    int q_anchor,
    int t_anchor,
    int x_drop = 32
) {
    return ungapped_extend_raw(qp.pos_major.data(), qp.q_len, t_seq, t_len, q_anchor, t_anchor, x_drop);
}

inline int sw_scalar(
    const StripedQueryProfile& qp,
    const uint8_t* t_seq,
    int t_len,
    int gap_e = GAP_EXT
) {
    const int q_len = qp.q_len;
    if (q_len <= 0 || t_len <= 0) return 0;
    const int8_t* pm = qp.pos_major.data();
    const uint8_t* goe_arr = qp.gap_oe_pos.data();

    std::vector<int> H(q_len + 1, 0);
    std::vector<int> E(q_len + 1, 0);
    int best = 0;

    for (int i = 0; i < t_len; ++i) {
        uint8_t ta = t_seq[i];
        int h_diag = 0;
        int f = 0;
        for (int j = 0; j < q_len; ++j) {
            int h_old = H[j + 1];
            int sc = pm[(static_cast<size_t>(j) << 5) + ta];
            int h = h_diag + sc;
            if (h < 0) h = 0;
            int e = E[j + 1];
            if (e > h) h = e;
            if (f > h) h = f;
            H[j + 1] = h;
            if (h > best) best = h;

            int h_open = h - static_cast<int>(goe_arr[j]);
            E[j + 1] = std::max(e - gap_e, h_open);
            f        = std::max(f - gap_e, h_open);
            h_diag   = h_old;
        }
    }
    return best;
}

#ifdef __AVX2__
struct AlignWorkspace {
    std::vector<SimdVec256> H0;
    std::vector<SimdVec256> H1;
    std::vector<SimdVec256> E;

    void ensure(int n_stripes) {
        if (static_cast<int>(H0.size()) < n_stripes) {
            H0.resize(n_stripes);
            H1.resize(n_stripes);
            E.resize(n_stripes);
        }
    }
};

static inline __m256i shift_left_1_u8_256(__m256i v) {
    __m256i prev_hi = _mm256_permute2x128_si256(v, v, 0x08);
    return _mm256_alignr_epi8(v, prev_hi, 15);
}

static inline __m256i shift_left_1_i16_256(__m256i v) {
    __m256i prev_hi = _mm256_permute2x128_si256(v, v, 0x08);
    return _mm256_alignr_epi8(v, prev_hi, 14);
}

inline int sw_avx2_i16(
    const StripedQueryProfile& qp,
    const uint8_t* t_seq,
    int t_len,
    AlignWorkspace& ws,
    int gap_e = GAP_EXT
) {
    const int S = qp.n_stripes_i16;
    ws.ensure(S);
    const __m256i v_zero   = _mm256_setzero_si256();
    const __m256i v_gap_e  = _mm256_set1_epi16(static_cast<int16_t>(gap_e));
    const __m256i v_sat_th = _mm256_set1_epi16(32000);
    const __m256i* v_goe_arr = reinterpret_cast<const __m256i*>(qp.gap_oe_i16.data());

    __m256i* H_prev = reinterpret_cast<__m256i*>(ws.H0.data());
    __m256i* H_curr = reinterpret_cast<__m256i*>(ws.H1.data());
    __m256i* E      = reinterpret_cast<__m256i*>(ws.E.data());

    for (int s = 0; s < S; ++s) {
        H_prev[s] = v_zero;
        E[s]      = v_zero;
    }

    __m256i v_max = v_zero;
    __m256i v_sat = v_zero;

    for (int i = 0; i < t_len; ++i) {
        const __m256i* v_prof = reinterpret_cast<const __m256i*>(qp.prof_i16.data() + static_cast<size_t>(t_seq[i]) * S);
        __m256i h_diag = shift_left_1_i16_256(H_prev[S - 1]);
        __m256i f      = v_zero;

        for (int s = 0; s < S; ++s) {
            __m256i h = _mm256_adds_epi16(h_diag, v_prof[s]);
            h = _mm256_max_epi16(h, v_zero);
            __m256i e = E[s];
            h = _mm256_max_epi16(h, e);
            h = _mm256_max_epi16(h, f);

            v_max = _mm256_max_epi16(v_max, h);
            H_curr[s] = h;
            h_diag = H_prev[s];

            __m256i v_goe  = v_goe_arr[s];
            __m256i h_open = _mm256_max_epi16(_mm256_subs_epi16(h, v_goe), v_zero);
            E[s] = _mm256_max_epi16(_mm256_max_epi16(_mm256_subs_epi16(e, v_gap_e), v_zero), h_open);
            f    = _mm256_max_epi16(_mm256_max_epi16(_mm256_subs_epi16(f, v_gap_e), v_zero), h_open);
        }

        f = shift_left_1_i16_256(f);
        int s = 0;
        while (true) {
            __m256i v_goe  = v_goe_arr[s];
            __m256i h_open = _mm256_max_epi16(_mm256_subs_epi16(H_curr[s], v_goe), v_zero);
            __m256i cmp = _mm256_cmpgt_epi16(f, h_open);
            if (_mm256_testz_si256(cmp, cmp)) break;

            H_curr[s] = _mm256_max_epi16(H_curr[s], f);
            E[s]      = _mm256_max_epi16(E[s], _mm256_max_epi16(_mm256_subs_epi16(f, v_goe), v_zero));
            v_max     = _mm256_max_epi16(v_max, H_curr[s]);
            f         = _mm256_max_epi16(_mm256_subs_epi16(f, v_gap_e), v_zero);
            if (++s == S) {
                s = 0;
                f = shift_left_1_i16_256(f);
            }
        }

        v_sat = _mm256_or_si256(v_sat, _mm256_cmpgt_epi16(v_max, v_sat_th));
        std::swap(H_prev, H_curr);
    }

    if (!_mm256_testz_si256(v_sat, v_sat)) {
        return sw_scalar(qp, t_seq, t_len, gap_e);
    }

    alignas(32) int16_t lanes[16];
    _mm256_store_si256(reinterpret_cast<__m256i*>(lanes), v_max);
    int best = 0;
    for (int k = 0; k < 16; ++k) {
        if (lanes[k] > best) best = lanes[k];
    }
    return best;
}

inline int sw_avx2(
    const StripedQueryProfile& qp,
    const uint8_t* t_seq,
    int t_len,
    AlignWorkspace& ws,
    int gap_e = GAP_EXT
) {
    if (qp.q_len <= 0 || t_len <= 0) return 0;
    const int S = qp.n_stripes_u8;
    ws.ensure(S);

    const __m256i v_zero   = _mm256_setzero_si256();
    const __m256i v_255    = _mm256_set1_epi8(-1);
    const __m256i v_bias   = _mm256_set1_epi8(static_cast<char>(qp.bias));
    const __m256i v_gap_e  = _mm256_set1_epi8(static_cast<char>(gap_e));
    const __m256i* v_goe_arr = reinterpret_cast<const __m256i*>(qp.gap_oe_u8.data());

    __m256i* H_prev = reinterpret_cast<__m256i*>(ws.H0.data());
    __m256i* H_curr = reinterpret_cast<__m256i*>(ws.H1.data());
    __m256i* E      = reinterpret_cast<__m256i*>(ws.E.data());

    for (int s = 0; s < S; ++s) {
        H_prev[s] = v_zero;
        E[s]      = v_zero;
    }

    __m256i v_max = v_zero;
    __m256i v_sat = v_zero;

    for (int i = 0; i < t_len; ++i) {
        const __m256i* v_prof = reinterpret_cast<const __m256i*>(qp.prof_u8.data() + static_cast<size_t>(t_seq[i]) * S);
        __m256i h_diag = shift_left_1_u8_256(H_prev[S - 1]);
        __m256i f      = v_zero;

        for (int s = 0; s < S; ++s) {
            __m256i h_add = _mm256_adds_epu8(h_diag, v_prof[s]);
            v_sat = _mm256_or_si256(v_sat, _mm256_cmpeq_epi8(h_add, v_255));
            __m256i h = _mm256_subs_epu8(h_add, v_bias);

            __m256i e = E[s];
            h = _mm256_max_epu8(h, e);
            h = _mm256_max_epu8(h, f);

            v_max = _mm256_max_epu8(v_max, h);
            H_curr[s] = h;
            h_diag = H_prev[s];

            __m256i v_goe  = v_goe_arr[s];
            __m256i h_open = _mm256_subs_epu8(h, v_goe);
            E[s] = _mm256_max_epu8(_mm256_subs_epu8(e, v_gap_e), h_open);
            f    = _mm256_max_epu8(_mm256_subs_epu8(f, v_gap_e), h_open);
        }

        f = shift_left_1_u8_256(f);
        int s = 0;
        while (true) {
            __m256i v_goe  = v_goe_arr[s];
            __m256i h_open = _mm256_subs_epu8(H_curr[s], v_goe);
            __m256i diff   = _mm256_subs_epu8(f, h_open);
            if (_mm256_testz_si256(diff, diff)) break;

            H_curr[s] = _mm256_max_epu8(H_curr[s], f);
            E[s]      = _mm256_max_epu8(E[s], _mm256_subs_epu8(f, v_goe));
            v_max     = _mm256_max_epu8(v_max, H_curr[s]);
            f         = _mm256_subs_epu8(f, v_gap_e);
            if (++s == S) {
                s = 0;
                f = shift_left_1_u8_256(f);
            }
        }

        std::swap(H_prev, H_curr);
    }

    if (!_mm256_testz_si256(v_sat, v_sat)) {
        return sw_avx2_i16(qp, t_seq, t_len, ws, gap_e);
    }

    alignas(32) uint8_t lanes[32];
    _mm256_store_si256(reinterpret_cast<__m256i*>(lanes), v_max);
    int best = 0;
    for (int k = 0; k < 32; ++k) {
        if (lanes[k] > best) best = lanes[k];
    }
    return best;
}
#else
struct AlignWorkspace { void ensure(int) {} };
inline int sw_avx2(const StripedQueryProfile& qp, const uint8_t* t_seq, int t_len, AlignWorkspace&, int gap_e = GAP_EXT) {
    return sw_scalar(qp, t_seq, t_len, gap_e);
}
#endif

struct TracebackResult {
    int score = 0;
    int q_start = 0, q_end = -1;
    int t_start = 0, t_end = -1;
    int matches = 0;
    int aln_len = 0;
};

inline TracebackResult sw_traceback(
    const StripedQueryProfile& qp,
    const uint8_t* q_seq,
    const uint8_t* t_seq,
    int t_len,
    std::vector<uint8_t>& out_msa_col,
    int gap_e = GAP_EXT
) {
    const int q_len = qp.q_len;
    out_msa_col.assign(q_len, 255);
    TracebackResult res;
    if (q_len <= 0 || t_len <= 0) return res;

    const size_t cols = static_cast<size_t>(q_len) + 1U;
    std::vector<uint8_t> tb(static_cast<size_t>(t_len + 1) * cols, 0);
    std::vector<int> H(cols, 0);
    std::vector<int> E(cols, -1000000);
    const int8_t* pm = qp.pos_major.data();
    const uint8_t* goe_arr = qp.gap_oe_pos.data();

    int best = 0, best_i = 0, best_j = 0;

    for (int i = 0; i < t_len; ++i) {
        uint8_t ta = t_seq[i];
        uint8_t* tb_row = tb.data() + static_cast<size_t>(i + 1) * cols;
        int h_diag = 0;
        int f = -1000000;
        for (int j = 0; j < q_len; ++j) {
            int h_old = H[j + 1];

            uint8_t flags = 0;
            int e_ext = E[j + 1] - gap_e;
            int e_opn = h_old - static_cast<int>(goe_arr[j]);
            int e_val;
            if (e_ext >= e_opn) { e_val = e_ext; flags |= 4; }
            else                { e_val = e_opn; }
            E[j + 1] = e_val;

            int f_ext = f - gap_e;
            int f_opn = (j > 0) ? (H[j] - static_cast<int>(goe_arr[j - 1])) : -1000000;
            int f_val;
            if (f_ext >= f_opn) { f_val = f_ext; flags |= 8; }
            else                { f_val = f_opn; }
            f = f_val;

            int sc = pm[(static_cast<size_t>(j) << 5) + ta];
            int h = h_diag + sc;
            uint8_t dir = 1;
            if (h <= 0) { h = 0; dir = 0; }
            if (e_val > h) { h = e_val; dir = 2; }
            if (f_val > h) { h = f_val; dir = 3; }

            H[j + 1] = h;
            tb_row[j + 1] = flags | dir;

            if (h > best) {
                best = h;
                best_i = i + 1;
                best_j = j + 1;
            }
            h_diag = h_old;
        }
    }

    res.score = best;
    if (best <= 0) return res;

    res.t_end = best_i - 1;
    res.q_end = best_j - 1;

    int ci = best_i, cj = best_j;
    int state = 0;
    while (ci > 0 && cj > 0) {
        uint8_t cell = tb[static_cast<size_t>(ci) * cols + cj];
        if (state == 0) {
            uint8_t dir = cell & 3;
            if (dir == 0) break;
            if (dir == 1) {
                uint8_t ta = t_seq[ci - 1];
                if (ta < NUM_AA) out_msa_col[cj - 1] = ta;
                if (ta == q_seq[cj - 1] && ta < NUM_AA) ++res.matches;
                ++res.aln_len;
                res.t_start = ci - 1;
                res.q_start = cj - 1;
                --ci; --cj;
            } else {
                state = dir;
            }
        } else if (state == 2) {
            ++res.aln_len;
            bool ext = (cell & 4) != 0;
            --ci;
            if (!ext) state = 0;
        } else {
            ++res.aln_len;
            bool ext = (cell & 8) != 0;
            --cj;
            if (!ext) state = 0;
        }
    }

    // Mask out locally unsupported MSA columns (15-aa window log-odds < -8)
    // Gently prevents multi-domain homologous over-extension without eroding conserved core edges
    if (res.q_end >= res.q_start) {
        int span = res.q_end - res.q_start + 1;
        std::vector<int> col_sc(span, 0);
        for (int k = 0; k < span; ++k) {
            int j = res.q_start + k;
            uint8_t ta = out_msa_col[j];
            col_sc[k] = (ta < NUM_AA) ? static_cast<int>(pm[(static_cast<size_t>(j) << 5) + ta]) : -3;
        }
        constexpr int HALF_W = 7;
        for (int k = 0; k < span; ++k) {
            int lo = std::max(0, k - HALF_W);
            int hi = std::min(span - 1, k + HALF_W);
            int wsum = 0;
            for (int u = lo; u <= hi; ++u) wsum += col_sc[u];
            if (wsum < -8) {
                out_msa_col[res.q_start + k] = 255;
            }
        }
    }
    return res;
}

} // namespace kestrel
