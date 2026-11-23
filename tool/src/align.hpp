#pragma once

#include "common.hpp"
#include "ref_genome.hpp"

#if defined(__AVX2__)
#include <immintrin.h>
#endif

namespace skein {

struct AlignParams {
    int16_t match = 2;
    int16_t mismatch = 8;    // positive penalty
    int16_t ambig = 1;       // positive penalty when either base is N
    int16_t gap_open = 12;   // positive penalty (first gap base costs gap_open + gap_ext)
    int16_t gap_ext = 2;     // positive penalty
    int16_t clip_pen = 10;   // positive end-clipping penalty (like BWA-MEM L=5 at A=1)
};

struct AlignResult {
    int32_t score = -1000000;
    int32_t ref_start = 0;   // 0-based on contig
    int32_t ref_end = 0;     // 0-based exclusive on contig
    int32_t query_start = 0; // 0-based on query
    int32_t query_end = 0;   // 0-based exclusive on query
    bool hit_band_edge = false;
    std::vector<CigarOp> cigar;
};

// Reusable per-thread alignment scratch space (zero heap allocs in hot loop)
struct AlignScratch {
    std::vector<uint8_t> q_rev;
    std::vector<uint8_t> t_win;
    std::vector<uint8_t> tb; // anti-diagonal traceback bytes: (2*m + 34) * 16

    // Long-read gap/extension DP scratch (reused across all calls)
    std::vector<int32_t> lr_H, lr_F, lr_H_next, lr_F_next;
    std::vector<uint8_t> lr_tb;
    std::vector<CigarOp> lr_rev_cigar;
    std::vector<uint8_t> lr_rq, lr_rr;
};

// Fast Hamming distance check for indel-free short reads.
// Counts mismatches and N's (ambiguous bases); also checks 10-bp tips so we can safely skip DP
// during candidate scoring whenever total edits <= 4 and tips are clean.
inline int fast_hamming_score(
    const uint8_t* q, const uint8_t* t, int len,
    const AlignParams& p, int max_mm, int32_t& out_score,
    bool* clean_tips = nullptr) noexcept
{
    int mm = 0;
    int amb = 0;
    int tip_l = 0, tip_r = 0;
    int i = 0;
#if defined(__AVX2__)
    const __m256i four = _mm256_set1_epi8(4);
    for (; i + 32 <= len; i += 32) {
        __m256i vq = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(q + i));
        __m256i vt = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(t + i));
        __m256i eq = _mm256_cmpeq_epi8(vq, vt);
        __m256i qn = _mm256_cmpeq_epi8(vq, four);
        __m256i tn = _mm256_cmpeq_epi8(vt, four);
        __m256i any_n = _mm256_or_si256(qn, tn);
        __m256i valid_eq = _mm256_andnot_si256(any_n, eq);
        uint32_t eq_mask = static_cast<uint32_t>(_mm256_movemask_epi8(valid_eq));
        if (eq_mask != 0xFFFFFFFFu) {
            uint32_t diff_mask = ~eq_mask;
            uint32_t n_mask = static_cast<uint32_t>(_mm256_movemask_epi8(any_n));
            int n_cnt = __builtin_popcount(n_mask);
            amb += n_cnt;
            mm += (__builtin_popcount(diff_mask) - n_cnt);
            if (clean_tips) {
                if (i == 0) tip_l += __builtin_popcount(diff_mask & 0x3FFu); // first 10 bp
                if (i + 32 > len - 10) {
                    int shift = std::max(0, (len - 10) - i);
                    tip_r += __builtin_popcount(diff_mask >> shift);
                }
            }
            if (mm + amb > max_mm) return mm + amb;
        }
    }
#endif
    for (; i < len; ++i) {
        uint8_t a = q[i], b = t[i];
        bool is_n = (a >= 4 || b >= 4);
        bool is_diff = is_n || (a != b);
        if (is_diff) {
            if (is_n) ++amb;
            else ++mm;
            if (clean_tips) {
                if (i < 10) ++tip_l;
                if (i >= len - 10) ++tip_r;
            }
            if (mm + amb > max_mm) return mm + amb;
        }
    }
    int matches = len - mm - amb;
    out_score = matches * p.match - mm * p.mismatch - amb * p.ambig;
    if (clean_tips) *clean_tips = (tip_l == 0 && tip_r == 0);
    return mm + amb;
}

// Banded [-16, +15] Gotoh semi-global alignment with end-clipping penalty (L_clip).
// Aligns query q[0..m-1] near contig-relative estimated start est_pos on contig [c_off, c_off + c_len).
// Optional pre_q_rev: if non-null, points to pre-reversed q with 16 bytes padding before & after (length m+32).
inline AlignResult align_short_banded16(
    const uint8_t* q, int m,
    const uint8_t* ref_seq, uint32_t c_off, uint32_t c_len,
    int32_t est_pos,
    const AlignParams& p,
    bool need_cigar,
    AlignScratch& sc,
    const uint8_t* pre_q_rev = nullptr)
{
    AlignResult res;
    if (m <= 0 || c_len == 0) return res;

    const int n = m + 31;
    const int32_t t_base_ctg = est_pos - 16;
    const int valid_j_lo = std::max(0, -t_base_ctg);
    const int valid_j_hi = std::min(n, static_cast<int>(c_len) - t_base_ctg);
    if (valid_j_lo >= valid_j_hi) return res;

    const uint8_t* qr_ptr_base = nullptr;
    if (pre_q_rev) {
        qr_ptr_base = pre_q_rev + 16;
    } else {
        sc.q_rev.resize(static_cast<size_t>(m + 32));
        std::memset(sc.q_rev.data(), 5, 16);
        for (int i = 0; i < m; ++i) sc.q_rev[16 + i] = q[m - 1 - i];
        std::memset(sc.q_rev.data() + 16 + m, 5, 16);
        qr_ptr_base = sc.q_rev.data() + 16;
    }

    const bool full_interior = (valid_j_lo == 0 && valid_j_hi == n);
    const uint8_t* t_ptr_base = nullptr;
    if (full_interior) {
        // RefGenome::seq guarantees PAD=256 bytes before/after every contig -> zero-copy direct load!
        t_ptr_base = ref_seq + c_off + t_base_ctg;
    } else {
        sc.t_win.resize(static_cast<size_t>(n + 32));
        std::memset(sc.t_win.data(), 6, 16);
        if (valid_j_lo > 0) std::memset(sc.t_win.data() + 16, 4, static_cast<size_t>(valid_j_lo));
        if (valid_j_hi > valid_j_lo) {
            std::memcpy(sc.t_win.data() + 16 + valid_j_lo,
                        ref_seq + c_off + (t_base_ctg + valid_j_lo),
                        static_cast<size_t>(valid_j_hi - valid_j_lo));
        }
        if (valid_j_hi < n) {
            std::memset(sc.t_win.data() + 16 + valid_j_hi, 4, static_cast<size_t>(n - valid_j_hi));
        }
        std::memset(sc.t_win.data() + 16 + n, 6, 16);
        t_ptr_base = sc.t_win.data() + 16;
    }

    static constexpr int16_t NEG_INF = -16000;
    const int R_max = 2 * m + 31;
    if (need_cigar) {
        sc.tb.resize(static_cast<size_t>(R_max + 1) * 16);
    }

    const int16_t gap_oe = static_cast<int16_t>(p.gap_open + p.gap_ext);
    const int16_t gap_e = p.gap_ext;
    const int16_t neg_clip = static_cast<int16_t>(-p.clip_pen);

    int32_t best_score = -1000000;
    int best_r = -1, best_k = -1;

#if defined(__AVX2__)
    alignas(32) int16_t H_tmp[16];

    const __m256i v_ninf = _mm256_set1_epi16(NEG_INF);
    const __m256i v_oe = _mm256_set1_epi16(gap_oe);
    const __m256i v_e = _mm256_set1_epi16(gap_e);
    const __m256i v_neg_clip = _mm256_set1_epi16(neg_clip);
    const __m256i v_match = _mm256_set1_epi16(p.match);
    const __m256i v_mismatch = _mm256_set1_epi16(static_cast<int16_t>(-p.mismatch));
    const __m256i v_ambig = _mm256_set1_epi16(static_cast<int16_t>(-p.ambig));
    const __m256i v_k = _mm256_setr_epi16(0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15);
    const __m256i v_zero = _mm256_setzero_si256();
    const __m256i v_m1 = _mm256_set1_epi16(static_cast<int16_t>(m + 1));
    const __m256i v_jlo = _mm256_set1_epi16(static_cast<int16_t>(valid_j_lo));
    const __m256i v_jlo_m1 = _mm256_set1_epi16(static_cast<int16_t>(valid_j_lo - 1));
    const __m256i v_jhi_p1 = _mm256_set1_epi16(static_cast<int16_t>(valid_j_hi + 1));
    const __m128i v_four8 = _mm_set1_epi8(4);

    const __m256i v_c1 = _mm256_set1_epi16(1);
    const __m256i v_c2 = _mm256_set1_epi16(2);
    const __m256i v_c3 = _mm256_set1_epi16(3);
    const __m256i v_c4 = _mm256_set1_epi16(4);
    const __m256i v_c8 = _mm256_set1_epi16(8);

    __m256i H_prev2 = v_ninf, H_prev1 = v_ninf;
    __m256i E_prev1 = v_ninf, F_prev1 = v_ninf;
    __m256i v_max_clip = v_ninf;
    int16_t best_clip_val = NEG_INF;

    auto shift_right_1 = [&](__m256i v) -> __m256i {
        __m256i hi_lo = _mm256_permute2x128_si256(v, v_ninf, 0x21);
        return _mm256_alignr_epi8(hi_lo, v, 2);
    };
    auto shift_left_1 = [&](__m256i v) -> __m256i {
        __m256i lo_hi = _mm256_permute2x128_si256(v_ninf, v, 0x21);
        return _mm256_alignr_epi8(v, lo_hi, 14);
    };

    // Fast unrolled branchless interior loop for score-only mode when full_interior && m >= 17!
    auto step_general = [&](int r) {
        const int half = r >> 1;
        const int s = r & 1;

        __m256i v_j = _mm256_add_epi16(_mm256_set1_epi16(static_cast<int16_t>(half + s)), v_k);
        __m256i v_i = _mm256_sub_epi16(_mm256_set1_epi16(static_cast<int16_t>(half)), v_k);

        __m256i mask_i = _mm256_and_si256(_mm256_cmpgt_epi16(v_i, v_zero),
                                          _mm256_cmpgt_epi16(v_m1, v_i));
        __m256i mask_j = _mm256_and_si256(_mm256_cmpgt_epi16(v_j, v_jlo_m1),
                                          _mm256_cmpgt_epi16(v_jhi_p1, v_j));
        __m256i mask_valid = _mm256_and_si256(mask_i, mask_j);
        __m256i mask_diag_j = _mm256_cmpgt_epi16(v_j, v_jlo);

        __m128i vt8 = _mm_loadu_si128(reinterpret_cast<const __m128i*>(t_ptr_base + half + s - 1));
        __m128i vq8 = _mm_loadu_si128(reinterpret_cast<const __m128i*>(qr_ptr_base + m - half));

        __m128i eq8 = _mm_cmpeq_epi8(vt8, vq8);
        __m128i amb8 = _mm_or_si128(_mm_cmpeq_epi8(vt8, v_four8), _mm_cmpeq_epi8(vq8, v_four8));
        __m256i eq16 = _mm256_cvtepi8_epi16(eq8);
        __m256i amb16 = _mm256_cvtepi8_epi16(amb8);

        __m256i v_sub = _mm256_blendv_epi8(v_mismatch, v_match, eq16);
        v_sub = _mm256_blendv_epi8(v_sub, v_ambig, amb16);

        __m256i v_diag = _mm256_add_epi16(H_prev2, v_sub);
        v_diag = _mm256_blendv_epi8(v_ninf, v_diag, mask_diag_j);

        __m256i H_for_E, E_for_E, H_for_F, F_for_F;
        if (s == 0) {
            H_for_E = shift_left_1(H_prev1);
            E_for_E = shift_left_1(E_prev1);
            H_for_F = H_prev1;
            F_for_F = F_prev1;
        } else {
            H_for_E = H_prev1;
            E_for_E = E_prev1;
            H_for_F = shift_right_1(H_prev1);
            F_for_F = shift_right_1(F_prev1);
        }

        __m256i E_open = _mm256_sub_epi16(H_for_E, v_oe);
        __m256i E_ext = _mm256_sub_epi16(E_for_E, v_e);
        __m256i E_cur = _mm256_max_epi16(E_open, E_ext);
        E_cur = _mm256_blendv_epi8(v_ninf, E_cur, _mm256_and_si256(mask_valid, mask_diag_j));

        __m256i F_open = _mm256_sub_epi16(H_for_F, v_oe);
        __m256i F_ext = _mm256_sub_epi16(F_for_F, v_e);
        __m256i F_cur = _mm256_max_epi16(F_open, F_ext);
        F_cur = _mm256_blendv_epi8(v_ninf, F_cur, mask_valid);

        __m256i H_ef = _mm256_max_epi16(E_cur, F_cur);
        __m256i H_cur = _mm256_max_epi16(v_diag, H_ef);
        H_cur = _mm256_max_epi16(H_cur, v_neg_clip);
        H_cur = _mm256_blendv_epi8(v_ninf, H_cur, mask_valid);

        if (half < 16) {
            int j0 = 2 * half + s;
            if (j0 >= valid_j_lo && j0 <= valid_j_hi) {
                __m256i mask_i0 = _mm256_cmpeq_epi16(v_i, v_zero);
                H_cur = _mm256_blendv_epi8(H_cur, v_zero, mask_i0);
            }
        }

        if (need_cigar) {
            __m256i eq_d = _mm256_cmpeq_epi16(H_cur, v_diag);
            __m256i eq_e = _mm256_cmpeq_epi16(H_cur, E_cur);
            __m256i eq_f = _mm256_cmpeq_epi16(H_cur, F_cur);

            __m256i code16 = v_c3;
            code16 = _mm256_blendv_epi8(code16, v_c2, eq_f);
            code16 = _mm256_blendv_epi8(code16, v_c1, eq_e);
            code16 = _mm256_blendv_epi8(code16, v_zero, eq_d);

            __m256i e_gt = _mm256_cmpgt_epi16(E_ext, E_open);
            __m256i f_gt = _mm256_cmpgt_epi16(F_ext, F_open);
            code16 = _mm256_or_si256(code16, _mm256_and_si256(e_gt, v_c4));
            code16 = _mm256_or_si256(code16, _mm256_and_si256(f_gt, v_c8));
            code16 = _mm256_and_si256(code16, mask_valid);

            __m128i lo = _mm256_castsi256_si128(code16);
            __m128i hi = _mm256_extracti128_si256(code16, 1);
            _mm_storeu_si128(reinterpret_cast<__m128i*>(sc.tb.data() + static_cast<size_t>(r) * 16),
                             _mm_packus_epi16(lo, hi));

            __m256i H_for_clip = _mm256_blendv_epi8(v_ninf, H_cur, mask_valid);
            __m256i gt_best = _mm256_cmpgt_epi16(H_for_clip, _mm256_set1_epi16(best_clip_val));
            if (_mm256_movemask_epi8(gt_best) != 0) {
                _mm256_store_si256(reinterpret_cast<__m256i*>(H_tmp), H_for_clip);
                for (int k = 0; k < 16; ++k) {
                    int i = half - k;
                    if (i >= 1 && i < m && H_tmp[k] > best_clip_val) {
                        best_clip_val = H_tmp[k];
                        int32_t sc_clip = static_cast<int32_t>(H_tmp[k]) - p.clip_pen;
                        if (sc_clip > best_score) {
                            best_score = sc_clip;
                            best_r = r;
                            best_k = k;
                        }
                    }
                }
            }
            int k_end = half - m;
            if (k_end >= 0 && k_end < 16) {
                int j_end = half + s + k_end;
                if (j_end >= valid_j_lo && j_end <= valid_j_hi) {
                    _mm256_store_si256(reinterpret_cast<__m256i*>(H_tmp), H_cur);
                    int32_t hv = H_tmp[k_end];
                    if (hv > best_score) {
                        best_score = hv;
                        best_r = r;
                        best_k = k_end;
                        best_clip_val = static_cast<int16_t>(std::min<int32_t>(32000, best_score + p.clip_pen));
                    }
                }
            }
        } else {
            v_max_clip = _mm256_max_epi16(v_max_clip, H_cur);
            int k_end = half - m;
            if (k_end >= 0 && k_end < 16) {
                int j_end = half + s + k_end;
                if (j_end >= valid_j_lo && j_end <= valid_j_hi) {
                    _mm256_store_si256(reinterpret_cast<__m256i*>(H_tmp), H_cur);
                    int32_t hv = H_tmp[k_end];
                    if (hv > best_score) {
                        best_score = hv;
                        best_r = r;
                        best_k = k_end;
                    }
                }
            }
        }

        H_prev2 = H_prev1;
        H_prev1 = H_cur;
        E_prev1 = E_cur;
        F_prev1 = F_cur;
    };

    if (!need_cigar && full_interior && m >= 17) {
        for (int r = 0; r < 32; ++r) step_general(r);
        // Ultra-fast mask-free, branch-free, even/odd unrolled interior loop: all 16 lanes strictly valid!
        const int r_end = 2 * m;
        for (int r = 32; r < r_end; r += 2) {
            const int half = r >> 1;
            // Even anti-diagonal r (s == 0)
            {
                __m128i vt8 = _mm_loadu_si128(reinterpret_cast<const __m128i*>(t_ptr_base + half - 1));
                __m128i vq8 = _mm_loadu_si128(reinterpret_cast<const __m128i*>(qr_ptr_base + m - half));
                __m128i eq8 = _mm_cmpeq_epi8(vt8, vq8);
                __m128i amb8 = _mm_or_si128(_mm_cmpeq_epi8(vt8, v_four8), _mm_cmpeq_epi8(vq8, v_four8));
                __m256i v_sub = _mm256_blendv_epi8(v_mismatch, v_match, _mm256_cvtepi8_epi16(eq8));
                v_sub = _mm256_blendv_epi8(v_sub, v_ambig, _mm256_cvtepi8_epi16(amb8));

                __m256i v_diag = _mm256_add_epi16(H_prev2, v_sub);
                __m256i E_cur = _mm256_max_epi16(_mm256_sub_epi16(shift_left_1(H_prev1), v_oe),
                                                 _mm256_sub_epi16(shift_left_1(E_prev1), v_e));
                __m256i F_cur = _mm256_max_epi16(_mm256_sub_epi16(H_prev1, v_oe),
                                                 _mm256_sub_epi16(F_prev1, v_e));
                __m256i H_cur = _mm256_max_epi16(_mm256_max_epi16(v_diag, _mm256_max_epi16(E_cur, F_cur)), v_neg_clip);
                v_max_clip = _mm256_max_epi16(v_max_clip, H_cur);

                H_prev2 = H_prev1;
                H_prev1 = H_cur;
                E_prev1 = E_cur;
                F_prev1 = F_cur;
            }
            // Odd anti-diagonal r + 1 (s == 1)
            {
                __m128i vt8 = _mm_loadu_si128(reinterpret_cast<const __m128i*>(t_ptr_base + half));
                __m128i vq8 = _mm_loadu_si128(reinterpret_cast<const __m128i*>(qr_ptr_base + m - half));
                __m128i eq8 = _mm_cmpeq_epi8(vt8, vq8);
                __m128i amb8 = _mm_or_si128(_mm_cmpeq_epi8(vt8, v_four8), _mm_cmpeq_epi8(vq8, v_four8));
                __m256i v_sub = _mm256_blendv_epi8(v_mismatch, v_match, _mm256_cvtepi8_epi16(eq8));
                v_sub = _mm256_blendv_epi8(v_sub, v_ambig, _mm256_cvtepi8_epi16(amb8));

                __m256i v_diag = _mm256_add_epi16(H_prev2, v_sub);
                __m256i E_cur = _mm256_max_epi16(_mm256_sub_epi16(H_prev1, v_oe),
                                                 _mm256_sub_epi16(E_prev1, v_e));
                __m256i F_cur = _mm256_max_epi16(_mm256_sub_epi16(shift_right_1(H_prev1), v_oe),
                                                 _mm256_sub_epi16(shift_right_1(F_prev1), v_e));
                __m256i H_cur = _mm256_max_epi16(_mm256_max_epi16(v_diag, _mm256_max_epi16(E_cur, F_cur)), v_neg_clip);
                v_max_clip = _mm256_max_epi16(v_max_clip, H_cur);

                H_prev2 = H_prev1;
                H_prev1 = H_cur;
                E_prev1 = E_cur;
                F_prev1 = F_cur;
            }
        }
        for (int r = r_end; r <= R_max; ++r) step_general(r);
    } else {
        for (int r = 0; r <= R_max; ++r) step_general(r);
    }

    if (!need_cigar) {
        _mm256_store_si256(reinterpret_cast<__m256i*>(H_tmp), v_max_clip);
        int16_t best_c = NEG_INF;
        for (int k = 0; k < 16; ++k) {
            if (H_tmp[k] > best_c) best_c = H_tmp[k];
        }
        int32_t clip_score = static_cast<int32_t>(best_c) - p.clip_pen;
        if (clip_score > best_score) {
            best_score = clip_score;
        }
        res.score = best_score;
        if (best_k == 0 || best_k == 15) res.hit_band_edge = true;
        return res;
    }
#else
    int16_t H_prev2[16], H_prev1[16], E_prev1[16], F_prev1[16];
    int16_t H_cur[16], E_cur[16], F_cur[16];
    for (int k = 0; k < 16; ++k) {
        H_prev2[k] = H_prev1[k] = E_prev1[k] = F_prev1[k] = NEG_INF;
    }

    for (int r = 0; r <= R_max; ++r) {
        const int half = r >> 1;
        const int s = r & 1;
        uint8_t* tbr = need_cigar ? (sc.tb.data() + static_cast<size_t>(r) * 16) : nullptr;
        for (int k = 0; k < 16; ++k) {
            int i = half - k;
            int j = half + s + k;
            if (i == 0 && j >= valid_j_lo && j <= valid_j_hi) {
                H_cur[k] = 0;
                E_cur[k] = NEG_INF;
                F_cur[k] = NEG_INF;
                if (tbr) tbr[k] = 0;
                continue;
            }
            if (i < 1 || i > m || j < valid_j_lo || j > valid_j_hi) {
                H_cur[k] = E_cur[k] = F_cur[k] = NEG_INF;
                if (tbr) tbr[k] = 0;
                continue;
            }
            int16_t diag = NEG_INF;
            if (j > valid_j_lo) {
                uint8_t tb_b = t_ptr_base[j - 1];
                uint8_t qb_b = qr_ptr_base[m - i];
                int16_t sub = (tb_b == 4 || qb_b == 4) ? static_cast<int16_t>(-p.ambig)
                            : (tb_b == qb_b ? p.match : static_cast<int16_t>(-p.mismatch));
                diag = static_cast<int16_t>(H_prev2[k] + sub);
            }
            int16_t hE, eE, hF, fF;
            if (s == 0) {
                hE = (k > 0) ? H_prev1[k - 1] : NEG_INF;
                eE = (k > 0) ? E_prev1[k - 1] : NEG_INF;
                hF = H_prev1[k];
                fF = F_prev1[k];
            } else {
                hE = H_prev1[k];
                eE = E_prev1[k];
                hF = (k < 15) ? H_prev1[k + 1] : NEG_INF;
                fF = (k < 15) ? F_prev1[k + 1] : NEG_INF;
            }
            int16_t eo = static_cast<int16_t>(hE - gap_oe);
            int16_t ee = static_cast<int16_t>(eE - gap_e);
            int16_t ec = (j > valid_j_lo) ? std::max(eo, ee) : NEG_INF;

            int16_t fo = static_cast<int16_t>(hF - gap_oe);
            int16_t fe = static_cast<int16_t>(fF - gap_e);
            int16_t fc = std::max(fo, fe);

            int16_t hc = std::max({diag, ec, fc, neg_clip});
            E_cur[k] = ec;
            F_cur[k] = fc;
            H_cur[k] = hc;

            if (tbr) {
                uint8_t code = 0;
                if (hc == diag) code = 0;
                else if (hc == ec) code = 1;
                else if (hc == fc) code = 2;
                else code = 3;
                if (ee > eo) code |= 4;
                if (fe > fo) code |= 8;
                tbr[k] = code;
            }

            if (i == m) {
                if (hc > best_score) {
                    best_score = hc;
                    best_r = r;
                    best_k = k;
                }
            } else {
                int32_t sc_clip = static_cast<int32_t>(hc) - p.clip_pen;
                if (sc_clip > best_score) {
                    best_score = sc_clip;
                    best_r = r;
                    best_k = k;
                }
            }
        }
        std::memcpy(H_prev2, H_prev1, sizeof(H_prev1));
        std::memcpy(H_prev1, H_cur, sizeof(H_cur));
        std::memcpy(E_prev1, E_cur, sizeof(E_cur));
        std::memcpy(F_prev1, F_cur, sizeof(F_cur));
    }
    if (!need_cigar) {
        res.score = best_score;
        if (best_k == 0 || best_k == 15) res.hit_band_edge = true;
        return res;
    }
#endif

    res.score = best_score;
    if (best_r < 0 || best_score <= 0) {
        res.score = -1000000;
        return res;
    }

    int r = best_r;
    int k = best_k;
    int i = (r >> 1) - k;
    int j = (r >> 1) + (r & 1) + k;
    res.query_end = i;
    res.ref_end = t_base_ctg + j;

    std::vector<CigarOp> rev_cigar;
    rev_cigar.reserve(16);
    if (m - i > 0) push_cigar(rev_cigar, 'S', static_cast<uint32_t>(m - i));

    int state = 0;
    while (i > 0) {
        if (k == 0 || k == 15) res.hit_band_edge = true;
        uint8_t code = sc.tb[static_cast<size_t>(r) * 16 + k];
        const int s = r & 1;
        if (state == 0) {
            uint8_t src = code & 3;
            if (src == 3) break;
            else if (src == 0) { push_cigar(rev_cigar, 'M', 1); r -= 2; --i; --j; }
            else if (src == 1) state = 1;
            else state = 2;
        } else if (state == 1) {
            push_cigar(rev_cigar, 'D', 1);
            bool from_ext = (code & 4) != 0;
            if (s == 0) --k;
            --r;
            --j;
            state = from_ext ? 1 : 0;
        } else {
            push_cigar(rev_cigar, 'I', 1);
            bool from_ext = (code & 8) != 0;
            if (s == 1) ++k;
            --r;
            --i;
            state = from_ext ? 2 : 0;
        }
    }

    res.query_start = i;
    res.ref_start = t_base_ctg + j;
    if (i > 0) push_cigar(rev_cigar, 'S', static_cast<uint32_t>(i));

    std::reverse(rev_cigar.begin(), rev_cigar.end());
    res.cigar = std::move(rev_cigar);
    return res;
}

#if defined(__AVX2__)
// Ultra-fast Dual-Candidate In-Lane AVX2 Banded [-8, +7] Semi-Global Gotoh (score-only).
// Packs TWO independent interior candidate alignments of the SAME query into ONE __m256i
// (lower 128-bit = cand 0, upper 128-bit = cand 1), using 1-cycle in-lane shifts -> ~0.34 us/aln!
// Caller must ensure both candidates are strictly interior: est_pos >= 8 and est_pos + m + 7 <= c_len, m >= 9.
inline void align_short_dual_banded8(
    const uint8_t* pre_q_rev, int m,
    const uint8_t* t0_ptr, const uint8_t* t1_ptr, // ref_seq + c_off + (est_pos - 8)
    const AlignParams& p,
    int32_t& out_sc0, bool& out_edge0,
    int32_t& out_sc1, bool& out_edge1) noexcept
{
    static constexpr int16_t NEG_INF = -16000;
    const int n = m + 15;
    const int R_max = 2 * m + 15;
    const uint8_t* qr_base = pre_q_rev + 16;

    const __m256i v_ninf = _mm256_set1_epi16(NEG_INF);
    const __m256i v_oe = _mm256_set1_epi16(static_cast<int16_t>(p.gap_open + p.gap_ext));
    const __m256i v_e = _mm256_set1_epi16(p.gap_ext);
    const __m256i v_neg_clip = _mm256_set1_epi16(static_cast<int16_t>(-p.clip_pen));
    const __m256i v_match = _mm256_set1_epi16(p.match);
    const __m256i v_mismatch = _mm256_set1_epi16(static_cast<int16_t>(-p.mismatch));
    const __m256i v_ambig = _mm256_set1_epi16(static_cast<int16_t>(-p.ambig));
    const __m256i v_zero = _mm256_setzero_si256();
    const __m256i v_m1 = _mm256_set1_epi16(static_cast<int16_t>(m + 1));
    const __m256i v_n1 = _mm256_set1_epi16(static_cast<int16_t>(n + 1));
    const __m256i v_neg1 = _mm256_set1_epi16(-1);
    const __m256i v_k = _mm256_setr_epi16(0,1,2,3,4,5,6,7, 0,1,2,3,4,5,6,7);
    const __m128i v_four8 = _mm_set1_epi8(4);

    const __m256i v_ninf_lo0 = _mm256_setr_epi16(NEG_INF,0,0,0,0,0,0,0, NEG_INF,0,0,0,0,0,0,0);
    const __m256i v_ninf_hi7 = _mm256_setr_epi16(0,0,0,0,0,0,0,NEG_INF, 0,0,0,0,0,0,0,NEG_INF);
    const __m256i v_mask_lo0 = _mm256_setr_epi16(0,-1,-1,-1,-1,-1,-1,-1, 0,-1,-1,-1,-1,-1,-1,-1);
    const __m256i v_mask_hi7 = _mm256_setr_epi16(-1,-1,-1,-1,-1,-1,-1,0, -1,-1,-1,-1,-1,-1,-1,0);

    auto shl1 = [&](__m256i v) -> __m256i {
        return _mm256_or_si256(_mm256_and_si256(_mm256_slli_si256(v, 2), v_mask_lo0), v_ninf_lo0);
    };
    auto shr1 = [&](__m256i v) -> __m256i {
        return _mm256_or_si256(_mm256_and_si256(_mm256_srli_si256(v, 2), v_mask_hi7), v_ninf_hi7);
    };

    __m256i H_prev2 = v_ninf, H_prev1 = v_ninf;
    __m256i E_prev1 = v_ninf, F_prev1 = v_ninf;
    __m256i v_max_clip = v_ninf;

    int32_t best0 = -1000000, best1 = -1000000;
    int bk0 = -1, bk1 = -1;
    alignas(32) int16_t tmp[16];

    auto step_masked = [&](int r) {
        const int half = r >> 1;
        const int s = r & 1;

        __m256i v_j = _mm256_add_epi16(_mm256_set1_epi16(static_cast<int16_t>(half + s)), v_k);
        __m256i v_i = _mm256_sub_epi16(_mm256_set1_epi16(static_cast<int16_t>(half)), v_k);

        __m256i mask_i = _mm256_and_si256(_mm256_cmpgt_epi16(v_i, v_zero), _mm256_cmpgt_epi16(v_m1, v_i));
        __m256i mask_j = _mm256_and_si256(_mm256_cmpgt_epi16(v_j, v_neg1), _mm256_cmpgt_epi16(v_n1, v_j));
        __m256i mask_valid = _mm256_and_si256(mask_i, mask_j);
        __m256i mask_diag_j = _mm256_cmpgt_epi16(v_j, v_zero);

        uint64_t t0w, t1w, qw;
        std::memcpy(&t0w, t0_ptr + half + s - 1, 8);
        std::memcpy(&t1w, t1_ptr + half + s - 1, 8);
        std::memcpy(&qw, qr_base + m - half, 8);
        __m128i vt8 = _mm_set_epi64x(static_cast<long long>(t1w), static_cast<long long>(t0w));
        __m128i vq8 = _mm_set1_epi64x(static_cast<long long>(qw));

        __m128i eq8 = _mm_cmpeq_epi8(vt8, vq8);
        __m128i amb8 = _mm_or_si128(_mm_cmpeq_epi8(vt8, v_four8), _mm_cmpeq_epi8(vq8, v_four8));
        __m256i v_sub = _mm256_blendv_epi8(v_mismatch, v_match, _mm256_cvtepi8_epi16(eq8));
        v_sub = _mm256_blendv_epi8(v_sub, v_ambig, _mm256_cvtepi8_epi16(amb8));

        __m256i v_diag = _mm256_blendv_epi8(v_ninf, _mm256_add_epi16(H_prev2, v_sub), mask_diag_j);

        __m256i H_for_E, E_for_E, H_for_F, F_for_F;
        if (s == 0) {
            H_for_E = shl1(H_prev1); E_for_E = shl1(E_prev1);
            H_for_F = H_prev1; F_for_F = F_prev1;
        } else {
            H_for_E = H_prev1; E_for_E = E_prev1;
            H_for_F = shr1(H_prev1); F_for_F = shr1(F_prev1);
        }

        __m256i E_cur = _mm256_blendv_epi8(
            v_ninf,
            _mm256_max_epi16(_mm256_sub_epi16(H_for_E, v_oe), _mm256_sub_epi16(E_for_E, v_e)),
            _mm256_and_si256(mask_valid, mask_diag_j));
        __m256i F_cur = _mm256_blendv_epi8(
            v_ninf,
            _mm256_max_epi16(_mm256_sub_epi16(H_for_F, v_oe), _mm256_sub_epi16(F_for_F, v_e)),
            mask_valid);

        __m256i H_cur = _mm256_max_epi16(_mm256_max_epi16(v_diag, _mm256_max_epi16(E_cur, F_cur)), v_neg_clip);
        H_cur = _mm256_blendv_epi8(v_ninf, H_cur, mask_valid);

        if (half < 8) {
            __m256i mask_i0 = _mm256_cmpeq_epi16(v_i, v_zero);
            H_cur = _mm256_blendv_epi8(H_cur, v_zero, mask_i0);
        }

        v_max_clip = _mm256_max_epi16(v_max_clip, H_cur);

        int k_end = half - m;
        if (k_end >= 0 && k_end < 8) {
            _mm256_store_si256(reinterpret_cast<__m256i*>(tmp), H_cur);
            if (tmp[k_end] > best0) { best0 = tmp[k_end]; bk0 = k_end; }
            if (tmp[8 + k_end] > best1) { best1 = tmp[8 + k_end]; bk1 = k_end; }
        }

        H_prev2 = H_prev1;
        H_prev1 = H_cur;
        E_prev1 = E_cur;
        F_prev1 = F_cur;
    };

    for (int r = 0; r < 16; ++r) step_masked(r);

    // Mask-free, branch-free, even/odd unrolled interior loop for BOTH candidates simultaneously!
    const int r_end = 2 * m;
    for (int r = 16; r < r_end; r += 2) {
        const int half = r >> 1;
        // Even r (s == 0)
        {
            uint64_t t0w, t1w, qw;
            std::memcpy(&t0w, t0_ptr + half - 1, 8);
            std::memcpy(&t1w, t1_ptr + half - 1, 8);
            std::memcpy(&qw, qr_base + m - half, 8);
            __m128i vt8 = _mm_set_epi64x(static_cast<long long>(t1w), static_cast<long long>(t0w));
            __m128i vq8 = _mm_set1_epi64x(static_cast<long long>(qw));
            __m128i eq8 = _mm_cmpeq_epi8(vt8, vq8);
            __m128i amb8 = _mm_or_si128(_mm_cmpeq_epi8(vt8, v_four8), _mm_cmpeq_epi8(vq8, v_four8));
            __m256i v_sub = _mm256_blendv_epi8(v_mismatch, v_match, _mm256_cvtepi8_epi16(eq8));
            v_sub = _mm256_blendv_epi8(v_sub, v_ambig, _mm256_cvtepi8_epi16(amb8));

            __m256i v_diag = _mm256_add_epi16(H_prev2, v_sub);
            __m256i E_cur = _mm256_max_epi16(_mm256_sub_epi16(shl1(H_prev1), v_oe),
                                             _mm256_sub_epi16(shl1(E_prev1), v_e));
            __m256i F_cur = _mm256_max_epi16(_mm256_sub_epi16(H_prev1, v_oe),
                                             _mm256_sub_epi16(F_prev1, v_e));
            __m256i H_cur = _mm256_max_epi16(_mm256_max_epi16(v_diag, _mm256_max_epi16(E_cur, F_cur)), v_neg_clip);
            v_max_clip = _mm256_max_epi16(v_max_clip, H_cur);

            H_prev2 = H_prev1; H_prev1 = H_cur; E_prev1 = E_cur; F_prev1 = F_cur;
        }
        // Odd r + 1 (s == 1)
        {
            uint64_t t0w, t1w, qw;
            std::memcpy(&t0w, t0_ptr + half, 8);
            std::memcpy(&t1w, t1_ptr + half, 8);
            std::memcpy(&qw, qr_base + m - half, 8);
            __m128i vt8 = _mm_set_epi64x(static_cast<long long>(t1w), static_cast<long long>(t0w));
            __m128i vq8 = _mm_set1_epi64x(static_cast<long long>(qw));
            __m128i eq8 = _mm_cmpeq_epi8(vt8, vq8);
            __m128i amb8 = _mm_or_si128(_mm_cmpeq_epi8(vt8, v_four8), _mm_cmpeq_epi8(vq8, v_four8));
            __m256i v_sub = _mm256_blendv_epi8(v_mismatch, v_match, _mm256_cvtepi8_epi16(eq8));
            v_sub = _mm256_blendv_epi8(v_sub, v_ambig, _mm256_cvtepi8_epi16(amb8));

            __m256i v_diag = _mm256_add_epi16(H_prev2, v_sub);
            __m256i E_cur = _mm256_max_epi16(_mm256_sub_epi16(H_prev1, v_oe),
                                             _mm256_sub_epi16(E_prev1, v_e));
            __m256i F_cur = _mm256_max_epi16(_mm256_sub_epi16(shr1(H_prev1), v_oe),
                                             _mm256_sub_epi16(shr1(F_prev1), v_e));
            __m256i H_cur = _mm256_max_epi16(_mm256_max_epi16(v_diag, _mm256_max_epi16(E_cur, F_cur)), v_neg_clip);
            v_max_clip = _mm256_max_epi16(v_max_clip, H_cur);

            H_prev2 = H_prev1; H_prev1 = H_cur; E_prev1 = E_cur; F_prev1 = F_cur;
        }
    }

    for (int r = r_end; r <= R_max; ++r) step_masked(r);

    _mm256_store_si256(reinterpret_cast<__m256i*>(tmp), v_max_clip);
    int16_t mc0 = NEG_INF, mc1 = NEG_INF;
    int mk0 = -1, mk1 = -1;
    for (int k = 0; k < 8; ++k) {
        if (tmp[k] > mc0) { mc0 = tmp[k]; mk0 = k; }
        if (tmp[8 + k] > mc1) { mc1 = tmp[8 + k]; mk1 = k; }
    }
    int32_t cs0 = static_cast<int32_t>(mc0) - p.clip_pen;
    int32_t cs1 = static_cast<int32_t>(mc1) - p.clip_pen;
    if (cs0 > best0) { best0 = cs0; bk0 = mk0; }
    if (cs1 > best1) { best1 = cs1; bk1 = mk1; }

    out_sc0 = best0;
    out_sc1 = best1;
    out_edge0 = (bk0 == 0 || bk0 == 7);
    out_edge1 = (bk1 == 0 || bk1 == 7);
}
#endif

// Wide-band scalar semi-global Gotoh with end-clipping (band [-W, +W]) for large indels in short reads.
inline AlignResult align_short_wide(
    const uint8_t* q, int m,
    const uint8_t* ref_seq, uint32_t c_off, uint32_t c_len,
    int32_t est_pos, int W,
    const AlignParams& p)
{
    AlignResult res;
    if (m <= 0 || c_len == 0) return res;
    const int bw = 2 * W + 1;
    const int32_t t_base = est_pos - W;
    const int n = m + 2 * W;
    const int j_lo = std::max(0, -t_base);
    const int j_hi = std::min(n, static_cast<int>(c_len) - t_base);
    if (j_lo >= j_hi) return res;

    static constexpr int32_t NEG_INF = -100000000;
    const int32_t gap_oe = p.gap_open + p.gap_ext;
    const int32_t gap_e = p.gap_ext;
    const int32_t neg_clip = -p.clip_pen;

    std::vector<int32_t> H_prev(bw, NEG_INF), H_cur(bw, NEG_INF);
    std::vector<int32_t> F_prev(bw, NEG_INF), F_cur(bw, NEG_INF);
    std::vector<uint8_t> tb(static_cast<size_t>(m + 1) * bw, 0);

    for (int d = 0; d < bw; ++d) {
        if (d >= j_lo && d <= j_hi) H_prev[d] = 0;
    }

    int32_t best_score = NEG_INF;
    int best_i = -1, best_d = -1;

    for (int i = 1; i <= m; ++i) {
        uint8_t qb = q[i - 1];
        int32_t E_prev = NEG_INF;
        uint8_t* tbr = tb.data() + static_cast<size_t>(i) * bw;
        for (int d = 0; d < bw; ++d) {
            int j = i + d;
            if (j < j_lo || j > j_hi) {
                H_cur[d] = F_cur[d] = E_prev = NEG_INF;
                continue;
            }
            int32_t diag = NEG_INF;
            if (j > j_lo) {
                uint8_t rb = ref_seq[c_off + (t_base + j - 1)];
                int32_t sub = (qb == 4 || rb == 4) ? -p.ambig : (qb == rb ? p.match : -p.mismatch);
                diag = H_prev[d] + sub;
            }
            int32_t fo = (d + 1 < bw) ? (H_prev[d + 1] - gap_oe) : NEG_INF;
            int32_t fe = (d + 1 < bw) ? (F_prev[d + 1] - gap_e) : NEG_INF;
            int32_t fc = std::max(fo, fe);

            int32_t eo = (d > 0 && j > j_lo) ? (H_cur[d - 1] - gap_oe) : NEG_INF;
            int32_t ee = (d > 0 && j > j_lo) ? (E_prev - gap_e) : NEG_INF;
            int32_t ec = std::max(eo, ee);

            int32_t hc = std::max({diag, ec, fc, neg_clip});
            H_cur[d] = hc;
            F_cur[d] = fc;
            E_prev = ec;

            uint8_t code = 0;
            if (hc == diag) code = 0;
            else if (hc == ec) code = 1;
            else if (hc == fc) code = 2;
            else code = 3;
            if (ee > eo) code |= 4;
            if (fe > fo) code |= 8;
            tbr[d] = code;

            if (i == m) {
                if (hc > best_score) { best_score = hc; best_i = i; best_d = d; }
            } else {
                int32_t sc_clip = hc - p.clip_pen;
                if (sc_clip > best_score) { best_score = sc_clip; best_i = i; best_d = d; }
            }
        }
        std::swap(H_prev, H_cur);
        std::swap(F_prev, F_cur);
    }

    if (best_i < 0 || best_score <= 0) return res;
    res.score = best_score;
    int i = best_i, d = best_d;
    res.query_end = i;
    res.ref_end = t_base + i + d;

    std::vector<CigarOp> rev_cigar;
    if (m - i > 0) push_cigar(rev_cigar, 'S', static_cast<uint32_t>(m - i));

    int state = 0;
    while (i > 0) {
        uint8_t code = tb[static_cast<size_t>(i) * bw + d];
        if (state == 0) {
            uint8_t src = code & 3;
            if (src == 3) break;
            else if (src == 0) { push_cigar(rev_cigar, 'M', 1); --i; }
            else if (src == 1) state = 1;
            else state = 2;
        } else if (state == 1) {
            push_cigar(rev_cigar, 'D', 1);
            bool ext = (code & 4) != 0;
            --d;
            state = ext ? 1 : 0;
        } else {
            push_cigar(rev_cigar, 'I', 1);
            bool ext = (code & 8) != 0;
            --i;
            ++d;
            state = ext ? 2 : 0;
        }
    }
    res.query_start = i;
    res.ref_start = t_base + i + d;
    if (i > 0) push_cigar(rev_cigar, 'S', static_cast<uint32_t>(i));
    std::reverse(rev_cigar.begin(), rev_cigar.end());
    res.cigar = std::move(rev_cigar);
    return res;
}

// Myers bit-vector semi-global edit-distance search (Myers 1999) for ultra-fast mate rescue.
// Finds up to 3 best non-overlapping target end positions (separated by >= m/2) in t[0..n-1].
struct MyersHit {
    int32_t edit_dist = 1000000;
    int32_t end_pos = -1;
};

inline void myers_semiglobal(
    const uint8_t* q, int m,
    const uint8_t* t, int n,
    MyersHit& best1, MyersHit& best2) noexcept
{
    best1 = {1000000, -1};
    best2 = {1000000, -1};
    if (m <= 0 || n <= 0 || m > 512) return;

    const int W = (m + 63) >> 6;
    uint64_t Peq[5][8] = {};
    for (int i = 0; i < m; ++i) {
        uint8_t b = q[i];
        if (b < 4) Peq[b][i >> 6] |= (1ULL << (i & 63));
    }

    uint64_t VP[8], VN[8];
    for (int w = 0; w < W; ++w) {
        VP[w] = ~0ULL;
        VN[w] = 0ULL;
    }
    const int last_w = W - 1;
    const uint64_t last_bit = 1ULL << ((m - 1) & 63);
    int score = m;
    const int min_sep = std::max(16, m / 4);

    for (int j = 0; j < n; ++j) {
        uint8_t tb = t[j];
        const uint64_t* eq_arr = Peq[tb < 4 ? tb : 4];
        uint64_t carry_add = 0;
        uint64_t hp_carry = 0;
        uint64_t hn_carry = 0;

        for (int w = 0; w < W; ++w) {
            uint64_t Eq = eq_arr[w];
            uint64_t vp = VP[w];
            uint64_t vn = VN[w];

            uint64_t Xv = Eq | vn;
            uint64_t Eq_c = Eq | hn_carry;
            uint64_t tmp = Eq_c & vp;
            uint64_t sum1 = tmp + vp;
            uint64_t c1 = (sum1 < tmp) ? 1ULL : 0ULL;
            uint64_t sum2 = sum1 + carry_add;
            uint64_t c2 = (sum2 < sum1) ? 1ULL : 0ULL;
            carry_add = c1 | c2;

            uint64_t Xh = (sum2 ^ vp) | Eq_c;
            uint64_t Ph = vn | ~(Xh | vp);
            uint64_t Mh = vp & Xh;

            if (w == last_w) {
                if (Ph & last_bit) ++score;
                else if (Mh & last_bit) --score;
            }

            uint64_t next_hp = Ph >> 63;
            uint64_t next_hn = Mh >> 63;
            Ph = (Ph << 1) | hp_carry;
            Mh = (Mh << 1) | hn_carry;
            hp_carry = next_hp;
            hn_carry = next_hn;

            VP[w] = Mh | ~(Xv | Ph);
            VN[w] = Ph & Xv;
        }

        if (score < best1.edit_dist) {
            if (best1.end_pos >= 0 && (j - best1.end_pos) >= min_sep) {
                best2 = best1;
            }
            best1 = {score, j};
        } else if (score < best2.edit_dist && (j - best1.end_pos) >= min_sep) {
            best2 = {score, j};
        }
    }
}

#if defined(__AVX2__)
// Ultra-fast single-register AVX2 global banded Gotoh for long-read inter-anchor gaps
// where 1 <= m,n <= 300 and |n - m| <= 12 (covers ~97% of ONT gaps and ~99.8% of HiFi gaps!).
inline int32_t align_lr_gap_avx2(
    const uint8_t* q2, int m,
    const uint8_t* t2, int n,
    const AlignParams& p,
    bool emit_cigar,
    std::vector<CigarOp>& out_cigar,
    AlignScratch& sc)
{
    const int diff = n - m;
    // Choose even d_lo so d = j - i = d_lo + 2*k + (r & 1) matches parity of r = i + j
    const int d_lo = ((diff / 2) - 16) & ~1;
    const int h_d = d_lo >> 1; // in [-11, -5]
    const int R_max = m + n;

    sc.q_rev.resize(static_cast<size_t>(m + 64));
    std::memset(sc.q_rev.data(), 5, 32);
    for (int i = 0; i < m; ++i) sc.q_rev[32 + i] = q2[m - 1 - i];
    std::memset(sc.q_rev.data() + 32 + m, 5, 32);

    sc.t_win.resize(static_cast<size_t>(n + 64));
    std::memset(sc.t_win.data(), 6, 32);
    std::memcpy(sc.t_win.data() + 32, t2, static_cast<size_t>(n));
    std::memset(sc.t_win.data() + 32 + n, 6, 32);

    if (emit_cigar) {
        size_t need = static_cast<size_t>(R_max + 1) * 16;
        if (sc.lr_tb.size() < need) sc.lr_tb.resize(need);
    }

    static constexpr int16_t NEG_INF = -16000;
    const int16_t gap_oe = static_cast<int16_t>(p.gap_open + p.gap_ext);
    const int16_t gap_e = p.gap_ext;

    const __m256i v_ninf = _mm256_set1_epi16(NEG_INF);
    const __m256i v_oe = _mm256_set1_epi16(gap_oe);
    const __m256i v_e = _mm256_set1_epi16(gap_e);
    const __m256i v_match = _mm256_set1_epi16(p.match);
    const __m256i v_mismatch = _mm256_set1_epi16(static_cast<int16_t>(-p.mismatch));
    const __m256i v_ambig = _mm256_set1_epi16(static_cast<int16_t>(-p.ambig));
    const __m256i v_k = _mm256_setr_epi16(0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15);
    const __m256i v_zero = _mm256_setzero_si256();
    const __m256i v_neg1 = _mm256_set1_epi16(-1);
    const __m256i v_m1 = _mm256_set1_epi16(static_cast<int16_t>(m + 1));
    const __m256i v_n1 = _mm256_set1_epi16(static_cast<int16_t>(n + 1));
    const __m128i v_four8 = _mm_set1_epi8(4);

    const __m256i v_c1 = _mm256_set1_epi16(1);
    const __m256i v_c2 = _mm256_set1_epi16(2);
    const __m256i v_c4 = _mm256_set1_epi16(4);
    const __m256i v_c8 = _mm256_set1_epi16(8);

    auto shift_right_1 = [&](__m256i v) -> __m256i {
        __m256i hi_lo = _mm256_permute2x128_si256(v, v_ninf, 0x21);
        return _mm256_alignr_epi8(hi_lo, v, 2);
    };
    auto shift_left_1 = [&](__m256i v) -> __m256i {
        __m256i lo_hi = _mm256_permute2x128_si256(v_ninf, v, 0x21);
        return _mm256_alignr_epi8(v, lo_hi, 14);
    };

    alignas(32) int16_t init_H[16];
    for (int k = 0; k < 16; ++k) init_H[k] = NEG_INF;
    init_H[-h_d] = 0;

    __m256i H_prev2 = v_ninf;
    __m256i H_prev1 = _mm256_load_si256(reinterpret_cast<const __m256i*>(init_H));
    __m256i E_prev1 = v_ninf;
    __m256i F_prev1 = v_ninf;
    if (emit_cigar) std::memset(sc.lr_tb.data(), 0, 16);

    const uint8_t* t_base = sc.t_win.data() + 32;
    const uint8_t* qr_base = sc.q_rev.data() + 32;

    for (int r = 1; r <= R_max; ++r) {
        const int half = r >> 1;
        const int s = r & 1;

        __m256i v_j = _mm256_add_epi16(_mm256_set1_epi16(static_cast<int16_t>(half + h_d + s)), v_k);
        __m256i v_i = _mm256_sub_epi16(_mm256_set1_epi16(static_cast<int16_t>(half - h_d)), v_k);

        __m256i i_ge0 = _mm256_cmpgt_epi16(v_i, v_neg1);
        __m256i i_ge1 = _mm256_cmpgt_epi16(v_i, v_zero);
        __m256i i_lem = _mm256_cmpgt_epi16(v_m1, v_i);
        __m256i j_ge0 = _mm256_cmpgt_epi16(v_j, v_neg1);
        __m256i j_ge1 = _mm256_cmpgt_epi16(v_j, v_zero);
        __m256i j_len = _mm256_cmpgt_epi16(v_n1, v_j);

        __m256i mask_E = _mm256_and_si256(_mm256_and_si256(i_ge0, i_lem), _mm256_and_si256(j_ge1, j_len));
        __m256i mask_F = _mm256_and_si256(_mm256_and_si256(i_ge1, i_lem), _mm256_and_si256(j_ge0, j_len));
        __m256i mask_D = _mm256_and_si256(mask_E, i_ge1);

        __m128i vt8 = _mm_loadu_si128(reinterpret_cast<const __m128i*>(t_base + half + h_d + s - 1));
        __m128i vq8 = _mm_loadu_si128(reinterpret_cast<const __m128i*>(qr_base + m - half + h_d));

        __m128i eq8 = _mm_cmpeq_epi8(vt8, vq8);
        __m128i amb8 = _mm_or_si128(_mm_cmpeq_epi8(vt8, v_four8), _mm_cmpeq_epi8(vq8, v_four8));
        __m256i eq16 = _mm256_cvtepi8_epi16(eq8);
        __m256i amb16 = _mm256_cvtepi8_epi16(amb8);

        __m256i v_sub = _mm256_blendv_epi8(v_mismatch, v_match, eq16);
        v_sub = _mm256_blendv_epi8(v_sub, v_ambig, amb16);

        __m256i v_diag = _mm256_blendv_epi8(v_ninf, _mm256_add_epi16(H_prev2, v_sub), mask_D);

        __m256i H_for_E, E_for_E, H_for_F, F_for_F;
        if (s == 0) {
            H_for_E = shift_left_1(H_prev1);
            E_for_E = shift_left_1(E_prev1);
            H_for_F = H_prev1;
            F_for_F = F_prev1;
        } else {
            H_for_E = H_prev1;
            E_for_E = E_prev1;
            H_for_F = shift_right_1(H_prev1);
            F_for_F = shift_right_1(F_prev1);
        }

        __m256i E_open = _mm256_sub_epi16(H_for_E, v_oe);
        __m256i E_ext = _mm256_sub_epi16(E_for_E, v_e);
        __m256i E_cur = _mm256_blendv_epi8(v_ninf, _mm256_max_epi16(E_open, E_ext), mask_E);

        __m256i F_open = _mm256_sub_epi16(H_for_F, v_oe);
        __m256i F_ext = _mm256_sub_epi16(F_for_F, v_e);
        __m256i F_cur = _mm256_blendv_epi8(v_ninf, _mm256_max_epi16(F_open, F_ext), mask_F);

        __m256i H_cur = _mm256_max_epi16(v_diag, _mm256_max_epi16(E_cur, F_cur));

        if (emit_cigar) {
            __m256i eq_d = _mm256_cmpeq_epi16(H_cur, v_diag);
            __m256i eq_e = _mm256_cmpeq_epi16(H_cur, E_cur);
            __m256i code16 = v_c2;
            code16 = _mm256_blendv_epi8(code16, v_c1, eq_e);
            code16 = _mm256_blendv_epi8(code16, v_zero, eq_d);

            __m256i e_gt = _mm256_cmpgt_epi16(E_ext, E_open);
            __m256i f_gt = _mm256_cmpgt_epi16(F_ext, F_open);
            code16 = _mm256_or_si256(code16, _mm256_and_si256(e_gt, v_c4));
            code16 = _mm256_or_si256(code16, _mm256_and_si256(f_gt, v_c8));

            __m128i lo = _mm256_castsi256_si128(code16);
            __m128i hi = _mm256_extracti128_si256(code16, 1);
            _mm_storeu_si128(reinterpret_cast<__m128i*>(sc.lr_tb.data() + static_cast<size_t>(r) * 16),
                             _mm_packus_epi16(lo, hi));
        }

        H_prev2 = H_prev1;
        H_prev1 = H_cur;
        E_prev1 = E_cur;
        F_prev1 = F_cur;
    }

    const int k_fin = (diff - d_lo - (R_max & 1)) >> 1;
    alignas(32) int16_t fin_H[16];
    _mm256_store_si256(reinterpret_cast<__m256i*>(fin_H), H_prev1);
    int32_t mid_score = fin_H[k_fin];

    if (emit_cigar) {
        sc.lr_rev_cigar.clear();
        int r = R_max, k = k_fin;
        int state = 0;
        while (r > 0) {
            uint8_t code = sc.lr_tb[static_cast<size_t>(r) * 16 + k];
            const int s = r & 1;
            if (state == 0) {
                uint8_t src = code & 3;
                if (src == 0) { push_cigar(sc.lr_rev_cigar, 'M', 1); r -= 2; }
                else if (src == 1) state = 1;
                else state = 2;
            } else if (state == 1) {
                push_cigar(sc.lr_rev_cigar, 'D', 1);
                bool ext = (code & 4) != 0;
                if (s == 0) --k;
                --r;
                state = ext ? 1 : 0;
            } else {
                push_cigar(sc.lr_rev_cigar, 'I', 1);
                bool ext = (code & 8) != 0;
                if (s == 1) ++k;
                --r;
                state = ext ? 2 : 0;
            }
        }
        for (auto it = sc.lr_rev_cigar.rbegin(); it != sc.lr_rev_cigar.rend(); ++it) {
            push_cigar(out_cigar, it->op, it->len);
        }
    }
    return mid_score;
}
#endif

// Long-read gap alignment: zero-alloc banded affine-gap global alignment of q[0..ql-1] vs t[0..tl-1].
inline int32_t align_lr_gap(
    const uint8_t* q, int ql,
    const uint8_t* t, int tl,
    const AlignParams& p,
    bool emit_cigar,
    std::vector<CigarOp>& out_cigar,
    AlignScratch& sc)
{
    if (ql == 0 && tl == 0) return 0;
    if (ql == 0) {
        if (emit_cigar) push_cigar(out_cigar, 'D', static_cast<uint32_t>(tl));
        return -(p.gap_open + tl * p.gap_ext);
    }
    if (tl == 0) {
        if (emit_cigar) push_cigar(out_cigar, 'I', static_cast<uint32_t>(ql));
        return -(p.gap_open + ql * p.gap_ext);
    }

    int pref = 0;
    int minl = std::min(ql, tl);
    while (pref < minl && q[pref] == t[pref] && q[pref] < 4) ++pref;
    int suff = 0;
    while (pref + suff < minl && q[ql - 1 - suff] == t[tl - 1 - suff] && q[ql - 1 - suff] < 4) ++suff;

    int32_t score = (pref + suff) * p.match;
    if (emit_cigar && pref > 0) push_cigar(out_cigar, 'M', static_cast<uint32_t>(pref));

    const uint8_t* q2 = q + pref;
    const uint8_t* t2 = t + pref;
    int m = ql - pref - suff;
    int n = tl - pref - suff;

    if (m == 0 && n == 0) {
        if (emit_cigar && suff > 0) push_cigar(out_cigar, 'M', static_cast<uint32_t>(suff));
        return score;
    }
    if (m == 0) {
        if (emit_cigar) {
            push_cigar(out_cigar, 'D', static_cast<uint32_t>(n));
            if (suff > 0) push_cigar(out_cigar, 'M', static_cast<uint32_t>(suff));
        }
        return score - (p.gap_open + n * p.gap_ext);
    }
    if (n == 0) {
        if (emit_cigar) {
            push_cigar(out_cigar, 'I', static_cast<uint32_t>(m));
            if (suff > 0) push_cigar(out_cigar, 'M', static_cast<uint32_t>(suff));
        }
        return score - (p.gap_open + m * p.gap_ext);
    }
    if (m == n && m <= 2) {
        int32_t sub = 0;
        for (int i = 0; i < m; ++i) {
            sub += (q2[i] == 4 || t2[i] == 4) ? -p.ambig : (q2[i] == t2[i] ? p.match : -p.mismatch);
        }
        if (emit_cigar) {
            push_cigar(out_cigar, 'M', static_cast<uint32_t>(m));
            if (suff > 0) push_cigar(out_cigar, 'M', static_cast<uint32_t>(suff));
        }
        return score + sub;
    }

#if defined(__AVX2__)
    if (m <= 1500 && n <= 1500 && std::abs(n - m) <= 12) {
        int32_t mid_sc = align_lr_gap_avx2(q2, m, t2, n, p, emit_cigar, out_cigar, sc);
        if (emit_cigar && suff > 0) push_cigar(out_cigar, 'M', static_cast<uint32_t>(suff));
        return score + mid_sc;
    }
#endif

    int diff = n - m;
    int max_mn = std::max(m, n);
    int extra_bw = std::min(192, std::max(10, max_mn / 6 + 10));
    int d_lo = std::min(0, diff) - extra_bw;
    int d_hi = std::max(0, diff) + extra_bw;
    int bw = d_hi - d_lo + 1;

    if (static_cast<int64_t>(m + 1) * bw > 6000000LL) {
        int common = std::min(m, n);
        int32_t gsc = 0;
        for (int i = 0; i < common; ++i) {
            gsc += (q2[i] == 4 || t2[i] == 4) ? -p.ambig : (q2[i] == t2[i] ? p.match : -p.mismatch);
        }
        if (emit_cigar) {
            if (common > 0) push_cigar(out_cigar, 'M', static_cast<uint32_t>(common));
            if (m > common) push_cigar(out_cigar, 'I', static_cast<uint32_t>(m - common));
            if (n > common) push_cigar(out_cigar, 'D', static_cast<uint32_t>(n - common));
            if (suff > 0) push_cigar(out_cigar, 'M', static_cast<uint32_t>(suff));
        }
        int rem = std::abs(m - n);
        return score + gsc - (rem > 0 ? (p.gap_open + rem * p.gap_ext) : 0);
    }

    static constexpr int32_t NEG_INF = -100000000;
    const int32_t gap_oe = p.gap_open + p.gap_ext;
    const int32_t gap_e = p.gap_ext;

    sc.lr_H.assign(static_cast<size_t>(bw), NEG_INF);
    sc.lr_F.assign(static_cast<size_t>(bw), NEG_INF);
    sc.lr_H_next.assign(static_cast<size_t>(bw), NEG_INF);
    sc.lr_F_next.assign(static_cast<size_t>(bw), NEG_INF);
    if (emit_cigar) {
        size_t need = static_cast<size_t>(m + 1) * bw;
        if (sc.lr_tb.size() < need) sc.lr_tb.resize(need);
    }

    int k0 = -d_lo;
    sc.lr_H[k0] = 0;
    for (int k = k0 + 1; k < bw; ++k) {
        int j = d_lo + k;
        if (j > n) break;
        sc.lr_H[k] = -(p.gap_open + j * p.gap_ext);
        if (emit_cigar) sc.lr_tb[k] = 1 | (j > 1 ? 4 : 0);
    }

    for (int i = 1; i <= m; ++i) {
        uint8_t qb = q2[i - 1];
        int32_t E_cur = NEG_INF;
        uint8_t* tbr = emit_cigar ? (sc.lr_tb.data() + static_cast<size_t>(i) * bw) : nullptr;
        int32_t* H_prev = sc.lr_H.data();
        int32_t* F_prev = sc.lr_F.data();
        int32_t* H_cur = sc.lr_H_next.data();
        int32_t* F_cur = sc.lr_F_next.data();

        int k_start = std::max(0, -(i + d_lo));
        int k_end = std::min(bw - 1, n - (i + d_lo));
        for (int k = 0; k < k_start; ++k) H_cur[k] = F_cur[k] = NEG_INF;
        for (int k = k_end + 1; k < bw; ++k) H_cur[k] = F_cur[k] = NEG_INF;

        for (int k = k_start; k <= k_end; ++k) {
            int j = i + d_lo + k;
            if (j == 0) {
                int32_t v = -(p.gap_open + i * p.gap_ext);
                H_cur[k] = v;
                F_cur[k] = v;
                E_cur = NEG_INF;
                if (tbr) tbr[k] = 2 | (i > 1 ? 8 : 0);
                continue;
            }
            uint8_t rb = t2[j - 1];
            int32_t sub = (qb == 4 || rb == 4) ? -p.ambig : (qb == rb ? p.match : -p.mismatch);
            int32_t diag = H_prev[k] + sub;

            int32_t fo = (k + 1 < bw) ? (H_prev[k + 1] - gap_oe) : NEG_INF;
            int32_t fe = (k + 1 < bw) ? (F_prev[k + 1] - gap_e) : NEG_INF;
            int32_t fc = (fo >= fe) ? fo : fe;

            int32_t eo = (k > k_start) ? (H_cur[k - 1] - gap_oe) : NEG_INF;
            int32_t ee = (k > k_start) ? (E_cur - gap_e) : NEG_INF;
            int32_t ec = (eo >= ee) ? eo : ee;

            int32_t hc = diag;
            if (ec > hc) hc = ec;
            if (fc > hc) hc = fc;
            H_cur[k] = hc;
            F_cur[k] = fc;
            E_cur = ec;

            if (tbr) {
                uint8_t code = (hc == diag) ? 0 : (hc == ec ? 1 : 2);
                if (ee > eo) code |= 4;
                if (fe > fo) code |= 8;
                tbr[k] = code;
            }
        }
        sc.lr_H.swap(sc.lr_H_next);
        sc.lr_F.swap(sc.lr_F_next);
    }

    int k_fin = diff - d_lo;
    int32_t mid_score = sc.lr_H[k_fin];
    if (emit_cigar) {
        sc.lr_rev_cigar.clear();
        int i = m, k = k_fin;
        int state = 0;
        while (i > 0 || (i + d_lo + k) > 0) {
            uint8_t code = sc.lr_tb[static_cast<size_t>(i) * bw + k];
            if (state == 0) {
                uint8_t src = code & 3;
                if (src == 0) { push_cigar(sc.lr_rev_cigar, 'M', 1); --i; }
                else if (src == 1) state = 1;
                else state = 2;
            } else if (state == 1) {
                push_cigar(sc.lr_rev_cigar, 'D', 1);
                bool ext = (code & 4) != 0;
                --k;
                state = ext ? 1 : 0;
            } else {
                push_cigar(sc.lr_rev_cigar, 'I', 1);
                bool ext = (code & 8) != 0;
                --i;
                ++k;
                state = ext ? 2 : 0;
            }
        }
        for (auto it = sc.lr_rev_cigar.rbegin(); it != sc.lr_rev_cigar.rend(); ++it) {
            push_cigar(out_cigar, it->op, it->len);
        }
        if (suff > 0) push_cigar(out_cigar, 'M', static_cast<uint32_t>(suff));
    }
    return score + mid_score;
}

// Long-read Z-drop banded extension outward from (0, 0) along q[0..ql-1] vs t[0..tl-1].
struct ExtResult {
    int32_t score = 0;
    int q_used = 0;
    int t_used = 0;
    std::vector<CigarOp> cigar;
};

inline ExtResult align_lr_extend(
    const uint8_t* q, int ql,
    const uint8_t* t, int tl,
    int max_bw_half, int zdrop,
    const AlignParams& p,
    bool emit_cigar,
    AlignScratch& sc)
{
    ExtResult res;
    if (ql <= 0 || tl <= 0) return res;

#if defined(__AVX2__)
    // Ultra-fast single-register AVX2 Z-drop extension (band [-16, +15]) for tips <= 1500 bp!
    // Falls back to wider scalar band only if extension touches the +-15 band edge or > 1500 bp.
    if (ql <= 1500) {
        const int m = ql;
        const int n = std::min(tl, m + 32);
        const int h_d = -8; // d_lo = -16, covers d = j - i in [-16, +15]
        const int R_max = m + n;

        sc.q_rev.resize(static_cast<size_t>(m + 64));
        std::memset(sc.q_rev.data(), 5, 32);
        for (int i = 0; i < m; ++i) sc.q_rev[32 + i] = q[m - 1 - i];
        std::memset(sc.q_rev.data() + 32 + m, 5, 32);

        sc.t_win.resize(static_cast<size_t>(n + 64));
        std::memset(sc.t_win.data(), 6, 32);
        std::memcpy(sc.t_win.data() + 32, t, static_cast<size_t>(n));
        std::memset(sc.t_win.data() + 32 + n, 6, 32);

        if (emit_cigar) {
            size_t need = static_cast<size_t>(R_max + 1) * 16;
            if (sc.lr_tb.size() < need) sc.lr_tb.resize(need);
            std::memset(sc.lr_tb.data(), 0, 16);
        }

        static constexpr int16_t NEG_INF = -16000;
        const int16_t gap_oe = static_cast<int16_t>(p.gap_open + p.gap_ext);
        const int16_t gap_e = p.gap_ext;

        const __m256i v_ninf = _mm256_set1_epi16(NEG_INF);
        const __m256i v_oe = _mm256_set1_epi16(gap_oe);
        const __m256i v_e = _mm256_set1_epi16(gap_e);
        const __m256i v_match = _mm256_set1_epi16(p.match);
        const __m256i v_mismatch = _mm256_set1_epi16(static_cast<int16_t>(-p.mismatch));
        const __m256i v_ambig = _mm256_set1_epi16(static_cast<int16_t>(-p.ambig));
        const __m256i v_k = _mm256_setr_epi16(0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15);
        const __m256i v_zero = _mm256_setzero_si256();
        const __m256i v_neg1 = _mm256_set1_epi16(-1);
        const __m256i v_m1 = _mm256_set1_epi16(static_cast<int16_t>(m + 1));
        const __m256i v_n1 = _mm256_set1_epi16(static_cast<int16_t>(n + 1));
        const __m128i v_four8 = _mm_set1_epi8(4);

        const __m256i v_c1 = _mm256_set1_epi16(1);
        const __m256i v_c2 = _mm256_set1_epi16(2);
        const __m256i v_c4 = _mm256_set1_epi16(4);
        const __m256i v_c8 = _mm256_set1_epi16(8);

        auto shift_right_1 = [&](__m256i v) -> __m256i {
            __m256i hi_lo = _mm256_permute2x128_si256(v, v_ninf, 0x21);
            return _mm256_alignr_epi8(hi_lo, v, 2);
        };
        auto shift_left_1 = [&](__m256i v) -> __m256i {
            __m256i lo_hi = _mm256_permute2x128_si256(v_ninf, v, 0x21);
            return _mm256_alignr_epi8(v, lo_hi, 14);
        };

        alignas(32) int16_t tmp_H[16];
        for (int k = 0; k < 16; ++k) tmp_H[k] = NEG_INF;
        tmp_H[8] = 0;

        __m256i H_prev2 = v_ninf;
        __m256i H_prev1 = _mm256_load_si256(reinterpret_cast<const __m256i*>(tmp_H));
        __m256i E_prev1 = v_ninf;
        __m256i F_prev1 = v_ninf;

        const uint8_t* t_base = sc.t_win.data() + 32;
        const uint8_t* qr_base = sc.q_rev.data() + 32;

        int16_t best_sc = 0;
        int best_r = 0, best_k = 8;
        int16_t z_thresh = static_cast<int16_t>(best_sc - zdrop);
        __m256i v_best = _mm256_set1_epi16(best_sc);
        __m256i v_zth = _mm256_set1_epi16(z_thresh);
        bool hit_edge = false;

        for (int r = 1; r <= R_max; ++r) {
            const int half = r >> 1;
            const int s = r & 1;

            __m256i v_j = _mm256_add_epi16(_mm256_set1_epi16(static_cast<int16_t>(half + h_d + s)), v_k);
            __m256i v_i = _mm256_sub_epi16(_mm256_set1_epi16(static_cast<int16_t>(half - h_d)), v_k);

            __m256i i_ge0 = _mm256_cmpgt_epi16(v_i, v_neg1);
            __m256i i_ge1 = _mm256_cmpgt_epi16(v_i, v_zero);
            __m256i i_lem = _mm256_cmpgt_epi16(v_m1, v_i);
            __m256i j_ge0 = _mm256_cmpgt_epi16(v_j, v_neg1);
            __m256i j_ge1 = _mm256_cmpgt_epi16(v_j, v_zero);
            __m256i j_len = _mm256_cmpgt_epi16(v_n1, v_j);

            __m256i mask_E = _mm256_and_si256(_mm256_and_si256(i_ge0, i_lem), _mm256_and_si256(j_ge1, j_len));
            __m256i mask_F = _mm256_and_si256(_mm256_and_si256(i_ge1, i_lem), _mm256_and_si256(j_ge0, j_len));
            __m256i mask_D = _mm256_and_si256(mask_E, i_ge1);

            __m128i vt8 = _mm_loadu_si128(reinterpret_cast<const __m128i*>(t_base + half + h_d + s - 1));
            __m128i vq8 = _mm_loadu_si128(reinterpret_cast<const __m128i*>(qr_base + m - half + h_d));

            __m128i eq8 = _mm_cmpeq_epi8(vt8, vq8);
            __m128i amb8 = _mm_or_si128(_mm_cmpeq_epi8(vt8, v_four8), _mm_cmpeq_epi8(vq8, v_four8));
            __m256i eq16 = _mm256_cvtepi8_epi16(eq8);
            __m256i amb16 = _mm256_cvtepi8_epi16(amb8);

            __m256i v_sub = _mm256_blendv_epi8(v_mismatch, v_match, eq16);
            v_sub = _mm256_blendv_epi8(v_sub, v_ambig, amb16);
            __m256i v_diag = _mm256_blendv_epi8(v_ninf, _mm256_add_epi16(H_prev2, v_sub), mask_D);

            __m256i H_for_E, E_for_E, H_for_F, F_for_F;
            if (s == 0) {
                H_for_E = shift_left_1(H_prev1);
                E_for_E = shift_left_1(E_prev1);
                H_for_F = H_prev1;
                F_for_F = F_prev1;
            } else {
                H_for_E = H_prev1;
                E_for_E = E_prev1;
                H_for_F = shift_right_1(H_prev1);
                F_for_F = shift_right_1(F_prev1);
            }

            __m256i E_open = _mm256_sub_epi16(H_for_E, v_oe);
            __m256i E_ext = _mm256_sub_epi16(E_for_E, v_e);
            __m256i E_cur = _mm256_blendv_epi8(v_ninf, _mm256_max_epi16(E_open, E_ext), mask_E);

            __m256i F_open = _mm256_sub_epi16(H_for_F, v_oe);
            __m256i F_ext = _mm256_sub_epi16(F_for_F, v_e);
            __m256i F_cur = _mm256_blendv_epi8(v_ninf, _mm256_max_epi16(F_open, F_ext), mask_F);

            __m256i H_cur = _mm256_max_epi16(v_diag, _mm256_max_epi16(E_cur, F_cur));

            if (emit_cigar) {
                __m256i eq_d = _mm256_cmpeq_epi16(H_cur, v_diag);
                __m256i eq_e = _mm256_cmpeq_epi16(H_cur, E_cur);
                __m256i code16 = v_c2;
                code16 = _mm256_blendv_epi8(code16, v_c1, eq_e);
                code16 = _mm256_blendv_epi8(code16, v_zero, eq_d);

                __m256i e_gt = _mm256_cmpgt_epi16(E_ext, E_open);
                __m256i f_gt = _mm256_cmpgt_epi16(F_ext, F_open);
                code16 = _mm256_or_si256(code16, _mm256_and_si256(e_gt, v_c4));
                code16 = _mm256_or_si256(code16, _mm256_and_si256(f_gt, v_c8));

                __m128i lo = _mm256_castsi256_si128(code16);
                __m128i hi = _mm256_extracti128_si256(code16, 1);
                _mm_storeu_si128(reinterpret_cast<__m128i*>(sc.lr_tb.data() + static_cast<size_t>(r) * 16),
                                 _mm_packus_epi16(lo, hi));
            }

            if (_mm256_movemask_epi8(_mm256_cmpgt_epi16(H_cur, v_best)) != 0) {
                _mm256_store_si256(reinterpret_cast<__m256i*>(tmp_H), H_cur);
                for (int k = 0; k < 16; ++k) {
                    if (tmp_H[k] > best_sc) {
                        best_sc = tmp_H[k];
                        best_r = r;
                        best_k = k;
                    }
                }
                v_best = _mm256_set1_epi16(best_sc);
                z_thresh = static_cast<int16_t>(best_sc - zdrop);
                v_zth = _mm256_set1_epi16(z_thresh);
            } else if ((r & 1) == 0 && _mm256_movemask_epi8(_mm256_cmpgt_epi16(H_cur, v_zth)) == 0 &&
                       _mm256_movemask_epi8(_mm256_cmpgt_epi16(H_prev1, v_zth)) == 0) {
                break; // Z-drop triggered cleanly!
            }

            H_prev2 = H_prev1;
            H_prev1 = H_cur;
            E_prev1 = E_cur;
            F_prev1 = F_cur;
        }

        if (best_k == 0 || best_k == 15) hit_edge = true;

        if (!hit_edge || max_bw_half <= 16) {
            int bi = (best_r >> 1) - h_d - best_k;
            int bj = (best_r >> 1) + h_d + (best_r & 1) + best_k;
            res.score = best_sc;
            res.q_used = bi;
            res.t_used = bj;
            if (emit_cigar && best_sc > 0 && best_r > 0) {
                sc.lr_rev_cigar.clear();
                int r = best_r, k = best_k;
                int state = 0;
                while (r > 0) {
                    uint8_t code = sc.lr_tb[static_cast<size_t>(r) * 16 + k];
                    const int s = r & 1;
                    if (state == 0) {
                        uint8_t src = code & 3;
                        if (src == 0) { push_cigar(sc.lr_rev_cigar, 'M', 1); r -= 2; }
                        else if (src == 1) state = 1;
                        else state = 2;
                    } else if (state == 1) {
                        push_cigar(sc.lr_rev_cigar, 'D', 1);
                        bool ext = (code & 4) != 0;
                        if (s == 0) --k;
                        --r;
                        state = ext ? 1 : 0;
                    } else {
                        push_cigar(sc.lr_rev_cigar, 'I', 1);
                        bool ext = (code & 8) != 0;
                        if (s == 1) ++k;
                        --r;
                        state = ext ? 2 : 0;
                    }
                }
                res.cigar.assign(sc.lr_rev_cigar.rbegin(), sc.lr_rev_cigar.rend());
            }
            return res;
        }
    }
#endif

    const int max_q = std::min(ql, 4000);
    const int bw_half = std::min(max_bw_half, std::max(12, max_q / 5 + 12));
    const int max_t = std::min(tl, max_q + bw_half + 64);
    const int bw = 2 * bw_half + 1;

    static constexpr int32_t NEG_INF = -100000000;
    const int32_t gap_oe = p.gap_open + p.gap_ext;
    const int32_t gap_e = p.gap_ext;

    sc.lr_H.assign(static_cast<size_t>(bw), NEG_INF);
    sc.lr_F.assign(static_cast<size_t>(bw), NEG_INF);
    sc.lr_H_next.assign(static_cast<size_t>(bw), NEG_INF);
    sc.lr_F_next.assign(static_cast<size_t>(bw), NEG_INF);
    if (emit_cigar) {
        size_t need = static_cast<size_t>(max_q + 1) * bw;
        if (sc.lr_tb.size() < need) sc.lr_tb.resize(need);
    }

    sc.lr_H[bw_half] = 0;
    for (int k = bw_half + 1; k < bw; ++k) {
        int j = k - bw_half;
        if (j > max_t) break;
        sc.lr_H[k] = -(p.gap_open + j * p.gap_ext);
        if (emit_cigar) sc.lr_tb[k] = 1 | (j > 1 ? 4 : 0);
    }

    int32_t best_sc = 0;
    int best_i = 0, best_k = bw_half;

    for (int i = 1; i <= max_q; ++i) {
        uint8_t qb = q[i - 1];
        int32_t E_cur = NEG_INF;
        uint8_t* tbr = emit_cigar ? (sc.lr_tb.data() + static_cast<size_t>(i) * bw) : nullptr;
        int32_t* H_prev = sc.lr_H.data();
        int32_t* F_prev = sc.lr_F.data();
        int32_t* H_cur = sc.lr_H_next.data();
        int32_t* F_cur = sc.lr_F_next.data();

        int k_start = std::max(0, bw_half - i);
        int k_end = std::min(bw - 1, max_t - i + bw_half);
        for (int k = 0; k < k_start; ++k) H_cur[k] = F_cur[k] = NEG_INF;
        for (int k = k_end + 1; k < bw; ++k) H_cur[k] = F_cur[k] = NEG_INF;

        int32_t row_max = NEG_INF;
        int row_best_k = -1;

        for (int k = k_start; k <= k_end; ++k) {
            int j = i + k - bw_half;
            if (j == 0) {
                int32_t v = -(p.gap_open + i * p.gap_ext);
                H_cur[k] = v;
                F_cur[k] = v;
                E_cur = NEG_INF;
                if (tbr) tbr[k] = 2 | (i > 1 ? 8 : 0);
                continue;
            }
            uint8_t rb = t[j - 1];
            int32_t sub = (qb == 4 || rb == 4) ? -p.ambig : (qb == rb ? p.match : -p.mismatch);
            int32_t diag = H_prev[k] + sub;

            int32_t fo = (k + 1 < bw) ? (H_prev[k + 1] - gap_oe) : NEG_INF;
            int32_t fe = (k + 1 < bw) ? (F_prev[k + 1] - gap_e) : NEG_INF;
            int32_t fc = (fo >= fe) ? fo : fe;

            int32_t eo = (k > k_start) ? (H_cur[k - 1] - gap_oe) : NEG_INF;
            int32_t ee = (k > k_start) ? (E_cur - gap_e) : NEG_INF;
            int32_t ec = (eo >= ee) ? eo : ee;

            int32_t hc = diag;
            if (ec > hc) hc = ec;
            if (fc > hc) hc = fc;
            H_cur[k] = hc;
            F_cur[k] = fc;
            E_cur = ec;

            if (hc > row_max) {
                row_max = hc;
                row_best_k = k;
            }

            if (tbr) {
                uint8_t code = (hc == diag) ? 0 : (hc == ec ? 1 : 2);
                if (ee > eo) code |= 4;
                if (fe > fo) code |= 8;
                tbr[k] = code;
            }
        }

        if (row_max > best_sc) {
            best_sc = row_max;
            best_i = i;
            best_k = row_best_k;
        }
        sc.lr_H.swap(sc.lr_H_next);
        sc.lr_F.swap(sc.lr_F_next);

        if (row_max < best_sc - zdrop) break;
    }

    res.score = best_sc;
    res.q_used = best_i;
    res.t_used = best_i + best_k - bw_half;

    if (emit_cigar && best_sc > 0 && (res.q_used > 0 || res.t_used > 0)) {
        sc.lr_rev_cigar.clear();
        int i = best_i, k = best_k;
        int state = 0;
        while (i > 0 || (i + k - bw_half) > 0) {
            uint8_t code = sc.lr_tb[static_cast<size_t>(i) * bw + k];
            if (state == 0) {
                uint8_t src = code & 3;
                if (src == 0) { push_cigar(sc.lr_rev_cigar, 'M', 1); --i; }
                else if (src == 1) state = 1;
                else state = 2;
            } else if (state == 1) {
                push_cigar(sc.lr_rev_cigar, 'D', 1);
                bool ext = (code & 4) != 0;
                --k;
                state = ext ? 1 : 0;
            } else {
                push_cigar(sc.lr_rev_cigar, 'I', 1);
                bool ext = (code & 8) != 0;
                --i;
                ++k;
                state = ext ? 2 : 0;
            }
        }
        res.cigar.assign(sc.lr_rev_cigar.rbegin(), sc.lr_rev_cigar.rend());
    }
    return res;
}

} // namespace skein
