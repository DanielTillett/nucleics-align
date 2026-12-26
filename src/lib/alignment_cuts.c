/*
 alignment_cuts.c
 url: https://github.com/DanielTillett/nucleics-align
 Copyright (c) 2026, Daniel Tillett
 SPDX-License-Identifier: BSD-3-Clause
 license: BSD 3-Clause, see LICENSE
 date: Dec 2026
 */

// Certified interior waypoint cuts for exact global single-affine alignment.
//
// Generalizes the disjoint-K-mer directional residual potential certificate
// (Waypoint Theorem 1) to arbitrary single-affine substitution tables whose
// matching pairs form equivalence classes scoring smax > mm, with gap_open <= 0
// and gap_extend < 0:
//
//   P(pi) = smax * (|a| + |b|) - 2 * S(pi)       (doubled edit penalty >= 0)
//   Q(pi) = P(pi) - sigma * (Delta_j - Delta_i)  (tilted penalty, 0 <= sigma <= gamma)
//
// With X = 2*(smax - mm), O = -2*gap_open, gamma = smax - 2*gap_extend, any
// edit breaking d >= 1 disjoint K-mer witnesses along the shorter sequence A
// pays tilted penalty at least c * d, where
//   c = min(X, O + gamma - sigma, O + gamma + sigma,
//           (O + 2*(gamma + sigma)) / 2, K * (gamma + sigma)) > 0.
//
// Partitioning A into disjoint K-mers yields absent witnesses (0 occurrences
// in B) and a strictly monotone chain of unique anchors (1 occurrence in B,
// counting all overlapping occurrences) with mid-word vertices
// (i_z, j_z) = (a_z + K/2, b_z + K/2). For any feasible segment upper bounds
// U_z >= P*(seg_z), prefix sums Pi_z = sum_{t=1}^z U_t, cumulative witness
// credits C_0 = 0, C_z = c*(W_abs(z) + z) for 1 <= z < r, C_r = c*(W_abs(r)+r),
// and potential P_z = Pi_z - C_z - sigma*(j_z - i_z):
//   - Non-strict: min_{a<h} P_a >= max_{b>h} P_b + c guarantees an optimal
//     global alignment exists through every certified cut (i_h, j_h) without
//     an open gap straddling it.
//   - Strict:     min_{a<h} P_a >  max_{b>h} P_b + c guarantees EVERY optimal
//     global alignment visits (i_h, j_h) via the intact anchor, preserving
//     canonical DP traceback tie-breaking across independent segments.

#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <limits.h>
#include <stdatomic.h>

#include "alignment_cuts.h"
#include "alignment_alloc.h"
#include "alignment_macros.h"

bool alignment_cuts_enabled = true;
size_t alignment_cuts_min_len = 2048;

static atomic_size_t aln_stat_cuts_calls = 0;
static atomic_size_t aln_stat_cuts_hits = 0;
static atomic_size_t aln_stat_cuts_total = 0;

void alignment_cuts_counts(size_t* calls, size_t* hits, size_t* total_cuts) {
    if (calls) *calls = atomic_load_explicit(&aln_stat_cuts_calls, memory_order_relaxed);
    if (hits) *hits = atomic_load_explicit(&aln_stat_cuts_hits, memory_order_relaxed);
    if (total_cuts) *total_cuts = atomic_load_explicit(&aln_stat_cuts_total, memory_order_relaxed);
}

// Overflow-safe int64 addition/subtraction/multiplication helpers
static inline bool i64_add_ok(int64_t a, int64_t b, int64_t* out) {
    if ((b > 0 && a > INT64_MAX - b) || (b < 0 && a < INT64_MIN - b)) return false;
    *out = a + b;
    return true;
}

static inline bool i64_sub_ok(int64_t a, int64_t b, int64_t* out) {
    if ((b < 0 && a > INT64_MAX + b) || (b > 0 && a < INT64_MIN + b)) return false;
    *out = a - b;
    return true;
}

static inline bool i64_mul_ok(int64_t a, int64_t b, int64_t* out) {
    if (a == 0 || b == 0) {
        *out = 0;
        return true;
    }
    if (a == -1 && b == INT64_MIN) return false;
    if (b == -1 && a == INT64_MIN) return false;
    if (a > 0) {
        if (b > 0 && a > INT64_MAX / b) return false;
        if (b < 0 && b < INT64_MIN / a) return false;
    } else {
        if (b > 0 && a < INT64_MIN / b) return false;
        if (b < 0 && a < INT64_MAX / b) return false;
    }
    *out = a * b;
    return true;
}

// Group letters of seq_a and seq_b into compact equivalence classes 0..ncls-1
// where a letter of a and a letter of b match iff they share a class and score
// exact observed *smax_out, and every cross-class observed pair scores <= *mm_out
// < *smax_out. Computes actual observed smax (handles negative smax safely).
static bool cuts_classes(const sub_table_t* t, const char* a, size_t len_a, const char* b, size_t len_b, int cls_a[64],
                         int cls_b[64], size_t* ncls_out, size_t* b_classes_out, int* smax_out, int* mm_out) {
    const size_t n = t->n;
    if (n == 0 || n > 64) return false;
    bool in_a[64] = {false}, in_b[64] = {false};
    for (size_t i = 0; i < len_a; i++) in_a[t->code[(unsigned char)a[i]]] = true;
    for (size_t j = 0; j < len_b; j++) in_b[t->code[(unsigned char)b[j]]] = true;

    // Compute actual observed smax over all matching observed pairs
    int smax = INT_MIN, mm = INT_MIN;
    bool have_match = false;
    for (size_t x = 0; x < n; x++) {
        if (!in_a[x]) continue;
        for (size_t y = 0; y < n; y++) {
            if (!in_b[y]) continue;
            const int sc = t->scores[y * n + x];
            if (t->is_match[y * n + x]) {
                if (!have_match) {
                    smax = sc;
                    have_match = true;
                } else if (sc != smax)
                    return false; // non-uniform match score
            } else {
                if (sc > mm) mm = sc;
            }
        }
    }
    if (!have_match || mm == INT_MIN || mm >= smax) return false;

    uint64_t set[64] = {0};
    for (size_t x = 0; x < n; x++) {
        if (!in_a[x]) continue;
        for (size_t y = 0; y < n; y++) {
            if (!in_b[y]) continue;
            if (t->is_match[y * n + x]) set[x] |= (uint64_t)1 << y;
        }
    }

    for (size_t x = 0; x < n; x++) {
        cls_a[x] = -1;
        cls_b[x] = -1;
    }
    int next_id = 0;
    // Shared equivalence classes (letters of a matching a non-empty subset of b)
    for (size_t x = 0; x < n; x++) {
        if (!in_a[x] || set[x] == 0) continue;
        int id = -1;
        for (size_t x2 = 0; x2 < x; x2++) {
            if (!in_a[x2] || set[x2] == 0) continue;
            if ((set[x] & set[x2]) != 0) {
                if (set[x] != set[x2]) return false; // overlapping non-identical match sets
                id = cls_a[x2];
                break;
            }
        }
        if (id < 0) {
            id = next_id++;
            for (size_t y = 0; y < n; y++) {
                if (!((set[x] >> y) & 1)) continue;
                if (cls_b[y] >= 0 && cls_b[y] != id) return false;
                cls_b[y] = id;
            }
        }
        cls_a[x] = id;
    }
    // Distinct classes for letters of b matching nothing in a
    for (size_t y = 0; y < n; y++) {
        if (in_b[y] && cls_b[y] < 0) cls_b[y] = next_id++;
    }
    size_t b_classes = (size_t)next_id;
    // Distinct classes for letters of a matching nothing in b
    for (size_t x = 0; x < n; x++) {
        if (in_a[x] && cls_a[x] < 0) cls_a[x] = next_id++;
    }
    if (next_id <= 0) return false;
    *ncls_out = (size_t)next_id;
    *b_classes_out = b_classes >= 2 ? b_classes : 2;
    *smax_out = smax;
    *mm_out = mm;
    return true;
}

static size_t cuts_pick_k(size_t lb, size_t b_classes, int bits, size_t k_override) {
    if (k_override > 0) {
        if (k_override < 2 || k_override > 15 || k_override * (size_t)bits > 62) return 0;
        return k_override;
    }
    size_t k = 8;
    double expected = (double)lb;
    for (size_t i = 0; i < k; i++) expected /= (double)b_classes;
    while (expected > 0.05 && k < 14 && (k + 1) * (size_t)bits <= 62) {
        expected /= (double)b_classes;
        k++;
    }
    if (k * (size_t)bits > 62) {
        k = 62 / (size_t)bits;
        if (k < 2) return 0;
    }
    return k;
}

static int64_t cuts_credit(int64_t X, int64_t O, int64_t gamma, int64_t sigma, size_t K) {
    if (sigma < 0 || sigma > gamma) return 0;
    int64_t gs = gamma + sigma;
    int64_t c = X;
    int64_t ins = O + (gamma - sigma);
    int64_t del1 = O + gs;
    int64_t del2 = (O + 2 * gs) / 2;
    int64_t delk;
    if (ins < c) c = ins;
    if (del1 < c) c = del1;
    if (del2 < c) c = del2;
    if (i64_mul_ok((int64_t)K, gs, &delk) && delk < c) c = delk;
    return c;
}

// Open-addressing exact K-mer hash map for A (stores exact key+1, 0 = empty)
typedef struct {
    uint64_t key1; // key + 1 (0 = empty)
    uint32_t pos;  // 0-based position in B, or UINT32_MAX if >= 2 occurrences
} kmer_slot_t;

static inline uint64_t mix64(uint64_t x) {
    x ^= x >> 30;
    x *= 0xbf58476d1ce4e5b9ULL;
    x ^= x >> 27;
    x *= 0x94d049bb133111ebULL;
    x ^= x >> 31;
    return x;
}

static inline int sub_pair(const sub_table_t* t, bool swapped, unsigned char ca, unsigned char cb) {
    // ca is from shorter sequence sa, cb is from longer sequence sb.
    // t->scores is indexed as [orig_b_code * n + orig_a_code].
    const size_t code_sa = t->code[ca], code_sb = t->code[cb];
    return swapped ? t->scores[code_sa * t->n + code_sb] : t->scores[code_sb * t->n + code_sa];
}

// Score-only narrow banded Gotoh pilot for a segment middle (ra x rb),
// returning a valid feasible alignment score (charging full gap opens).
// Uses reusable scratch buffer (resized on demand).
typedef struct {
    int64_t* buf;
    size_t cap;
} pilot_scratch_t;

static bool pilot_banded_score(const sub_table_t* t, const scoring_t* sc, bool swapped, const char* sa, size_t ra,
                               const char* sb, size_t rb, size_t bw, pilot_scratch_t* scr, int64_t* score_out) {
    const int64_t NEG = INT64_MIN / 4;
    const int64_t g = sc->gap_open, h = sc->gap_extend;
    const size_t row_len = rb + 1;
    if (row_len > SIZE_MAX / 4) return false;
    if (4 * row_len > scr->cap) {
        size_t ncap = MAX2(4 * row_len, scr->cap * 2);
        int64_t* nb = aln_realloc(scr->buf, ncap * sizeof(int64_t));
        if (nb == NULL) return false;
        scr->buf = nb;
        scr->cap = ncap;
    }
    int64_t* pH = scr->buf;
    int64_t* pD = pH + row_len;
    int64_t* cH = pD + row_len;
    int64_t* cD = cH + row_len;

    // Band diagonals d = j - i around [min(0, D) - bw .. max(0, D) + bw]
    // where D = rb - ra, or proportional center j_mid = i * rb / ra +/- bw
    // Using proportional center + bw ensures the band always spans (0,0)->(ra,rb)
    // even when ra != rb, with half-width bw >= 1.
    size_t prev_lo = 0, prev_hi = MIN2(rb, bw);
    pH[0] = 0;
    pD[0] = NEG;
    for (size_t j = 1; j <= prev_hi; j++) {
        pH[j] = g + (int64_t)j * h;
        pD[j] = NEG;
    }

    for (size_t i = 1; i <= ra; i++) {
        const size_t center = (size_t)(((uint64_t)i * (uint64_t)rb) / (uint64_t)ra);
        const size_t lo = center > bw ? center - bw : 0;
        const size_t hi = center + bw < rb ? center + bw : rb;
        // Mark columns in [prev_hi+1 .. hi] as NEG in previous row
        for (size_t j = prev_hi + 1; j <= hi; j++) {
            pH[j] = NEG;
            pD[j] = NEG;
        }
        int64_t e_val = NEG;
        if (lo == 0) {
            cH[0] = g + (int64_t)i * h;
            cD[0] = cH[0];
            e_val = NEG;
        }
        const size_t j0 = lo == 0 ? 1 : lo;
        const unsigned char ca = (unsigned char)sa[i - 1];
        for (size_t j = j0; j <= hi; j++) {
            // Deletion (vertical, from i-1, j)
            int64_t upH = (j >= prev_lo && j <= prev_hi) ? pH[j] : NEG;
            int64_t upD = (j >= prev_lo && j <= prev_hi) ? pD[j] : NEG;
            int64_t d_val = MAX2(upD + h, upH + g + h);
            // Insertion (horizontal, from i, j-1)
            int64_t leftH = (j > lo) ? cH[j - 1] : NEG;
            e_val = (j > lo) ? MAX2(e_val + h, leftH + g + h) : NEG;
            // Match/mismatch (diagonal, from i-1, j-1)
            int64_t diagH = (j - 1 >= prev_lo && j - 1 <= prev_hi) ? pH[j - 1] : NEG;
            int64_t m_val = diagH > NEG / 2 ? diagH + sub_pair(t, swapped, ca, (unsigned char)sb[j - 1]) : NEG;
            int64_t best = MAX3(m_val, d_val, e_val);
            cH[j] = best;
            cD[j] = d_val;
        }
        int64_t* tmp = pH;
        pH = cH;
        cH = tmp;
        tmp = pD;
        pD = cD;
        cD = tmp;
        prev_lo = lo;
        prev_hi = hi;
    }
    if (rb < prev_lo || rb > prev_hi || pH[rb] <= NEG / 2) return false;
    *score_out = pH[rb];
    return true;
}

// Compute a valid feasible doubled-penalty upper bound U >= P*(sa[0..da), sb[0..db))
static bool segment_upper_bound(const sub_table_t* t, const scoring_t* sc, bool swapped, int64_t smax, int64_t X,
                                const char* sa, size_t da, const char* sb, size_t db, pilot_scratch_t* scr,
                                int64_t* u_out, bool* exact_match_out) {
    const size_t min_d = MIN2(da, db);
    // Strip exact smax-matching prefix (LCP) and suffix (LCS)
    size_t lcp = 0;
    while (lcp < min_d && sub_pair(t, swapped, (unsigned char)sa[lcp], (unsigned char)sb[lcp]) == smax) lcp++;
    size_t lcs = 0;
    while (lcp + lcs < min_d &&
           sub_pair(t, swapped, (unsigned char)sa[da - 1 - lcs], (unsigned char)sb[db - 1 - lcs]) == smax)
        lcs++;

    const size_t ra = da - lcp - lcs;
    const size_t rb = db - lcp - lcs;
    if (ra == 0 && rb == 0) {
        *u_out = 0;
        *exact_match_out = true;
        return true;
    }
    *exact_match_out = false;

    const char *ma = sa + lcp, *mb = sb + lcp;
    const size_t mr = MIN2(ra, rb);
    const size_t gap = ra > rb ? ra - rb : rb - ra;
    const int64_t gap_sc = gap > 0 ? (int64_t)sc->gap_open + (int64_t)gap * (int64_t)sc->gap_extend : 0;

    // Tier 1: best of [diagonal prefix + trailing gap] vs [leading gap + diagonal suffix]
    int64_t s1 = gap_sc, s2 = gap_sc;
    for (size_t i = 0; i < mr; i++) s1 += sub_pair(t, swapped, (unsigned char)ma[i], (unsigned char)mb[i]);
    if (gap > 0 && mr > 0) {
        const size_t oa = ra > rb ? gap : 0;
        const size_t ob = rb > ra ? gap : 0;
        for (size_t i = 0; i < mr; i++)
            s2 += sub_pair(t, swapped, (unsigned char)ma[oa + i], (unsigned char)mb[ob + i]);
    } else {
        s2 = s1;
    }
    int64_t best_mid = MAX2(s1, s2);

    // Convert middle score to doubled penalty: smax*(ra+rb) - 2*best_mid
    int64_t sum_len, base_term, dbl_sc, pen;
    if (!i64_add_ok((int64_t)ra, (int64_t)rb, &sum_len) || !i64_mul_ok(smax, sum_len, &base_term) ||
        !i64_mul_ok(2, best_mid, &dbl_sc) || !i64_sub_ok(base_term, dbl_sc, &pen))
        return false;

    // Tier 2: narrow banded Gotoh pilot when middle has multiple edits and is moderate size
    if (pen > X && ra > 0 && rb > 0 && ra + rb <= 4096) {
        const size_t bw = MIN2((size_t)24, MAX2((size_t)8, (ra + rb) / 24));
        int64_t band_sc;
        if (pilot_banded_score(t, sc, swapped, ma, ra, mb, rb, bw, scr, &band_sc) && band_sc > best_mid) {
            int64_t dbl_b, pen_b;
            if (i64_mul_ok(2, band_sc, &dbl_b) && i64_sub_ok(base_term, dbl_b, &pen_b) && pen_b < pen) pen = pen_b;
        }
    }
    if (pen < 0) return false; // impossible under valid smax >= all pair scores
    *u_out = pen;
    return true;
}

typedef struct {
    uint32_t a_pos;
    uint32_t b_pos;
    uint32_t abs_before;
} cand_t;

// Internally A is the shorter input. The class maps follow that ordering.
typedef struct {
    const sub_table_t* table;
    const char *sa, *sb;
    size_t la, lb, K;
    const int *cls_sa, *cls_sb;
    int bits;
} cuts_pair_t;

typedef struct {
    size_t r; // segment count, including the final segment to the endpoint
    size_t *ia, *ib;
    uint32_t* wabs;
    int64_t *Pi, *P, *pref_min;
    size_t* cert_idx;
    bool* seg_exact;
} cuts_chain_t;

static void cuts_chain_free(cuts_chain_t* chain) {
    free(chain->ia);
    free(chain->ib);
    free(chain->wabs);
    free(chain->Pi);
    free(chain->P);
    free(chain->pref_min);
    free(chain->cert_idx);
    free(chain->seg_exact);
}

static const uint32_t POS_NONE = UINT32_MAX - 1;
static const uint32_t POS_MULTI = UINT32_MAX;

static void cuts_index_blocks(const cuts_pair_t* pair, kmer_slot_t* htab, size_t hmask, uint64_t* bfilt,
                              uint32_t* blk_slot) {
    const size_t K = pair->K, nblocks = pair->la / K;
    const int bits = pair->bits;
    const char* sa = pair->sa;
    const int* cls_sa = pair->cls_sa;
    const sub_table_t* table = pair->table;
    for (size_t blk = 0; blk < nblocks; blk++) {
        const size_t s = blk * K;
        uint64_t akey = 0;
        for (size_t t = 0; t < K; t++) akey = (akey << bits) | (uint64_t)cls_sa[table->code[(unsigned char)sa[s + t]]];
        const uint64_t key1 = akey + 1;
        const uint64_t h = mix64(akey);
        size_t idx = (size_t)h & hmask;
        bfilt[idx >> 6] |= (uint64_t)1 << (idx & 63);
        for (;;) {
            if (htab[idx].key1 == 0) {
                htab[idx].key1 = key1;
                htab[idx].pos = POS_NONE;
                break;
            }
            if (htab[idx].key1 == key1) break;
            idx = (idx + 1) & hmask;
        }
        blk_slot[blk] = (uint32_t)idx;
    }
}

static void cuts_match_blocks(const cuts_pair_t* pair, kmer_slot_t* htab, size_t hmask, const uint64_t* bfilt) {
    const size_t K = pair->K, lb = pair->lb;
    const int bits = pair->bits;
    const char* sb = pair->sb;
    const int* cls_sb = pair->cls_sb;
    const sub_table_t* table = pair->table;
    const uint64_t kmask = (((uint64_t)1 << ((size_t)bits * K - 1)) << 1) - 1;
    // Stream all overlapping K-mers of B once to record exact occurrences (0, 1, >1)
    uint64_t key = 0;
    for (size_t j = 0; j < lb; j++) {
        key = ((key << bits) | (uint64_t)cls_sb[table->code[(unsigned char)sb[j]]]) & kmask;
        if (j + 1 < K) continue;
        const uint64_t h = mix64(key);
        size_t idx = (size_t)h & hmask;
        if (!((bfilt[idx >> 6] >> (idx & 63)) & 1)) continue;
        const uint64_t key1 = key + 1;
        for (;;) {
            if (htab[idx].key1 == 0) break;
            if (htab[idx].key1 == key1) {
                if (htab[idx].pos == POS_NONE)
                    htab[idx].pos = (uint32_t)(j + 1 - K);
                else
                    htab[idx].pos = POS_MULTI;
                break;
            }
            idx = (idx + 1) & hmask;
        }
    }
}

static size_t cuts_candidates(const cuts_pair_t* pair, cand_t** result, uint32_t* absent) {
    const size_t la = pair->la, K = pair->K;
    // Build compact inverted hash table over A's disjoint K-mers (|A|/K entries,
    // 10-14x smaller than indexing B) plus a 1-bit-per-bucket prefilter so
    // streaming B rejects non-matching K-mers in L1/L2 cache.
    const size_t nblocks = la / K;
    size_t hcap = 64;
    while (hcap < nblocks * 2 && hcap < ((size_t)1 << 30)) hcap <<= 1;
    if (hcap < nblocks + 1) return 0;
    kmer_slot_t* htab = aln_calloc(hcap, sizeof(kmer_slot_t));
    uint64_t* bfilt = aln_calloc((hcap + 63) / 64, sizeof(uint64_t));
    uint32_t* blk_slot = aln_malloc(MAX2(nblocks, (size_t)1) * sizeof(uint32_t));
    if (htab == NULL || bfilt == NULL || blk_slot == NULL) {
        free(htab);
        free(bfilt);
        free(blk_slot);
        return 0;
    }
    const size_t hmask = hcap - 1;

    cuts_index_blocks(pair, htab, hmask, bfilt, blk_slot);
    cuts_match_blocks(pair, htab, hmask, bfilt);
    free(bfilt);

    cand_t* cands = aln_malloc(MAX2(nblocks, (size_t)1) * sizeof(cand_t));
    if (cands == NULL) {
        free(htab);
        free(blk_slot);
        return 0;
    }

    size_t ncands = 0;
    uint32_t abs_count = 0;
    for (size_t blk = 0; blk < nblocks; blk++) {
        const uint32_t bpos = htab[blk_slot[blk]].pos;
        if (bpos == POS_NONE) {
            abs_count++;
        } else if (bpos != POS_MULTI) {
            cands[ncands].a_pos = (uint32_t)(blk * K);
            cands[ncands].b_pos = bpos;
            cands[ncands].abs_before = abs_count;
            ncands++;
        }
    }
    free(htab);
    free(blk_slot);

    if (ncands == 0) {
        free(cands);
        return 0;
    }

    *result = cands;
    *absent = abs_count;
    return ncands;
}

static bool cuts_select_chain(const cuts_pair_t* pair, const cand_t* cands, size_t ncands, uint32_t abs_count,
                              cuts_chain_t* chain) {
    // Longest strictly increasing subsequence (LIS) on b_pos in O(ncands log ncands)
    size_t* tail_idx = aln_malloc(ncands * sizeof(size_t));
    size_t* prev_idx = aln_malloc(ncands * sizeof(size_t));
    if (tail_idx == NULL || prev_idx == NULL) {
        free(tail_idx);
        free(prev_idx);
        return false;
    }
    size_t lis_len = 0;
    for (size_t i = 0; i < ncands; i++) {
        const uint32_t bp = cands[i].b_pos;
        size_t lo = 0, hi = lis_len;
        while (lo < hi) {
            const size_t mid = lo + (hi - lo) / 2;
            if (cands[tail_idx[mid]].b_pos < bp)
                lo = mid + 1;
            else
                hi = mid;
        }
        prev_idx[i] = lo > 0 ? tail_idx[lo - 1] : SIZE_MAX;
        tail_idx[lo] = i;
        if (lo == lis_len) lis_len++;
    }

    const size_t r = lis_len + 1;
    chain->r = r;
    chain->ia = aln_malloc((r + 1) * sizeof(size_t));
    chain->ib = aln_malloc((r + 1) * sizeof(size_t));
    chain->wabs = aln_malloc((r + 1) * sizeof(uint32_t));
    chain->Pi = aln_malloc((r + 1) * sizeof(int64_t));
    chain->P = aln_malloc((r + 1) * sizeof(int64_t));
    chain->pref_min = aln_malloc((r + 1) * sizeof(int64_t));
    chain->cert_idx = aln_malloc((r + 1) * sizeof(size_t));
    chain->seg_exact = aln_malloc((r + 1) * sizeof(bool));

    if (!chain->ia || !chain->ib || !chain->wabs || !chain->Pi || !chain->P || !chain->pref_min || !chain->cert_idx ||
        !chain->seg_exact) {
        free(tail_idx);
        free(prev_idx);
        return false;
    }
    size_t *ia = chain->ia, *ib = chain->ib;
    uint32_t* wabs = chain->wabs;
    ia[0] = 0;
    ib[0] = 0;
    wabs[0] = 0;
    ia[r] = pair->la;
    ib[r] = pair->lb;
    wabs[r] = abs_count;
    const size_t half_k = pair->K / 2;
    for (size_t pos = lis_len, cur = tail_idx[lis_len - 1]; pos > 0; pos--) {
        ia[pos] = (size_t)cands[cur].a_pos + half_k;
        ib[pos] = (size_t)cands[cur].b_pos + half_k;
        wabs[pos] = cands[cur].abs_before;
        cur = prev_idx[cur];
    }
    free(tail_idx);
    free(prev_idx);
    return true;
}

static bool cuts_segment_bounds(const cuts_pair_t* pair, const scoring_t* scoring, bool swapped, int64_t smax,
                                int64_t X, cuts_chain_t* chain) {
    const size_t *ia = chain->ia, *ib = chain->ib;
    int64_t* Pi = chain->Pi;
    bool* seg_exact = chain->seg_exact;
    // Compute feasible segment upper bounds U_z and prefix sums Pi_z
    pilot_scratch_t scr = {NULL, 0};
    Pi[0] = 0;
    seg_exact[0] = false;
    bool u_ok = true;
    for (size_t z = 1; z <= chain->r; z++) {
        int64_t u = 0;
        if (!segment_upper_bound(pair->table, scoring, swapped, smax, X, pair->sa + ia[z - 1], ia[z] - ia[z - 1],
                                 pair->sb + ib[z - 1], ib[z] - ib[z - 1], &scr, &u, &seg_exact[z]) ||
            !i64_add_ok(Pi[z - 1], u, &Pi[z])) {
            u_ok = false;
            break;
        }
    }
    free(scr.buf);

    return u_ok;
}

// Evaluate certification for one slope. Write certified indices in ascending order.
static size_t certify_with_slope(cuts_chain_t* chain, int64_t sigma, int64_t c, bool strict) {
    const size_t r = chain->r;
    const size_t *ia = chain->ia, *ib = chain->ib;
    const uint32_t* wabs = chain->wabs;
    const int64_t* Pi = chain->Pi;
    int64_t *P = chain->P, *pref_min = chain->pref_min;
    size_t* cert_idx = chain->cert_idx;
    if (c <= 0) return 0;
    for (size_t z = 0; z <= r; z++) {
        int64_t witnesses = (int64_t)wabs[z] + (int64_t)z; // C_0=0, C_z=c*(W_abs(z)+z), C_r=c*(W_abs(r)+r)
        int64_t C_z, diff_ji, tilt, t1, pz;
        if (!i64_mul_ok(c, witnesses, &C_z)) return 0;
        if (!i64_sub_ok((int64_t)ib[z], (int64_t)ia[z], &diff_ji)) return 0;
        if (!i64_mul_ok(sigma, diff_ji, &tilt)) return 0;
        if (!i64_sub_ok(Pi[z], C_z, &t1)) return 0;
        if (!i64_sub_ok(t1, tilt, &pz)) return 0;
        P[z] = pz;
    }

    pref_min[0] = P[0];
    for (size_t z = 1; z < r; z++) pref_min[z] = MIN2(pref_min[z - 1], P[z]);

    size_t ncert = 0;
    int64_t suff_max = P[r];
    for (size_t h = r - 1; h >= 1; h--) {
        int64_t rhs;
        if (!i64_add_ok(suff_max, c, &rhs)) return 0;
        const bool ok = strict ? (pref_min[h - 1] > rhs) : (pref_min[h - 1] >= rhs);
        if (ok) cert_idx[ncert++] = h;
        suff_max = MAX2(suff_max, P[h]);
    }
    // Reverse cert_idx into ascending order
    for (size_t i = 0; i < ncert / 2; i++) {
        size_t tmp = cert_idx[i];
        cert_idx[i] = cert_idx[ncert - 1 - i];
        cert_idx[ncert - 1 - i] = tmp;
    }
    return ncert;
}

static size_t cuts_certify(cuts_chain_t* chain, int64_t gamma, int64_t c_dir, int64_t c_sym, bool strict) {
    // Try the higher credit first, preferring the directional slope on ties.
    const bool directional = c_dir >= c_sym;
    const size_t n = certify_with_slope(chain, directional ? gamma : 0, directional ? c_dir : c_sym, strict);
    if (n > 0) return n;
    return certify_with_slope(chain, directional ? 0 : gamma, directional ? c_sym : c_dir, strict);
}

static aln_cut_t cuts_point(const cuts_chain_t* chain, size_t z, bool swapped) {
    return swapped ? (aln_cut_t){chain->ib[z], chain->ia[z]} : (aln_cut_t){chain->ia[z], chain->ib[z]};
}

// Drop a cut only when the spans on both sides match exactly. If the
// prefix counts cannot be allocated, retain every certified cut.
static bool cuts_emit(const cuts_chain_t* chain, size_t ncert, bool swapped, aln_cut_t** cuts_out, size_t* ncuts_out) {
    if (ncert == 0) return false;
    aln_cut_t* out = aln_malloc((ncert + 2) * sizeof(*out));
    if (out == NULL) return false;
    size_t* non_exact = aln_malloc((chain->r + 1) * sizeof(*non_exact));
    if (non_exact != NULL) {
        non_exact[0] = 0;
        for (size_t z = 1; z <= chain->r; z++) non_exact[z] = non_exact[z - 1] + (chain->seg_exact[z] ? 0 : 1);
    }
    size_t m = 0, prev = 0;
    out[m++] = cuts_point(chain, 0, swapped);
    for (size_t i = 0; i < ncert; i++) {
        const size_t h = chain->cert_idx[i];
        const size_t next = i + 1 < ncert ? chain->cert_idx[i + 1] : chain->r;
        // The prefix count is monotone, so equal endpoints imply both spans are exact.
        if (non_exact && non_exact[prev] == non_exact[next]) continue;
        out[m++] = cuts_point(chain, h, swapped);
        prev = h;
    }
    free(non_exact);
    // Retain one interior cut for the callers' linear-time exact-match path.
    if (m == 1) out[m++] = cuts_point(chain, chain->cert_idx[0], swapped);
    out[m++] = cuts_point(chain, chain->r, swapped);
    *cuts_out = out;
    *ncuts_out = m;
    atomic_fetch_add_explicit(&aln_stat_cuts_hits, 1, memory_order_relaxed);
    atomic_fetch_add_explicit(&aln_stat_cuts_total, m - 2, memory_order_relaxed);
    return true;
}

bool alignment_find_cuts(const sub_table_t* table, const scoring_t* scoring, const char* a, size_t len_a, const char* b,
                         size_t len_b, bool strict, size_t k_override, aln_cut_t** cuts_out, size_t* ncuts_out) {
    *cuts_out = NULL;
    *ncuts_out = 0;
    if (table == NULL || scoring == NULL) return false;
    const size_t min_len = k_override > 0 ? k_override : alignment_cuts_min_len;
    if (len_a < min_len || len_b < min_len) return false;
    if (len_a >= (size_t)UINT32_MAX || len_b >= (size_t)UINT32_MAX) return false;
    if (scoring->no_start_gap_penalty || scoring->no_end_gap_penalty || scoring->no_gaps_in_a ||
        scoring->no_gaps_in_b || scoring->no_gaps_in_longest || scoring->no_mismatches)
        return false;
    if (scoring->gap_open > 0 || scoring->gap_extend >= 0) return false;

    int cls_orig_a[64], cls_orig_b[64];
    size_t ncls = 0, b_classes = 2;
    int smax_i = 0, mm_i = 0;
    if (!cuts_classes(table, a, len_a, b, len_b, cls_orig_a, cls_orig_b, &ncls, &b_classes, &smax_i, &mm_i))
        return false;

    const int64_t smax = smax_i, mm = mm_i;
    int64_t X, O, gamma, diff_sm;
    if (!i64_sub_ok(smax, mm, &diff_sm) || !i64_mul_ok(2, diff_sm, &X) || X <= 0) return false;
    if (!i64_mul_ok(-2, (int64_t)scoring->gap_open, &O) || O < 0) return false;
    int64_t two_e;
    if (!i64_mul_ok(2, (int64_t)scoring->gap_extend, &two_e) || !i64_sub_ok(smax, two_e, &gamma) || gamma <= 0)
        return false;

    int bits = 1;
    while (((size_t)1 << bits) < ncls) bits++;

    // Put disjoint K-mers on the shorter sequence (sa, la <= lb)
    const bool swapped = (len_a > len_b);
    const char* sa = swapped ? b : a;
    const char* sb = swapped ? a : b;
    const size_t la = swapped ? len_b : len_a;
    const size_t lb = swapped ? len_a : len_b;
    const int* cls_sa = swapped ? cls_orig_b : cls_orig_a;
    const int* cls_sb = swapped ? cls_orig_a : cls_orig_b;

    const size_t K = cuts_pick_k(lb, b_classes, bits, k_override);
    if (K < 2 || la < K || lb < K) return false;

    const int64_t c_dir = cuts_credit(X, O, gamma, gamma, K);
    const int64_t c_sym = cuts_credit(X, O, gamma, 0, K);
    if (c_dir <= 0 && c_sym <= 0) return false;

    atomic_fetch_add_explicit(&aln_stat_cuts_calls, 1, memory_order_relaxed);

    const cuts_pair_t pair = {.table = table,
                              .sa = sa,
                              .sb = sb,
                              .la = la,
                              .lb = lb,
                              .K = K,
                              .cls_sa = cls_sa,
                              .cls_sb = cls_sb,
                              .bits = bits};
    cand_t* cands = NULL;
    uint32_t absent = 0;
    const size_t ncands = cuts_candidates(&pair, &cands, &absent);
    if (ncands == 0) return false;
    cuts_chain_t chain = {0};
    bool ok = cuts_select_chain(&pair, cands, ncands, absent, &chain);
    free(cands);
    if (ok) ok = cuts_segment_bounds(&pair, scoring, swapped, smax, X, &chain);
    if (ok) {
        const size_t ncert = cuts_certify(&chain, gamma, c_dir, c_sym, strict);
        ok = cuts_emit(&chain, ncert, swapped, cuts_out, ncuts_out);
    }
    cuts_chain_free(&chain);
    return ok;
}
