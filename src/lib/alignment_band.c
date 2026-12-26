/*
 alignment_band.c
 Adaptive strip-pruned banded Needleman-Wunsch fill and trace strip caching.
 Copyright (c) 2026, Daniel Tillett
 SPDX-License-Identifier: BSD-3-Clause
 url: https://github.com/DanielTillett/nucleics-align
 license: BSD 3-Clause, see LICENSE
 */

#define _DEFAULT_SOURCE

#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <assert.h>
#include <limits.h>
#include <stdatomic.h>
#include <unistd.h>

#include "alignment_fill_internal.h"
#include "alignment_seeds.h"
#include "alignment_corridor.h"
#include "alignment_macros.h"
#include "alignment_alloc.h"
#include "alignment_testing.h"

// A path through diagonal d has at least I = |d| + |n-m-d| gap characters
// and at most (m+n-I)/2 aligned pairs, each scoring at most smax; opening
// gaps only lowers the score (gap_open <= 0)
size_t alignment_band_width(score_t smax, score_t gap_extend, size_t m, size_t n, score_t lower) {
    const double s = smax, h = gap_extend;
    const double gaps = m > n ? (double)(m - n) : (double)(n - m);
    const double step = 2 * (s - 2 * h); // each diagonal further out
    const double room = s * ((double)m + (double)n - gaps) + 2 * h * gaps - 2.0 * lower;
    if (step <= 0) return SIZE_MAX;
    if (room < 0) return 0;
    return room / step >= 1e15 ? SIZE_MAX : (size_t)(room / step);
}

#ifdef ALN_STRIPED
// Rows of a band's strip starting at row y0, and the columns c0+1 .. c1 its
// rows reach on diagonals x - y from dlo to dhi
static void alignment_strip(size_t y0, size_t strip, size_t len_i, size_t len_j, ptrdiff_t dlo, ptrdiff_t dhi,
                            size_t* y1, size_t* c0, size_t* c1) {
    *y1 = MIN2(len_j, y0 + strip - 1);
    ptrdiff_t lo = (ptrdiff_t)y0 + dlo, hi = (ptrdiff_t)*y1 + dhi;
    *c0 = lo <= 1 ? 0 : (size_t)lo - 1;
    *c1 = hi >= (ptrdiff_t)len_i ? len_i : (size_t)hi;
}

// A guess at the best global alignment score, meant to be no lower than it,
// for deciding whether a band is worth trying (the alignment never depends
// on it): words of a few letters of a are looked for near where they would
// lie in b, and the share found (each found with chance about p^K, for a
// share p of letters that match) gives p; the rest count as mismatches,
// with no gaps but one for the difference in length. Returns false for
// short sequences, where a first, narrow band costs little
static bool alignment_score_guess(const sub_table_t* t, const scoring_t* scoring, const char* a, size_t len_a,
                                  const char* b, size_t len_b, double* guess) {
    enum { K = 12, SAMPLES = 128, WINDOW = 256 };
    if (len_a < 64 * K || len_b < 64 * K) return false;
    size_t s, i, j, k, found = 0;
    // Letters match as the scoring says (so soft-masked lower case against
    // upper case counts under case-insensitive scoring), through the table
    const unsigned char* code = t->code;
    const bool* is_match = t->is_match;
    const size_t n = t->n;
    for (s = 0; s < SAMPLES; s++) {
        i = (len_a - K) * s / (SAMPLES - 1);
        const size_t at = (size_t)((double)i * (double)(len_b - K) / (double)(len_a - K));
        const size_t lo = at > WINDOW ? at - WINDOW : 0;
        const size_t hi = MIN2(len_b - K, at + WINDOW);
        for (j = lo; j <= hi; j++) {
            for (k = 0; k < K; k++)
                if (!is_match[code[(unsigned char)b[j + k]] * n + code[(unsigned char)a[i + k]]]) break;
            if (k == K) {
                found++;
                break;
            }
        }
    }
    // p^K is the share found, taken high so the guess stays high (a band
    // wrongly skipped costs more than one wrongly tried: 50 kb at 3%, 0.16
    // -> 0.19 s): two of the largest standard errors 128 samples can have
    // (0.5 / sqrt(128) = 0.044), and one sample more
    const double f = MIN2(1.0, (double)found / (double)SAMPLES + 0.1);
    double plo = 0, phi = 1, p, pk;
    for (s = 0; s < 40; s++) {
        p = (plo + phi) / 2;
        for (pk = 1, i = 0; i < K; i++) pk *= p;
        if (pk < f)
            plo = p;
        else
            phi = p;
    }
    p = (plo + phi) / 2;
    // Mean scores of matching and of mismatching pairs
    double match = 0, mismatch = 0;
    size_t nmatch = 0, nmismatch = 0;
    for (i = 0; i < t->n * t->n; i++) {
        if (t->is_match[i]) {
            match += t->scores[i];
            nmatch++;
        } else {
            mismatch += t->scores[i];
            nmismatch++;
        }
    }
    if (nmatch == 0) return false;
    match /= (double)nmatch;
    mismatch = nmismatch ? mismatch / (double)nmismatch : match;
    const size_t L = MIN2(len_a, len_b);
    const size_t D = len_a > len_b ? len_a - len_b : len_b - len_a;
    *guess = (double)L * (p * match + (1 - p) * mismatch) +
             (D ? (double)scoring->gap_open + (double)D * scoring->gap_extend : 0);
    return true;
}

// A band kept in strips (see alignment_band_keep_max_cells): what filling a
// strip again needs. Strip s holds rows 1 + s*strip .. and columns c0[s] ..
// c1 (the band's, see alignment_fill_banded()); its top row (row y0-1),
// columns c0[s] .. c1, is kept at rows + off[s], 3 x (c1 - c0[s] + 1) as
// MATCH, GAP_A, GAP_B
typedef struct {
    size_t strip, nstrips; // strip: the most rows in one
    size_t* y0s;           // strip s holds rows y0s[s] .. y0s[s+1] - 1
    size_t* c0;
    score_t min;
    size_t* off;
    score_t* rows;
    score_t* col0;                                // column 0, 3 x score_height, for strips that reach it
    score_t* top;                                 // 3 x score_width: a strip's top row by column
    score_t* lcol;                                // 3 x (strip + 1): its left column
    size_t loaded, loaded_y, loaded_c0, loaded_x; // the strip in trace, to row, columns
    sub_table_t table;                            // the pair's scores, built on the first reload
    bool has_table;
} trace_strips_t;

void trace_strips_free(void* ts_ptr) {
    trace_strips_t* ts = ts_ptr;
    if (ts == NULL) return;
    free(ts->off);
    free(ts->y0s);
    free(ts->c0);
    free(ts->rows);
    free(ts->col0);
    free(ts->top);
    free(ts->lcol);
    if (ts->has_table) sub_table_free(&ts->table);
    free(ts);
}

static inline uint8_t band_trace_code(score_t cur, score_t fa, score_t fb, score_t fm) {
    if (fa == cur) return GAP_A;
    if (fb == cur) return GAP_B;
    if (fm == cur) return MATCH;
    return ALN_TRACE_NONE;
}

// Fill one banded strip (x = c0+1 .. c0+width, y = y0 .. y1) using 8/16-bit
// difference-encoded lanes on the peeled interior (c0+2 .. c0+width,
// y0+1 .. y1) whenever the peeled top/left edges satisfy the exact overflow
// invariants; otherwise fall back to the 32-bit absolute striped kernel.
static bool band_fill_strip(aligner_t* aligner, const sub_table_t* table, score_t min, size_t c0, size_t width,
                            size_t y0, size_t y1, score_t* const r0[3], score_t* const lc[3], size_t ly0,
                            bool need_trace, score_t* const lastrow[3], int diff_bits, score_t dfloor,
                            score_t dceiling) {
    const scoring_t* scoring = aligner->scoring;
    const size_t height = y1 - y0 + 1;
    if (diff_bits != 0 && aligner->opts.diff && width >= 2 && height >= 2) {
        score_t* prow_buf = aln_malloc(3 * (width + 1) * sizeof(score_t));
        score_t* pcol_buf = aln_malloc(3 * height * sizeof(score_t));
        if (prow_buf != NULL && pcol_buf != NULL) {
            score_t* prow[3] = {prow_buf, prow_buf + (width + 1), prow_buf + 2 * (width + 1)};
            score_t* pcol[3] = {pcol_buf, pcol_buf + height, pcol_buf + 2 * height};
            const score_t open = scoring->gap_open + scoring->gap_extend;
            const score_t ext = scoring->gap_extend;
            const size_t tn = table->n;
            const int* sub_row = table->scores + table->code[(unsigned char)aligner->seq_b[y0 - 1]] * tn;
            // Peel row y0
            prow[MATCH][0] = lc[MATCH][y0 - ly0];
            prow[GAP_A][0] = lc[GAP_A][y0 - ly0];
            prow[GAP_B][0] = lc[GAP_B][y0 - ly0];
            score_t dM = lc[MATCH][y0 - 1 - ly0];
            score_t dA = lc[GAP_A][y0 - 1 - ly0];
            score_t dB = lc[GAP_B][y0 - 1 - ly0];
            score_t eM = prow[MATCH][0], eA = prow[GAP_A][0], eB = prow[GAP_B][0];
            for (size_t i = 1; i <= width; i++) {
                const size_t x = c0 + i;
                const int sub = sub_row[table->code[(unsigned char)aligner->seq_a[x - 1]]];
                const score_t uM = r0[MATCH][x], uA = r0[GAP_A][x], uB = r0[GAP_B][x];
                const score_t cM = MAX2(MAX3(dM, dA, dB) + sub, min);
                const score_t cA = MAX2(MAX2(MAX2(uM, uB) + open, uA + ext), min);
                const score_t cB = MAX2(MAX2(MAX2(eM, eA) + open, eB + ext), min);
                prow[MATCH][i] = cM;
                prow[GAP_A][i] = cA;
                prow[GAP_B][i] = cB;
                dM = uM;
                dA = uA;
                dB = uB;
                eM = cM;
                eA = cA;
                eB = cB;
            }
            // Peel column c0 + 1
            pcol[MATCH][0] = prow[MATCH][1];
            pcol[GAP_A][0] = prow[GAP_A][1];
            pcol[GAP_B][0] = prow[GAP_B][1];
            const size_t code_a0 = table->code[(unsigned char)aligner->seq_a[c0]];
            for (size_t y = y0 + 1; y <= y1; y++) {
                const int sub = table->scores[table->code[(unsigned char)aligner->seq_b[y - 1]] * tn + code_a0];
                const size_t r = y - y0;
                const score_t ldM = lc[MATCH][y - 1 - ly0];
                const score_t ldA = lc[GAP_A][y - 1 - ly0];
                const score_t ldB = lc[GAP_B][y - 1 - ly0];
                const score_t leM = lc[MATCH][y - ly0];
                const score_t leA = lc[GAP_A][y - ly0];
                const score_t leB = lc[GAP_B][y - ly0];
                const score_t uM = pcol[MATCH][r - 1];
                const score_t uA = pcol[GAP_A][r - 1];
                const score_t uB = pcol[GAP_B][r - 1];
                pcol[MATCH][r] = MAX2(MAX3(ldM, ldA, ldB) + sub, min);
                pcol[GAP_A][r] = MAX2(MAX2(MAX2(uM, uB) + open, uA + ext), min);
                pcol[GAP_B][r] = MAX2(MAX2(MAX2(leM, leA) + open, leB + ext), min);
            }
            // Validate boundary invariants for overflow-free difference encoding
            const long long P = -((long long)scoring->gap_open + scoring->gap_extend);
            const long long S = table->smax, T = -(long long)table->smin;
            const long long step_hi = S + P;
            bool valid = true;
            long long min_H = LLONG_MAX;
            long long prev_H = MAX3(prow[MATCH][1], prow[GAP_A][1], prow[GAP_B][1]);
            if (prev_H <= (long long)min) valid = false;
            min_H = MIN2(min_H, prev_H);
            for (size_t i = 2; valid && i <= width; i++) {
                const long long H = MAX3(prow[MATCH][i], prow[GAP_A][i], prow[GAP_B][i]);
                const long long diff = H - prev_H;
                if (H <= (long long)min || diff < -P || diff > step_hi) valid = false;
                min_H = MIN2(min_H, H);
                prev_H = H;
            }
            prev_H = MAX3(pcol[MATCH][0], pcol[GAP_A][0], pcol[GAP_B][0]);
            for (size_t r = 1; valid && r < height; r++) {
                const long long H = MAX3(pcol[MATCH][r], pcol[GAP_A][r], pcol[GAP_B][r]);
                const long long diff = H - prev_H;
                if (H <= (long long)min || diff < -P || diff > step_hi) valid = false;
                min_H = MIN2(min_H, H);
                prev_H = H;
            }
            const long long worst_step = MAX2(T, P);
            if (valid && min_H - (long long)(width + height) * worst_step <= (long long)min) valid = false;

            if (valid) {
                if (need_trace) {
                    // Write peeled row y0 traceback bytes
                    dM = lc[MATCH][y0 - 1 - ly0];
                    dA = lc[GAP_A][y0 - 1 - ly0];
                    dB = lc[GAP_B][y0 - 1 - ly0];
                    eM = prow[MATCH][0];
                    eA = prow[GAP_A][0];
                    eB = prow[GAP_B][0];
                    uint8_t* trow0 = aligner->trace + (size_t)(aligner->trace_rows[y0] + (ptrdiff_t)(c0 + 1));
                    for (size_t i = 1; i <= width; i++) {
                        const size_t x = c0 + i;
                        const int sub = sub_row[table->code[(unsigned char)aligner->seq_a[x - 1]]];
                        const score_t uM = r0[MATCH][x], uA = r0[GAP_A][x], uB = r0[GAP_B][x];
                        const score_t cM = prow[MATCH][i], cA = prow[GAP_A][i], cB = prow[GAP_B][i];
                        trow0[i - 1] = (uint8_t)(band_trace_code(cM, dA + sub, dB + sub, dM + sub) |
                                                 (band_trace_code(cA, uA + ext, uB + open, uM + open) << 2) |
                                                 (band_trace_code(cB, eA + open, eB + ext, eM + open) << 4));
                        dM = uM;
                        dA = uA;
                        dB = uB;
                        eM = cM;
                        eA = cA;
                        eB = cB;
                    }
                    // Write peeled column c0 + 1 traceback bytes (y = y0+1 .. y1)
                    for (size_t y = y0 + 1; y <= y1; y++) {
                        const int sub = table->scores[table->code[(unsigned char)aligner->seq_b[y - 1]] * tn + code_a0];
                        const size_t r = y - y0;
                        const score_t ldM = lc[MATCH][y - 1 - ly0];
                        const score_t ldA = lc[GAP_A][y - 1 - ly0];
                        const score_t ldB = lc[GAP_B][y - 1 - ly0];
                        const score_t leM = lc[MATCH][y - ly0];
                        const score_t leA = lc[GAP_A][y - ly0];
                        const score_t leB = lc[GAP_B][y - ly0];
                        const score_t uM = pcol[MATCH][r - 1];
                        const score_t uA = pcol[GAP_A][r - 1];
                        const score_t uB = pcol[GAP_B][r - 1];
                        const score_t cM = pcol[MATCH][r];
                        const score_t cA = pcol[GAP_A][r];
                        const score_t cB = pcol[GAP_B][r];
                        aligner->trace[(size_t)(aligner->trace_rows[y] + (ptrdiff_t)(c0 + 1))] =
                            (uint8_t)(band_trace_code(cM, ldA + sub, ldB + sub, ldM + sub) |
                                      (band_trace_code(cA, uA + ext, uB + open, uM + open) << 2) |
                                      (band_trace_code(cB, leA + open, leB + ext, leM + open) << 4));
                    }
                }
                alignment_block_t interior = {.aligner = aligner,
                                              .table = table,
                                              .min = min,
                                              .c0 = c0 + 1,
                                              .width = width - 1,
                                              .r0_c0 = c0,
                                              .y0 = y0 + 1,
                                              .y1 = y1,
                                              .ly0 = y0,
                                              .r0 = {prow[MATCH], prow[GAP_A], prow[GAP_B]},
                                              .lc = {pcol[MATCH], pcol[GAP_A], pcol[GAP_B]},
                                              .lstride = 1,
                                              .band = true,
                                              .score_only = !need_trace,
                                              .trace = need_trace ? aligner->trace : NULL,
                                              .trace_rows = need_trace ? aligner->trace_rows : NULL,
                                              .lastrow = {lastrow ? lastrow[MATCH] : NULL,
                                                          lastrow ? lastrow[GAP_A] : NULL,
                                                          lastrow ? lastrow[GAP_B] : NULL},
                                              .diff = diff_bits,
                                              .floor = dfloor,
                                              .ceiling = dceiling};
                bool filled = alignment_fill_blocks(&interior);
                if (filled && lastrow != NULL) {
                    lastrow[MATCH][c0 + 1] = pcol[MATCH][height - 1];
                    lastrow[GAP_A][c0 + 1] = pcol[GAP_A][height - 1];
                    lastrow[GAP_B][c0 + 1] = pcol[GAP_B][height - 1];
                }
                free(prow_buf);
                free(pcol_buf);
                return filled;
            }
        }
        free(prow_buf);
        free(pcol_buf);
    }

    alignment_block_t tmpl = {
        .aligner = aligner,
        .table = table,
        .min = min,
        .c0 = c0,
        .width = width,
        .y0 = y0,
        .y1 = y1,
        .ly0 = ly0,
        .r0 = {r0[MATCH], r0[GAP_A], r0[GAP_B]},
        .lc = {lc[MATCH], lc[GAP_A], lc[GAP_B]},
        .lstride = 1,
        .band = true,
        .score_only = !need_trace,
        .trace = need_trace ? aligner->trace : NULL,
        .trace_rows = need_trace ? aligner->trace_rows : NULL,
        .lastrow = {lastrow ? lastrow[MATCH] : NULL, lastrow ? lastrow[GAP_A] : NULL, lastrow ? lastrow[GAP_B] : NULL}};
    return alignment_fill_blocks(&tmpl);
}

// Fill strip s of a band again, rows y0 .. y (y in the strip) and its
// columns up to x, into trace from its kept top row. When have_target is
// set, narrow the left edge to the first column whose upper bound to (x, y)
// can reach target_score (minus one for its left boundary).
static bool trace_strips_fill(aligner_t* aligner, trace_strips_t* ts, size_t s, size_t y, size_t x, bool have_target,
                              long long target_score) {
    const size_t w = aligner->score_width, h = aligner->score_height;
    const size_t len_i = w - 1, len_j = h - 1;
    const size_t y0 = ts->y0s[s], span = ts->off[s + 1] - ts->off[s];
    const size_t row_span = span / 3;
    const size_t c0 = ts->c0[s];
    if (x <= c0) return false;
    const size_t c1 = MIN2(c0 + row_span - 1, x);
    size_t r, m;
    // The scores table once, not per strip (building it scans both whole
    // sequences, and a 1 Mb traceback reloads hundreds of strips)
    if (!ts->has_table) {
        if (!sub_table_build(&ts->table, aligner->scoring, aligner->seq_a, len_i, aligner->seq_b, len_j)) return false;
        ts->has_table = true;
    }
    size_t c_start = c0;
    const scoring_t* scoring = aligner->scoring;
    if (have_target && scoring->gap_open <= 0 && scoring->gap_extend <= 0 && !scoring->no_start_gap_penalty &&
        !scoring->no_end_gap_penalty) {
        const long long smax = ts->table.smax;
        const long long ext = scoring->gap_extend;
        const score_t min_sc = ts->min;
        bool col0_needed = false;
        if (c0 == 0) {
            const score_t* c0M = ts->col0;
            const score_t* c0A = c0M + h;
            const score_t* c0B = c0A + h;
            for (r = y0; r <= y; r++) {
                const score_t v = MAX3(c0M[r], c0A[r], c0B[r]);
                if (v <= min_sc) continue;
                const size_t rx = x, ry = y - r;
                const size_t mn = MIN2(rx, ry);
                const size_t diff = rx > ry ? rx - ry : ry - rx;
                if ((long long)v + smax * (long long)mn + ext * (long long)diff >= target_score) {
                    col0_needed = true;
                    break;
                }
            }
        }
        if (!col0_needed) {
            const score_t* rM = ts->rows + ts->off[s];
            const score_t* rA = rM + row_span;
            const score_t* rB = rA + row_span;
            const size_t ry = y - y0 + 1;
            size_t c_first = c1 + 1;
            for (size_t c = c0; c <= c1; c++) {
                const size_t idx = c - c0;
                const score_t v = MAX3(rM[idx], rA[idx], rB[idx]);
                if (v <= min_sc) continue;
                const size_t rx = x - c;
                const size_t mn = MIN2(rx, ry);
                const size_t diff = rx > ry ? rx - ry : ry - rx;
                if ((long long)v + smax * (long long)mn + ext * (long long)diff >= target_score) {
                    c_first = c;
                    break;
                }
            }
            if (c_first <= c1 && c_first > c0 + 1) c_start = c_first - 1;
        }
    }
    const size_t width = c1 - c_start;
    // Its top row, by column (the kept columns run to the strip's own c1)
    for (m = 0; m < 3; m++)
        memcpy(ts->top + m * w + c_start, ts->rows + ts->off[s] + m * row_span + (c_start - c0),
               (width + 1) * sizeof(score_t));
    score_t* top[3] = {ts->top, ts->top + w, ts->top + 2 * w};
    for (r = y0; r <= y; r++) aligner->trace_rows[r] = (ptrdiff_t)((r - y0) * width) - (ptrdiff_t)(c_start + 1);
    score_t* lc[3];
    size_t ly0 = 0;
    for (m = 0; m < 3; m++) {
        if (c_start == 0)
            lc[m] = ts->col0 + m * h;
        else {
            // As the fill set it: the cell above the strip, then min
            score_t* lcm = ts->lcol + m * (ts->strip + 1);
            lcm[0] = top[m][c_start];
            for (r = 1; r <= y - y0 + 1; r++) lcm[r] = ts->min;
            lc[m] = lcm;
            ly0 = y0 - 1;
        }
    }
    score_t dfloor = 0, dceiling = 0;
    int diff_bits = aligner->opts.diff ? alignment_band_diff_bits(&ts->table, aligner->scoring, &dfloor, &dceiling) : 0;
    bool filled = band_fill_strip(aligner, &ts->table, ts->min, c_start, width, y0, y, top, lc, ly0, true, NULL,
                                  diff_bits, dfloor, dceiling);
    if (filled) {
        ts->loaded = s;
        ts->loaded_y = y;
        ts->loaded_c0 = c_start;
        ts->loaded_x = c1;
    } else
        ts->loaded = ts->nstrips; // none
    return filled;
}

static bool trace_strips_load(aligner_t* aligner, size_t x, size_t y, bool have_target, long long target_score) {
    trace_strips_t* ts = aligner->trace_strips;
    if (ts == NULL || y == 0) return true;
    if (ts->loaded < ts->nstrips && y >= ts->y0s[ts->loaded] && y <= ts->loaded_y && x > ts->loaded_c0 &&
        x <= ts->loaded_x)
        return true;
    // The strip holding row y: the last starting at or above it
    size_t lo = 0, hi = ts->nstrips - 1;
    while (lo < hi) {
        const size_t mid = (lo + hi + 1) / 2;
        if (ts->y0s[mid] <= y)
            lo = mid;
        else
            hi = mid - 1;
    }
    const size_t s = lo;
    if (s == ts->loaded && y <= ts->loaded_y && x > ts->loaded_c0 && x <= ts->loaded_x) return true;
    return trace_strips_fill(aligner, ts, s, y, x, have_target, target_score);
}

bool alignment_trace_load(aligner_t* aligner, size_t x, size_t y) {
    return trace_strips_load(aligner, x, y, false, 0);
}

bool alignment_trace_load_scored(aligner_t* aligner, size_t x, size_t y, long long target_score) {
    return trace_strips_load(aligner, x, y, true, target_score);
}

// The diagonals x - y the strips below row y need, from row y's cells
// (columns c0+1 .. c1, plus real column 0 when c0 == 0) and a lower bound lb
// on the best score. A cell scoring v can end no better than its bound,
// v + smax min(i, j) + e |i - j| (i, j the letters left of each sequence,
// e the gap extension). A step towards diagonal len_i - len_j does not
// raise the bound and one away displaces a matched pair and adds two gap
// extensions, lowering it by at least smax - 2e, so from a cell whose bound
// is lb + k, cells with bounds of lb or more lie only on the diagonals from
// it to len_i - len_j and k / (smax - 2e) beyond. A cell with a bound under
// lb is on no best path, and could not tie with a cell on one, so leaving it
// out changes no cell on a best path (the computational volume A*PA2 narrows
// its band to: Groot Koerkamp 2024, WABI). Narrows *lo .. *hi to those
// diagonals; no change if the gap extension is 0, or no cell's bound reaches lb
static void alignment_band_narrow(score_t* const row[3], score_t* const col0[3], size_t y, size_t c0, size_t c1,
                                  size_t len_i, size_t len_j, score_t smax, int gap_extend, score_t lb, ptrdiff_t* lo,
                                  ptrdiff_t* hi) {
    if (gap_extend >= 0) return;
    const long long e2 = (long long)smax - 2LL * gap_extend;
    const ptrdiff_t D = (ptrdiff_t)len_i - (ptrdiff_t)len_j;
    ptrdiff_t nlo = PTRDIFF_MAX, nhi = PTRDIFF_MIN;
    size_t x;
    if (c0 == 0) {
        const long long v = MAX3(col0[MATCH][y], col0[GAP_A][y], col0[GAP_B][y]);
        const size_t ri = len_i, rj = len_j - y;
        const long long bound = v + (long long)smax * (long long)MIN2(ri, rj) +
                                (long long)gap_extend * (long long)(ri > rj ? ri - rj : rj - ri);
        if (bound >= lb) {
            const ptrdiff_t d = -(ptrdiff_t)y;
            const ptrdiff_t k = (ptrdiff_t)MIN2((bound - lb) / e2, (long long)(len_i + len_j));
            nlo = MIN2(nlo, MIN2(d, D) - k);
            nhi = MAX2(nhi, MAX2(d, D) + k);
        }
    }
    for (x = c0 + 1; x <= c1; x++) {
        const long long v = MAX3(row[MATCH][x], row[GAP_A][x], row[GAP_B][x]);
        const size_t ri = len_i - x, rj = len_j - y;
        const long long bound = v + (long long)smax * (long long)MIN2(ri, rj) +
                                (long long)gap_extend * (long long)(ri > rj ? ri - rj : rj - ri);
        if (bound < lb) continue;
        const ptrdiff_t d = (ptrdiff_t)x - (ptrdiff_t)y;
        const ptrdiff_t k = (ptrdiff_t)MIN2((bound - lb) / e2, (long long)(len_i + len_j));
        nlo = MIN2(nlo, MIN2(d, D) - k);
        nhi = MAX2(nhi, MAX2(d, D) + k);
    }
    if (nlo > nhi) return;
    *lo = MAX2(*lo, nlo);
    *hi = MIN2(*hi, nhi);
}

// Rows per strip of a band of cols columns per row: the setting, or a
// quarter of the columns and at least 64
static size_t band_strip_rows(const alignment_options_t* o, double cols) {
    return o->band_strip_rows ? o->band_strip_rows : MAX2(64, (size_t)(cols / 4));
}

// What a band costs against the whole fill: the pair's sizes, the whole
// fill's threads and the fraction of the whole fill's time per cell a band
// must stay under
typedef struct {
    size_t len_i, len_j;
    ptrdiff_t D;         // len_i - len_j, the last cell's diagonal
    double full_threads; // the whole fill's threads
    double pays;         // a band must cost under this much of the whole fill
    score_t smax;
} band_cost_t;

// A fill on t threads runs about max(1, t/2) times faster (16 threads:
// 6-8x); a narrow band runs on one
static double threads_speedup(double threads) {
    return MAX2(1.0, threads / 2);
}

static void band_cost_init(const aligner_t* aligner, const sub_table_t* table, band_cost_t* c) {
    c->len_i = aligner->score_width - 1;
    c->len_j = aligner->score_height - 1;
    c->D = (ptrdiff_t)c->len_i - (ptrdiff_t)c->len_j;
    // The whole fill's threads, or one for a narrow band
    c->full_threads = (double)alignment_fill_threads(&aligner->opts, c->len_i, c->len_j, true);
    // A band must cost under this much of the whole fill, whose difference-
    // encoded lanes (where they apply) take about 0.6 of the time per cell
    // of the band's absolute ones: banding at 20 kb and 3-20% divergence
    // found the band too narrow and filled the whole matrix anyway, 0.033 ->
    // 0.044 s
    score_t floor, ceiling;
    const int full_diff = aligner->opts.diff ? alignment_diff_bits(table, aligner->scoring, &floor, &ceiling) : 0;
    const int band_diff = aligner->opts.diff ? alignment_band_diff_bits(table, aligner->scoring, &floor, &ceiling) : 0;
    c->pays = (full_diff != 0 && band_diff != full_diff) ? 0.35 : 0.6;
    c->smax = table->smax;
}

// Columns per row of a band of half-width bw
static double band_cols(const band_cost_t* c, size_t bw) {
    return (double)(c->D < 0 ? -c->D : c->D) + 2.0 * (double)bw + 1;
}

// The first band's half-width (*bw): from the best score itself where the
// wavefront algorithm finds it within its budget (close pairs; *have_exact
// and *exact), so the band it needs is filled once (50 kb at 0.1%: 0.040
// -> 0.018 s), else the narrowest allowed. False where no band could pay:
// even the narrowest with the shortest strips against a full compact fill
// on one thread, or one wide enough for a high guess at the best score
// (the first, narrow band would only find that out: 20 kb at 3-20%
// divergence, 0.044 -> 0.033 s)
static bool band_first_width(const aligner_t* aligner, const sub_table_t* table, const band_cost_t* c, size_t* bw,
                             bool* have_exact, score_t* exact) {
    const scoring_t* scoring = aligner->scoring;
    const size_t len_i = c->len_i, len_j = c->len_j;

    if (c->full_threads <= 1.0) {
        const double min_cols = band_cols(c, aligner->opts.band_min_width);
        const size_t min_strip = band_strip_rows(&aligner->opts, 0);
        if (min_cols + (double)min_strip >= c->pays * (double)len_i) return false;
    }

    double guess;
    const size_t budget = aligner->opts.band_wfa_budget;
    *have_exact =
        budget > 0 && len_i <= SIZE_MAX / budget &&
        alignment_wfa_score(table, scoring, aligner->seq_a, len_i, aligner->seq_b, len_j, budget * len_i, exact);
    if (*have_exact) guess = *exact;
    if ((*have_exact || alignment_score_guess(table, scoring, aligner->seq_a, len_i, aligner->seq_b, len_j, &guess)) &&
        guess > (double)INT_MIN && guess < (double)INT_MAX) {
        const size_t need = alignment_band_width(c->smax, scoring->gap_extend, len_i, len_j, (score_t)guess);
        if (need >= len_i) return false;
        // The least any band at least that wide could cost by band_plan()'s
        // rule. A wider band can get more threads and so cost less than a
        // narrower one (50 kb at 3%), so: on one thread, its columns per row;
        // on several, at least twice the columns per block, and its columns
        // shared by as many threads as the whole fill has
        const double gcols = band_cols(c, need);
        const size_t gstrip = band_strip_rows(&aligner->opts, gcols);
        const double one = gcols + (double)gstrip;
        const double several =
            MAX2(2.0 * (double)aligner->opts.band_block_min_cols, one / threads_speedup(c->full_threads));
        if (MIN2(one, several) >= c->pays * (double)len_i / threads_speedup(c->full_threads)) return false;
    }

    *bw = aligner->opts.band_min_width;
    if (*have_exact) {
        *bw = MAX2(*bw, alignment_band_width(c->smax, scoring->gap_extend, len_i, len_j, *exact));
        atomic_fetch_add(&aln_stat_band_wfa_sized, 1);
    }
    return true;
}

// The strips of one band: their height, whether only one strip's bytes
// are kept at a time (see alignment_band_keep_max_cells), the shortest a
// narrowed strip gets, and the most strips there can be
typedef struct {
    size_t strip, min_rows, max_strips;
    bool keep;
    bool score_only;
} band_plan_t;

// Cells a band may keep every byte of: the setting, or at most 256 MiB
// (capped further to a quarter of physical memory on small-RAM hosts, found
// once) so large bands switch to strip checkpointing instead of faulting
// gigabytes of traceback bytes
static double band_keep_max(const aligner_t* aligner) {
    if (aligner->opts.band_keep_max_cells != 0) return (double)aligner->opts.band_keep_max_cells;
    static atomic_size_t cached_keep_max = 0;
    size_t km = atomic_load_explicit(&cached_keep_max, memory_order_relaxed);
    if (km == 0) {
        const size_t cap = (size_t)256 << 20;
        long pages = sysconf(_SC_PHYS_PAGES), page = sysconf(_SC_PAGESIZE);
        km = pages > 0 && page > 0 && (size_t)pages <= SIZE_MAX / (size_t)page ? ((size_t)pages * (size_t)page) / 4
                                                                               : cap;
        if (km == 0 || km > cap) km = cap;
        atomic_store_explicit(&cached_keep_max, km, memory_order_relaxed);
    }
    return (double)km;
}

typedef enum { PLAN_FILL, PLAN_WIDEN, PLAN_STOP } band_verdict_t;

// Plan the strips of a band of half-width *bw: PLAN_FILL with the plan;
// PLAN_WIDEN with *bw raised, where the band would not pay but a wider one
// could get more threads and so cost less (*widened counts those in a row,
// up to 8); PLAN_STOP once no band pays
static band_verdict_t band_plan(const aligner_t* aligner, const band_cost_t* c, size_t* bw, int* widened,
                                band_plan_t* p) {
    if (*bw >= c->len_i) return PLAN_STOP;
    // Columns per row, plus the strip height the window grows by
    const double cols = band_cols(c, *bw);
    size_t strip = band_strip_rows(&aligner->opts, cols);
    const bool keep = (double)c->len_j * (cols + (double)strip) > band_keep_max(aligner);
    if (keep && !aligner->opts.band_strip_rows) {
        // Kept strips: about sqrt(12 x rows) rows, so a strip's bytes and the
        // rows kept take about the same memory
        size_t most;
        for (most = 64; most * most < 12 * c->len_j; most++) {
        }
        strip = MIN2(strip, most);
    }
    // A strip's own rows add as many columns to its band as its diagonals
    // span, so once narrowing leaves few diagonals, strips get shorter
    // (about half the diagonals, at least min_rows): the most strips there
    // can be sizes the kept strips' tables
    const size_t min_rows = MIN2((size_t)32, strip);
    const double band_threads = (double)alignment_fill_threads(&aligner->opts, (size_t)cols + strip, strip, false);
    if ((cols + (double)strip) / threads_speedup(band_threads) >=
        c->pays * (double)c->len_i / threads_speedup(c->full_threads)) {
        if (*widened < 8 && band_threads < c->full_threads && *bw < c->len_i) {
            *bw += MAX2(*bw / 4, (size_t)1);
            (*widened)++;
            return PLAN_WIDEN;
        }
        return PLAN_STOP;
    }
    *widened = 0;
    p->strip = strip;
    p->keep = keep;
    p->min_rows = min_rows;
    p->max_strips = c->len_j / min_rows + 2;
    return PLAN_FILL;
}

// The buffers of one band fill, beside the aligner's traceback bytes and
// row offsets: the top row of the strip being filled (top, the three
// matrices by column), the column left of a strip (lcol) and, with keep,
// the table of kept strips (ts, with room for rows_cap scores of their
// top rows)
typedef struct {
    score_t *top, *lcol;
    trace_strips_t* ts;
    size_t rows_cap;
} band_bufs_t;

// Room for the band: every strip's bytes, or kept strips: the biggest
// strip's bytes, and every strip's top row (with column 0, which the first
// strips use). Strips narrowed by a lower bound need less. False if out of
// memory (ts freed; top and lcol stay for the caller to free)
static bool band_alloc(aligner_t* aligner, const band_cost_t* c, const band_plan_t* p, score_t min,
                       score_t* const col0[3], ptrdiff_t dlo, ptrdiff_t dhi, band_bufs_t* bufs) {
    const size_t w = c->len_i + 1, h = c->len_j + 1;
    size_t y0, y1, c0, c1, m;

    // Each row keeps the bytes of its strip's columns
    if (aligner->trace_rows_capacity < h) {
        free(aligner->trace_rows);
        aligner->trace_rows = aln_malloc(h * sizeof(ptrdiff_t));
        aligner->trace_rows_capacity = aligner->trace_rows != NULL ? h : 0;
    }
    if (bufs->top == NULL) bufs->top = aln_malloc(3 * w * sizeof(score_t));
    score_t* lc = aln_realloc(bufs->lcol, 3 * (p->strip + 1) * sizeof(score_t));
    if (lc != NULL) bufs->lcol = lc;
    if (aligner->trace_rows == NULL || bufs->top == NULL || lc == NULL) return false;

    size_t cells = 0, kept = 0;
    const size_t max_scores = SIZE_MAX / sizeof(score_t);
    for (y0 = 1; y0 <= c->len_j; y0 = y1 + 1) {
        alignment_strip(y0, p->strip, c->len_i, c->len_j, dlo, dhi, &y1, &c0, &c1);
        if (p->keep) {
            cells = MAX2(cells, (y1 - y0 + 1) * (c1 - c0));
            const size_t span = c1 - c0 + 1;
            if (span > max_scores / 3 || 3 * span > max_scores - kept) return false;
            kept += 3 * span;
        } else
            cells += (y1 - y0 + 1) * (c1 - c0);
    }
    trace_strips_free(aligner->trace_strips);
    aligner->trace_strips = NULL;
    bufs->ts = NULL;
    bufs->rows_cap = MAX2(kept, (size_t)3);
    if (p->keep) {
        if (p->max_strips >= SIZE_MAX / sizeof(size_t) || bufs->rows_cap > max_scores) return false;
        trace_strips_t* ts = aln_calloc(1, sizeof(trace_strips_t));
        if (ts != NULL) {
            ts->strip = p->strip;
            ts->nstrips = ts->loaded = p->max_strips;
            ts->c0 = aln_malloc(p->max_strips * sizeof(size_t));
            ts->y0s = aln_malloc((p->max_strips + 1) * sizeof(size_t));
            ts->min = min;
            ts->off = aln_malloc((p->max_strips + 1) * sizeof(size_t));
            ts->rows = aln_malloc(bufs->rows_cap * sizeof(score_t));
            ts->col0 = aln_malloc(3 * h * sizeof(score_t));
            ts->top = aln_malloc(3 * w * sizeof(score_t));
            ts->lcol = aln_malloc(3 * (p->strip + 1) * sizeof(score_t));
        }
        if (ts == NULL || ts->off == NULL || ts->c0 == NULL || ts->y0s == NULL || ts->rows == NULL ||
            ts->col0 == NULL || ts->top == NULL || ts->lcol == NULL) {
            trace_strips_free(ts);
            return false;
        }
        for (m = 0; m < 3; m++) memcpy(ts->col0 + m * h, col0[m], h * sizeof(score_t));
        bufs->ts = ts;
    }
    if (!alignment_trace_capacity(aligner, cells)) {
        trace_strips_free(bufs->ts);
        bufs->ts = NULL;
        return false;
    }
    return true;
}

// One band fill: what every strip needs, and what the fill learns
typedef struct {
    aligner_t* aligner;
    const sub_table_t* table;
    const band_cost_t* cost;
    score_t min;
    score_t *const *row0, *const *col0; // row 0 and column 0 by matrix
    ptrdiff_t dlo, dhi;                 // the band's diagonals
    band_plan_t plan;
    band_bufs_t bufs;
    // A lower bound on the best score, once known, narrows strips
    bool have_lb;
    score_t lb;
    // Seeds narrow strips further (alignment_seeds.c), built once a lower
    // bound is known
    seeds_t* seeds;
    bool seeds_tried;
    // Certified per-piece cost-floor corridor (alignment_corridor.c)
    corridor_t* cor;
    // Optional cap on ts->rows score entries (0 = unlimited; non-zero enforces
    // strictly linear O(m + n) checkpoint memory for --linear)
    size_t max_rows_cap;
    bool rows_cap_hit;
} band_fill_t;

// Fill the band's strips from the top: each over the columns its rows'
// diagonals reach, from the strip above's last row (min where that strip
// did not reach), narrowed by the lower bound and the seeds. Each strip's
// bytes go to the aligner's trace (with keep, over the last strip's; the
// table ts keeps each strip's top row). *strips gets how many there were.
// False if out of memory part way
static bool band_fill_strips(band_fill_t* f, size_t* strips) {
    aligner_t* aligner = f->aligner;
    const scoring_t* scoring = aligner->scoring;
    const sub_table_t* table = f->table;
    const size_t len_i = f->cost->len_i, len_j = f->cost->len_j;
    const size_t w = len_i + 1;
    const score_t min = f->min, smax = f->cost->smax;
    const size_t strip = f->plan.strip, min_rows = f->plan.min_rows;
    const bool keep = f->plan.keep;
    const bool score_only = f->plan.score_only;
    trace_strips_t* ts = f->bufs.ts;
    size_t i, m, y0, y1, c0, c1;

    // Row 0, then each strip's last row for the next
    score_t *topm[3] = {f->bufs.top, f->bufs.top + w, f->bufs.top + 2 * w}, *lcm[3];
    for (m = 0; m < 3; m++) {
        memcpy(topm[m], f->row0[m], w * sizeof(score_t));
        lcm[m] = f->bufs.lcol + m * (strip + 1);
    }

    score_t dfloor = 0, dceiling = 0;
    const int diff_bits = aligner->opts.diff ? alignment_band_diff_bits(table, scoring, &dfloor, &dceiling) : 0;

    size_t jr_prev = len_i; // the top row is right up to here
    size_t s = 0, used = 0, c0_prev = 0, rows_cap = f->bufs.rows_cap;
    ptrdiff_t sdlo = f->dlo, sdhi = f->dhi; // this strip's diagonals
    if (f->cor != NULL) corridor_narrow_row0(f->cor, f->row0, &sdlo, &sdhi);
    for (y0 = 1; y0 <= len_j; y0 = y1 + 1, s++) {
        // Not left of the strip above's left column: a path only moves right,
        // so one reaching a cell there passes left of the strip above too
        sdlo = MAX2(sdlo, (ptrdiff_t)c0_prev + 1 - (ptrdiff_t)y0);
        const size_t span_d = sdhi >= sdlo ? (size_t)(sdhi - sdlo) + 1 : 1;
        const size_t rows = f->cor != NULL ? strip : (s == 0 ? strip : MIN2(strip, MAX2(min_rows, span_d / 2)));
        alignment_strip(y0, rows, len_i, len_j, sdlo, sdhi, &y1, &c0, &c1);
        c0_prev = c0;
        // Columns the strip above did not reach
        for (i = jr_prev + 1; i <= c1; i++) topm[MATCH][i] = topm[GAP_A][i] = topm[GAP_B][i] = min;
        jr_prev = c1;
        if (!score_only && f->cor != NULL) {
            const size_t strip_cells = (y1 - y0 + 1) * (c1 - c0);
            if (!alignment_trace_capacity(aligner, strip_cells)) break;
        }
        if (keep) {
            // The strip's top row, and its bytes from the start of trace
            const size_t span = c1 - c0 + 1;
            const size_t max_scores = SIZE_MAX / sizeof(score_t);
            if (s == 0) ts->off[0] = 0;
            ts->c0[s] = c0;
            ts->y0s[s] = y0;
            if (span > max_scores / 3 || 3 * span > max_scores - ts->off[s]) break;
            const size_t need = ts->off[s] + 3 * span;
            if (f->max_rows_cap > 0 && need > f->max_rows_cap) {
                f->rows_cap_hit = true;
                break;
            }
            if (need > rows_cap) {
                const size_t dbl = rows_cap <= max_scores / 2 ? 2 * rows_cap : max_scores;
                size_t cap = MAX2(dbl, need);
                if (f->max_rows_cap > 0 && cap > f->max_rows_cap) cap = f->max_rows_cap;
                score_t* grown = aln_realloc(ts->rows, cap * sizeof(score_t));
                if (grown == NULL) break; // out of memory: y0 <= len_j below
                ts->rows = grown;
                rows_cap = cap;
            }
            for (m = 0; m < 3; m++) memcpy(ts->rows + ts->off[s] + m * span, topm[m] + c0, span * sizeof(score_t));
            ts->off[s + 1] = ts->off[s] + 3 * span;
            for (i = y0; i <= y1; i++) aligner->trace_rows[i] = (ptrdiff_t)((i - y0) * (c1 - c0)) - (ptrdiff_t)(c0 + 1);
        } else if (!score_only)
            for (i = y0; i <= y1; i++, used += c1 - c0) aligner->trace_rows[i] = (ptrdiff_t)used - (ptrdiff_t)(c0 + 1);

        const bool need_trace = !score_only && (!keep || y1 == len_j);
        score_t* lc[3];
        size_t ly0 = 0;
        for (m = 0; m < 3; m++) {
            if (c0 == 0)
                lc[m] = f->col0[m]; // the real column 0
            else {
                // Column c0 is outside the band, apart from the cell above the
                // strip (diagonally before its first cell)
                lcm[m][0] = topm[m][c0];
                for (i = 1; i <= y1 - y0 + 1; i++) lcm[m][i] = min;
                lc[m] = lcm[m];
                ly0 = y0 - 1;
            }
        }
        if (!band_fill_strip(aligner, table, min, c0, c1 - c0, y0, y1, topm, lc, ly0, need_trace, topm, diff_bits,
                             dfloor, dceiling))
            break;
        // Column c0 of the last row is outside the band, for a strip below
        // with the same left column
        if (c0 > 0) topm[MATCH][c0] = topm[GAP_A][c0] = topm[GAP_B][c0] = min;
        sdlo = f->dlo;
        sdhi = f->dhi;
        if (f->cor != NULL) {
            if (y1 < len_j) corridor_narrow(f->cor, topm, f->col0, s + 1, c0, c1, &sdlo, &sdhi);
        } else if (f->have_lb) {
            alignment_band_narrow(topm, f->col0, y1, c0, c1, len_i, len_j, smax, scoring->gap_extend, f->lb, &sdlo,
                                  &sdhi);
            if (aligner->opts.band_seeds && !f->seeds_tried) {
                f->seeds_tried = true;
                f->seeds = seeds_build(table, scoring, aligner->seq_a, len_i, aligner->seq_b, len_j, smax,
                                       aligner->opts.seed_length);
            }
            if (f->seeds != NULL && y1 < len_j) {
                // Over the rows the next strip would have at these diagonals
                // (it may get fewer: the same cells, in part)
                const size_t next_d = sdhi >= sdlo ? (size_t)(sdhi - sdlo) + 1 : 1;
                const size_t next = MIN2(strip, MAX2(min_rows, next_d / 2));
                seeds_narrow(f->seeds, topm, f->col0, y1, c0, c1, MIN2(len_j, y1 + next), smax, scoring->gap_extend,
                             f->lb, &sdlo, &sdhi);
            }
        }
    }
    *strips = s;
    return y0 > len_j;
}

// Fast narrow-band score-only pilot pass to obtain a feasible global score
// (*lb_out) and approximate column positions (*j_pil_out[0..P]) at every
// CORRIDOR_PIECE-row boundary. Returns false if |D| > 2048 or allocation fails.
static bool band_corridor_pilot(aligner_t* aligner, const sub_table_t* table, const band_cost_t* cost, score_t min,
                                score_t* const row0[3], score_t* const col0[3], score_t* lb_out, size_t** j_pil_out) {
    const size_t len_i = cost->len_i, len_j = cost->len_j;
    const ptrdiff_t D = cost->D;
    const size_t dabs = D < 0 ? (size_t)(-D) : (size_t)D;
    if (dabs > 2048 || len_i < 16384 || len_j < 16384) return false;

    const size_t bw = len_j >= 250000 ? 384 : 128;
    const ptrdiff_t dlo = MIN2(0, D) - (ptrdiff_t)bw;
    const ptrdiff_t dhi = MAX2(0, D) + (ptrdiff_t)bw;
    const size_t strip = CORRIDOR_PIECE;
    const size_t w = len_i + 1;
    const size_t P = len_j / strip;

    score_t* top = aln_malloc(3 * w * sizeof(score_t));
    score_t* lcol = aln_malloc(3 * (strip + 1) * sizeof(score_t));
    size_t* j_pil = aln_malloc((P + 1) * sizeof(size_t));
    if (top == NULL || lcol == NULL || j_pil == NULL) {
        free(top);
        free(lcol);
        free(j_pil);
        return false;
    }
    score_t* topm[3] = {top, top + w, top + 2 * w};
    score_t* lcm[3] = {lcol, lcol + (strip + 1), lcol + 2 * (strip + 1)};
    for (size_t m = 0; m < 3; m++) memcpy(topm[m], row0[m], w * sizeof(score_t));

    score_t dfloor = 0, dceiling = 0;
    const int diff_bits =
        aligner->opts.diff ? alignment_band_diff_bits(table, aligner->scoring, &dfloor, &dceiling) : 0;
    const int64_t smax = (int64_t)cost->smax;
    j_pil[0] = 0;
    size_t jr_prev = len_i;
    size_t s = 0, y0, y1, c0, c1;
    bool ok = true;
    for (y0 = 1; y0 <= len_j; y0 = y1 + 1, s++) {
        alignment_strip(y0, strip, len_i, len_j, dlo, dhi, &y1, &c0, &c1);
        for (size_t i = jr_prev + 1; i <= c1; i++) topm[MATCH][i] = topm[GAP_A][i] = topm[GAP_B][i] = min;
        jr_prev = c1;
        score_t* lc[3];
        size_t ly0 = 0;
        for (size_t m = 0; m < 3; m++) {
            if (c0 == 0)
                lc[m] = col0[m];
            else {
                lcm[m][0] = topm[m][c0];
                for (size_t i = 1; i <= y1 - y0 + 1; i++) lcm[m][i] = min;
                lc[m] = lcm[m];
                ly0 = y0 - 1;
            }
        }
        if (!band_fill_strip(aligner, table, min, c0, c1 - c0, y0, y1, topm, lc, ly0, false, topm, diff_bits, dfloor,
                             dceiling)) {
            ok = false;
            break;
        }
        if (c0 > 0) topm[MATCH][c0] = topm[GAP_A][c0] = topm[GAP_B][c0] = min;
        if (s + 1 <= P) {
            int64_t best_pen = INT64_MAX;
            size_t best_x = c0 + 1;
            const size_t x_lo = c0 == 0 ? 0 : c0 + 1;
            for (size_t x = x_lo; x <= c1; x++) {
                const score_t v = x == 0 ? MAX3(col0[MATCH][y1], col0[GAP_A][y1], col0[GAP_B][y1])
                                         : MAX3(topm[MATCH][x], topm[GAP_A][x], topm[GAP_B][x]);
                if (v <= min) continue;
                const int64_t pen = smax * ((int64_t)x + (int64_t)y1) - 2LL * (int64_t)v;
                if (pen < best_pen) {
                    best_pen = pen;
                    best_x = x;
                }
            }
            j_pil[s + 1] = best_x;
        }
    }
    score_t lb = min;
    if (ok) {
        lb = MAX3(topm[MATCH][len_i], topm[GAP_A][len_i], topm[GAP_B][len_i]);
        if (lb <= min) ok = false;
    }
    free(top);
    free(lcol);
    if (!ok) {
        free(j_pil);
        return false;
    }
    *lb_out = lb;
    *j_pil_out = j_pil;
    return true;
}

// Allocate modest initial buffers for a certified corridor fill (ts->rows and
// aligner->trace grow dynamically per strip as needed).
static bool band_alloc_corridor(aligner_t* aligner, const band_cost_t* c, const band_plan_t* p, score_t min,
                                score_t* const col0[3], size_t max_rows_cap, band_bufs_t* bufs) {
    const size_t w = c->len_i + 1, h = c->len_j + 1;
    if (!p->score_only && aligner->trace_rows_capacity < h) {
        free(aligner->trace_rows);
        aligner->trace_rows = aln_malloc(h * sizeof(ptrdiff_t));
        aligner->trace_rows_capacity = aligner->trace_rows != NULL ? h : 0;
    }
    if (bufs->top == NULL) bufs->top = aln_malloc(3 * w * sizeof(score_t));
    score_t* lc = aln_realloc(bufs->lcol, 3 * (p->strip + 1) * sizeof(score_t));
    if (lc != NULL) bufs->lcol = lc;
    if ((!p->score_only && aligner->trace_rows == NULL) || bufs->top == NULL || lc == NULL) return false;

    trace_strips_free(aligner->trace_strips);
    aligner->trace_strips = NULL;
    bufs->ts = NULL;
    if (p->keep) {
        const size_t max_scores = SIZE_MAX / sizeof(score_t);
        size_t init_rows = p->max_strips <= max_scores / (3 * 512) ? p->max_strips * 3 * 512 : (size_t)1 << 20;
        if (init_rows > ((size_t)4 << 20)) init_rows = (size_t)4 << 20;
        if (max_rows_cap > 0 && init_rows > max_rows_cap) init_rows = max_rows_cap;
        if (init_rows < 3) init_rows = 3;
        bufs->rows_cap = init_rows;
        if (p->max_strips >= SIZE_MAX / sizeof(size_t)) return false;
        trace_strips_t* ts = aln_calloc(1, sizeof(trace_strips_t));
        if (ts != NULL) {
            ts->strip = p->strip;
            ts->nstrips = ts->loaded = p->max_strips;
            ts->c0 = aln_malloc(p->max_strips * sizeof(size_t));
            ts->y0s = aln_malloc((p->max_strips + 1) * sizeof(size_t));
            ts->min = min;
            ts->off = aln_malloc((p->max_strips + 1) * sizeof(size_t));
            ts->rows = aln_malloc(init_rows * sizeof(score_t));
            ts->col0 = aln_malloc(3 * h * sizeof(score_t));
            ts->top = aln_malloc(3 * w * sizeof(score_t));
            ts->lcol = aln_malloc(3 * (p->strip + 1) * sizeof(score_t));
        }
        if (ts == NULL || ts->off == NULL || ts->c0 == NULL || ts->y0s == NULL || ts->rows == NULL ||
            ts->col0 == NULL || ts->top == NULL || ts->lcol == NULL) {
            trace_strips_free(ts);
            return false;
        }
        for (size_t m = 0; m < 3; m++) memcpy(ts->col0 + m * h, col0[m], h * sizeof(score_t));
        bufs->ts = ts;
    }
    return true;
}

// Attempt a certified path-following corridor fill (per-piece cost floors).
// Returns FILL_DONE on success, FILL_SKIPPED if not applicable (or if
// max_rows_cap was exceeded), or FILL_NOMEM on allocation failure.
static fill_result_t band_try_corridor(band_fill_t* f, bool score_only, size_t max_rows_cap) {
    aligner_t* aligner = f->aligner;
    const band_cost_t* cost = f->cost;
    if (cost->len_i < 16384 || cost->len_j < 16384) return FILL_SKIPPED;

    score_t pil_lb = f->lb;
    size_t* j_pil = NULL;
    if (!band_corridor_pilot(aligner, f->table, cost, f->min, f->row0, f->col0, &pil_lb, &j_pil)) {
        return FILL_SKIPPED;
    }
    if (f->have_lb && f->lb > pil_lb) pil_lb = f->lb;

    const int threads = (int)alignment_fill_threads(&aligner->opts, cost->len_i, cost->len_j, true);
    corridor_t* cor = corridor_build(f->table, aligner->scoring, aligner->seq_b, cost->len_j, aligner->seq_a,
                                     cost->len_i, true, pil_lb, j_pil, threads);
    free(j_pil);
    if (cor == NULL) return FILL_SKIPPED;

    if (max_rows_cap > 0) {
        const int64_t slack = cor->U > cor->F_total ? cor->U - cor->F_total : 0;
        const size_t est_w = (size_t)(slack / cor->gamma) + CORRIDOR_PIECE;
        const size_t nstrips_est = cost->len_j / CORRIDOR_PIECE + 2;
        if (est_w > max_rows_cap / 3 || nstrips_est > max_rows_cap / (3 * est_w)) {
            corridor_free(cor);
            return FILL_SKIPPED;
        }
    }

    f->cor = cor;
    f->have_lb = true;
    f->lb = pil_lb;
    f->dlo = MIN2(0, cost->D) - cor->lem1_bw;
    f->dhi = MAX2(0, cost->D) + cor->lem1_bw;
    f->plan.strip = CORRIDOR_PIECE;
    f->plan.min_rows = CORRIDOR_PIECE;
    f->plan.max_strips = cost->len_j / CORRIDOR_PIECE + 2;
    f->plan.keep = !score_only;
    f->plan.score_only = score_only;
    f->max_rows_cap = max_rows_cap;
    f->rows_cap_hit = false;

    if (!band_alloc_corridor(aligner, cost, &f->plan, f->min, f->col0, max_rows_cap, &f->bufs)) {
        corridor_free(cor);
        f->cor = NULL;
        return FILL_NOMEM;
    }

    atomic_fetch_add(&aln_stat_band_tries, 1);
    size_t strips = 0;
    const bool ok = band_fill_strips(f, &strips);
    corridor_free(cor);
    f->cor = NULL;

    if (!ok) {
        trace_strips_free(f->bufs.ts);
        f->bufs.ts = NULL;
        return f->rows_cap_hit ? FILL_SKIPPED : FILL_NOMEM;
    }

    if (f->bufs.ts != NULL) {
        trace_strips_t* ts = f->bufs.ts;
        ts->nstrips = strips;
        ts->y0s[strips] = cost->len_j + 1;
        ts->loaded = strips - 1;
        ts->loaded_y = cost->len_j;
        ts->loaded_c0 = ts->c0[strips - 1];
        ts->loaded_x = cost->len_i;
        aligner->trace_strips = ts;
        f->bufs.ts = NULL;
    }
    atomic_fetch_add(&aln_stat_corridor_fills, 1);
    return FILL_DONE;
}

// Compact Needleman-Wunsch fill of only the cells near the main diagonals.
// A path through a cell far from them needs many gap characters, which caps
// its score (alignment_band_width()). The rows run in strips, each over
// just the columns its rows' band reaches, with min for the column on its
// left and for top-row cells the strip above did not fill: cells next to
// those come out too low, never too high, and cells whose best path stays
// in the band are exact. If the best score found (a real alignment's)
// needs no wider band, every path scoring as much is inside it, so no cell
// outside could tie with one on a best path, and the traceback takes the
// same steps as with every cell filled. Otherwise the band is widened and
// filled again. Returns false, with nothing done, once a band would not be
// faster than the whole fill on its threads. A band of more than
// band_keep_max_cells cells keeps one strip's bytes at a time, and each
// strip's top row (aligner->trace_strips, see alignment_trace_load()), in
// strips of at most about sqrt(12 x rows) rows.
// In turn: band_cost_init() and band_first_width() decide whether any band
// could pay and how wide the first is; then for each width band_plan() its
// strips, band_alloc() their room and band_fill_strips() the fill, and the
// best score found says whether the band held (done) or how much wider the
// next must be
fill_result_t alignment_fill_banded(aligner_t* aligner, const sub_table_t* table, score_t min, score_t* const row0[3],
                                    score_t* const col0[3]) {
    const scoring_t* scoring = aligner->scoring;
    if (!aligner->opts.band || scoring->gap_open > 0 || scoring->gap_extend > 0) return FILL_SKIPPED;

    band_cost_t cost;
    band_cost_init(aligner, table, &cost);
    size_t bw = 0;
    bool have_exact = false;
    score_t exact = 0;
    const bool try_band = band_first_width(aligner, table, &cost, &bw, &have_exact, &exact);

    band_fill_t f = {aligner,
                     table,
                     &cost,
                     min,
                     row0,
                     col0,
                     0,
                     0,
                     {0, 0, 0, false, false},
                     {NULL, NULL, NULL, 0},
                     have_exact,
                     have_exact ? exact : 0,
                     NULL,
                     false,
                     NULL,
                     0,
                     false};
    fill_result_t done = FILL_SKIPPED;
    bool corridor_tried = false;
    int widened = 0; // times this band was widened to get more threads

    // When band_first_width() already guessed a wide band (need >= 2048 on
    // long sequences), skip the doomed narrow first pass and go straight to
    // the certified per-piece corridor.
    const bool try_corridor_first = !have_exact && cost.len_i >= 16384 && cost.len_j >= 16384;
    if (try_corridor_first && try_band) {
        double g_est = 0;
        if (alignment_score_guess(table, scoring, aligner->seq_a, cost.len_i, aligner->seq_b, cost.len_j, &g_est) &&
            g_est > (double)INT_MIN && g_est < (double)INT_MAX) {
            const size_t g_need =
                alignment_band_width(cost.smax, scoring->gap_extend, cost.len_i, cost.len_j, (score_t)g_est);
            if (g_need >= 2048) {
                corridor_tried = true;
                if (band_try_corridor(&f, false, 0) == FILL_DONE) done = FILL_DONE;
            }
        }
    }

    while (try_band && done == FILL_SKIPPED) {
        const band_verdict_t verdict = band_plan(aligner, &cost, &bw, &widened, &f.plan);
        if (verdict == PLAN_WIDEN) continue;
        if (verdict == PLAN_STOP) break;

        atomic_fetch_add(&aln_stat_band_tries, 1);
        f.dlo = MIN2(0, cost.D) - (ptrdiff_t)bw;
        f.dhi = MAX2(0, cost.D) + (ptrdiff_t)bw;
        if (!band_alloc(aligner, &cost, &f.plan, min, col0, f.dlo, f.dhi, &f.bufs)) {
            done = FILL_NOMEM;
            break;
        }
        size_t strips;
        if (!band_fill_strips(&f, &strips)) {
            trace_strips_free(f.bufs.ts);
            f.bufs.ts = NULL;
            done = FILL_NOMEM;
            break;
        }

        score_t best = MAX3(aligner->final_scores[MATCH], aligner->final_scores[GAP_A], aligner->final_scores[GAP_B]);
        size_t need = alignment_band_width(cost.smax, scoring->gap_extend, cost.len_i, cost.len_j, best);
        if (need <= bw) {
            done = FILL_DONE;
            if (f.bufs.ts != NULL) {
                // The last strip's bytes are in trace, for the start of the walk
                trace_strips_t* ts = f.bufs.ts;
                ts->nstrips = strips;
                ts->y0s[strips] = cost.len_j + 1;
                ts->loaded = strips - 1;
                ts->loaded_y = cost.len_j;
                ts->loaded_c0 = ts->c0[strips - 1];
                ts->loaded_x = cost.len_i;
                aligner->trace_strips = ts;
                f.bufs.ts = NULL;
            }
        } else {
            trace_strips_free(f.bufs.ts);
            f.bufs.ts = NULL;
            bw = MAX2(need, 2 * bw);
            f.have_lb = true; // a real alignment's score
            f.lb = best;
            if (!corridor_tried && need >= 1024 && cost.len_i >= 16384 && cost.len_j >= 16384) {
                corridor_tried = true;
                if (band_try_corridor(&f, false, 0) == FILL_DONE) done = FILL_DONE;
            }
        }
    }

    // Try certified per-piece corridor when banding declined or stopped early
    if (done == FILL_SKIPPED && !corridor_tried && cost.len_i >= 16384 && cost.len_j >= 16384) {
        if (band_try_corridor(&f, false, 0) == FILL_DONE) done = FILL_DONE;
    }

    // Full-width checkpointed corridor: when banding declines and the full
    // traceback matrix would exceed band_keep_max(), keep exact 3-state strip
    // boundaries and replay visited strips via Lemma 4(1) instead of
    // allocating mn bytes.
    if (done == FILL_SKIPPED && (double)cost.len_i * (double)cost.len_j > band_keep_max(aligner)) {
        size_t strip = aligner->opts.band_strip_rows;
        if (strip == 0) {
            for (strip = 64; strip * strip < 12 * cost.len_j; strip++) {
            }
        }
        strip = MIN2(strip, cost.len_j);
        if (strip == 0) strip = 1;
        f.plan.strip = strip;
        f.plan.keep = true;
        f.plan.score_only = false;
        f.plan.min_rows = MIN2((size_t)32, strip);
        f.plan.max_strips = cost.len_j / f.plan.min_rows + 2;
        f.dlo = -(ptrdiff_t)cost.len_j;
        f.dhi = (ptrdiff_t)cost.len_i;
        f.have_lb = false;
        f.max_rows_cap = 0;
        if (!band_alloc(aligner, &cost, &f.plan, min, col0, f.dlo, f.dhi, &f.bufs)) {
            done = FILL_NOMEM;
        } else {
            atomic_fetch_add(&aln_stat_band_tries, 1);
            size_t strips;
            if (!band_fill_strips(&f, &strips)) {
                trace_strips_free(f.bufs.ts);
                f.bufs.ts = NULL;
                done = FILL_NOMEM;
            } else {
                done = FILL_DONE;
                if (f.bufs.ts != NULL) {
                    trace_strips_t* ts = f.bufs.ts;
                    ts->nstrips = strips;
                    ts->y0s[strips] = cost.len_j + 1;
                    ts->loaded = strips - 1;
                    ts->loaded_y = cost.len_j;
                    ts->loaded_c0 = ts->c0[strips - 1];
                    ts->loaded_x = cost.len_i;
                    aligner->trace_strips = ts;
                    f.bufs.ts = NULL;
                }
            }
        }
    }

    seeds_free(f.seeds);
    free(f.bufs.top);
    free(f.bufs.lcol);
    aligner->trace_banded = done == FILL_DONE;
    return done;
}

// Shared setup for linear-space corridor score & alignment (used by hirschberg.c)
static aln_status_t corridor_run_linear(const sub_table_t* table, const scoring_t* scoring, const char* a, size_t len_a,
                                        const char* b, size_t len_b, const alignment_options_t* opts, bool score_only,
                                        score_t* score_out, alignment_t* result) {
    alignment_options_t local_opts;
    if (opts != NULL)
        local_opts = *opts;
    else
        alignment_options_default(&local_opts);
    if (local_opts.hb_max_threads > 0) local_opts.max_threads = local_opts.hb_max_threads;
    if (!local_opts.band || !local_opts.striped || len_a < 16384 || len_b < 16384 || scoring->gap_open > 0 ||
        scoring->gap_extend >= 0 || !alignment_striped_applies(&local_opts, scoring, len_a, len_b, true))
        return ALN_ERR_UNSUPPORTED;

    const score_t min = alignment_min_score(scoring, false);
    const long long edge1 = (long long)scoring->gap_open + scoring->gap_extend;
    const long long edgen = (long long)scoring->gap_open + (long long)MAX2(len_a, len_b) * scoring->gap_extend;
    if (MIN2(edge1, edgen) < min || MAX2(edge1, edgen) > INT_MAX) return ALN_ERR_UNSUPPORTED;

    const size_t w = len_a + 1, h = len_b + 1;
    score_t* edges = aln_malloc(3 * (w + h) * sizeof(score_t));
    if (edges == NULL) return ALN_ERR_NOMEM;
    score_t *row0[3], *col0[3];
    for (size_t m = 0; m < 3; m++) {
        row0[m] = edges + m * w;
        col0[m] = edges + 3 * w + m * h;
        row0[m][0] = col0[m][0] = 0;
    }
    for (size_t i = 1; i < w; i++) {
        row0[MATCH][i] = row0[GAP_A][i] = min;
        row0[GAP_B][i] = scoring->gap_open + (int)i * scoring->gap_extend;
    }
    for (size_t i = 1; i < h; i++) {
        col0[MATCH][i] = col0[GAP_B][i] = min;
        col0[GAP_A][i] = scoring->gap_open + (int)i * scoring->gap_extend;
    }

    aligner_t nw;
    memset(&nw, 0, sizeof(nw));
    nw.seq_a = a;
    nw.seq_b = b;
    nw.scoring = scoring;
    nw.score_width = w;
    nw.score_height = h;
    nw.opts = local_opts;
    nw.compact = true;

    band_cost_t cost;
    band_cost_init(&nw, table, &cost);
    band_fill_t f = {
        &nw,   table, &cost, min,   row0, col0, 0,    0, {0, 0, 0, false, score_only}, {NULL, NULL, NULL, 0},
        false, 0,     NULL,  false, NULL, 0,    false};

    // Strictly O(m + n) linear budget for kept checkpoint rows in --linear
    // (64 bytes/base max for ts->rows)
    const size_t max_rows_cap = score_only ? 0 : 16 * (len_a + len_b);
    fill_result_t fr = band_try_corridor(&f, score_only, max_rows_cap);
    free(f.bufs.top);
    free(f.bufs.lcol);
    free(edges);

    if (fr == FILL_NOMEM) {
        aligner_destroy(&nw);
        return ALN_ERR_NOMEM;
    }
    if (fr != FILL_DONE) {
        aligner_destroy(&nw);
        return ALN_ERR_UNSUPPORTED;
    }

    if (score_only) {
        *score_out = MAX3(nw.final_scores[MATCH], nw.final_scores[GAP_A], nw.final_scores[GAP_B]);
        aligner_destroy(&nw);
        return ALN_OK;
    }

    nw.trace_banded = true;
    nw.traced = true;
    if (!alignment_reserve(result, len_a + len_b)) {
        aligner_destroy(&nw);
        return ALN_ERR_NOMEM;
    }
    const int followed = alignment_nw_follow_trace(&nw, result);
    aligner_destroy(&nw);
    if (followed > 0) return ALN_OK;
    if (result->result_a != NULL) result->result_a[0] = '\0';
    if (result->result_b != NULL) result->result_b[0] = '\0';
    result->length = 0;
    result->score = 0;
    result->pos_a = result->pos_b = 0;
    result->len_a = result->len_b = 0;
    return followed < 0 ? ALN_ERR_NOMEM : ALN_ERR_UNSUPPORTED;
}

aln_status_t alignment_corridor_score(const sub_table_t* table, const scoring_t* scoring, const char* a, size_t len_a,
                                      const char* b, size_t len_b, const alignment_options_t* opts,
                                      score_t* score_out) {
    return corridor_run_linear(table, scoring, a, len_a, b, len_b, opts, true, score_out, NULL);
}

aln_status_t alignment_corridor_align_linear(const sub_table_t* table, const scoring_t* scoring, const char* a,
                                             size_t len_a, const char* b, size_t len_b, const alignment_options_t* opts,
                                             alignment_t* result) {
    return corridor_run_linear(table, scoring, a, len_a, b, len_b, opts, false, NULL, result);
}
#else
void trace_strips_free(void* ts_ptr) {
    (void)ts_ptr;
}
bool alignment_trace_load(aligner_t* aligner, size_t x, size_t y) {
    (void)aligner;
    (void)x;
    (void)y;
    return false;
}
bool alignment_trace_load_scored(aligner_t* aligner, size_t x, size_t y, long long target_score) {
    (void)aligner;
    (void)x;
    (void)y;
    (void)target_score;
    return false;
}
aln_status_t alignment_corridor_score(const sub_table_t* table, const scoring_t* scoring, const char* a, size_t len_a,
                                      const char* b, size_t len_b, const alignment_options_t* opts,
                                      score_t* score_out) {
    (void)table;
    (void)scoring;
    (void)a;
    (void)len_a;
    (void)b;
    (void)len_b;
    (void)opts;
    (void)score_out;
    return ALN_ERR_UNSUPPORTED;
}
aln_status_t alignment_corridor_align_linear(const sub_table_t* table, const scoring_t* scoring, const char* a,
                                             size_t len_a, const char* b, size_t len_b, const alignment_options_t* opts,
                                             alignment_t* result) {
    (void)table;
    (void)scoring;
    (void)a;
    (void)len_a;
    (void)b;
    (void)len_b;
    (void)opts;
    (void)result;
    return ALN_ERR_UNSUPPORTED;
}
#endif
