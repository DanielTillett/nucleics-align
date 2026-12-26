/*
 needleman_wunsch.c
 url: https://github.com/DanielTillett/nucleics-align
 original author: Isaac Turner <turner.isaac@gmail.com>
 Copyright (c) 2026, Daniel Tillett
 SPDX-License-Identifier: BSD-3-Clause
 license: BSD 3-Clause, see LICENSE
 date: Nov 2013
 */

#include <stdlib.h>
#include <stdio.h>
#include <string.h>

#include "alignment_macros.h"
#include "alignment_alloc.h"
#include "alignment_cuts.h"
#include "alignment_fill_internal.h"
#include "needleman_wunsch.h"
#include "hirschberg.h"

nw_aligner_t* needleman_wunsch_try_new(void) {
    return aln_calloc(1, sizeof(nw_aligner_t));
}

nw_aligner_t* needleman_wunsch_new(void) {
    nw_aligner_t* nw = needleman_wunsch_try_new();
    if (nw == NULL) {
        fprintf(stderr, "%s:%i: Out of memory\n", __FILE__, __LINE__);
        exit(EXIT_FAILURE);
    }
    return nw;
}

void needleman_wunsch_free(nw_aligner_t* nw) {
    aligner_destroy(nw);
    free(nw);
}

void needleman_wunsch_align(const char* a, const char* b, const scoring_t* scoring, nw_aligner_t* nw,
                            alignment_t* result) {
    needleman_wunsch_align2(a, b, strlen(a), strlen(b), scoring, nw, result);
}

// The alignment with the full matrices (compact: traceback bytes)
static aln_status_t _nw_align(const char* a, const char* b, size_t len_a, size_t len_b, const scoring_t* scoring,
                              nw_aligner_t* nw, alignment_t* result);

// The aligner's settings: its own, or the defaults (into *defaults)
static const alignment_options_t* _nw_opts(const nw_aligner_t* nw, alignment_options_t* defaults) {
    if (nw->options != NULL) return nw->options;
    alignment_options_default(defaults);
    return defaults;
}

// Too big for the matrices (status): align in linear space instead, if the
// options ask (alignment_linear_fallback) and it supports the scoring.
// Returns true if that worked. (In practice that is out of memory:
// alignment_check() refuses a pair whose matrices would not fit in memory
// addresses before any aligner runs, so ALN_ERR_TOO_LONG does not reach
// here)
static bool _nw_linear(const char* a, const char* b, size_t len_a, size_t len_b, const scoring_t* scoring,
                       const nw_aligner_t* nw, alignment_t* result, aln_status_t status) {
    alignment_options_t defaults;
    const alignment_options_t* opts = _nw_opts(nw, &defaults);
    return (status == ALN_ERR_TOO_LONG || status == ALN_ERR_NOMEM) && opts->linear_fallback &&
           hirschberg_align_checked(a, b, len_a, len_b, scoring, opts, result, NULL) == ALN_OK;
}

// By the wavefront algorithm, if the options ask (alignment_wfa_alignment)
// and it applies: the scoring suits it and the pair is similar enough.
// ALN_OK if that worked, ALN_ERR_NOMEM if it ran out of memory (the
// matrices need more, so there is no point trying them), otherwise
// ALN_ERR_UNSUPPORTED: the other aligners align it
static aln_status_t _nw_wfa(const char* a, const char* b, size_t len_a, size_t len_b, const scoring_t* scoring,
                            const nw_aligner_t* nw, alignment_t* result) {
    alignment_options_t defaults;
    const alignment_options_t* opts = _nw_opts(nw, &defaults);
    if (!opts->wfa_align) return ALN_ERR_UNSUPPORTED;
    // (alignment_check() has made sure the scoring has every pair)
    sub_table_t table;
    if (!sub_table_build(&table, scoring, a, len_a, b, len_b)) return ALN_ERR_NOMEM;
    const size_t budget = opts->wfa_budget != 0 ? opts->wfa_budget : alignment_wfa_default_budget(len_a, len_b);
    aln_status_t status = alignment_wfa_align(&table, scoring, a, len_a, b, len_b, budget, result);
    sub_table_free(&table);
    return status == ALN_OK || status == ALN_ERR_NOMEM ? status : ALN_ERR_UNSUPPORTED;
}

// A long pair (the longer sequence at least alignment_linear_above
// letters): align in linear space, if the options ask and it supports the
// scoring. ALN_OK if that worked, ALN_ERR_NOMEM if it ran out of memory,
// otherwise ALN_ERR_UNSUPPORTED: the matrices align it
static aln_status_t _nw_long(const char* a, const char* b, size_t len_a, size_t len_b, const scoring_t* scoring,
                             const nw_aligner_t* nw, alignment_t* result) {
    alignment_options_t defaults;
    const alignment_options_t* opts = _nw_opts(nw, &defaults);
    if (opts->linear_above == 0 || MAX2(len_a, len_b) < opts->linear_above) return ALN_ERR_UNSUPPORTED;
    aln_status_t status = hirschberg_align_checked(a, b, len_a, len_b, scoring, opts, result, NULL);
    return status == ALN_OK || status == ALN_ERR_NOMEM ? status : ALN_ERR_UNSUPPORTED;
}

// Exact canonical Gotoh alignment for tiny cut segments (da, db <= 64) using
// the caller's already-built sub_table_t, avoiding per-segment alignment_check()
// and sub_table_build() overhead. Uses identical tie-breaking to _nw_align().
static bool _nw_small_canonical(const sub_table_t* table, const scoring_t* scoring, const char* a, size_t da,
                                const char* b, size_t db, char* out_a, char* out_b, size_t* out_len,
                                score_t* out_score) {
    if (da == 0 || db == 0 || da > 64 || db > 64) return false;
    const score_t min = alignment_min_score(scoring, false);
    const long long max_edge = (long long)scoring->gap_open + (long long)MAX2(da, db) * (long long)scoring->gap_extend;
    if (max_edge <= (long long)min) return false;
    const score_t open = scoring->gap_open + scoring->gap_extend;
    const score_t ext = scoring->gap_extend;
    const size_t tn = table->n;

    score_t prevM[65], prevA[65], prevB[65];
    score_t curM[65], curA[65], curB[65];
    uint8_t trace[65 * 65];

    prevM[0] = prevA[0] = prevB[0] = 0;
    for (size_t x = 1; x <= da; x++) {
        prevM[x] = prevA[x] = min;
        prevB[x] = scoring->gap_open + (score_t)x * ext;
    }

    for (size_t y = 1; y <= db; y++) {
        const int* sub_row = table->scores + table->code[(unsigned char)b[y - 1]] * tn;
        curM[0] = curB[0] = min;
        curA[0] = scoring->gap_open + (score_t)y * ext;
        uint8_t* trow = trace + y * 65;

        for (size_t x = 1; x <= da; x++) {
            const int sub = sub_row[table->code[(unsigned char)a[x - 1]]];
            const score_t dm = prevM[x - 1], da_ = prevA[x - 1], db_ = prevB[x - 1];
            const score_t um = prevM[x], ua = prevA[x], ub = prevB[x];
            const score_t lm = curM[x - 1], la = curA[x - 1], lb = curB[x - 1];

            const score_t cM = MAX2(MAX3(dm, da_, db_) + sub, min);
            const score_t cA = MAX2(MAX2(MAX2(um, ub) + open, ua + ext), min);
            const score_t cB = MAX2(MAX2(MAX2(lm, la) + open, lb + ext), min);
            curM[x] = cM;
            curA[x] = cA;
            curB[x] = cB;

            uint8_t tm = (da_ + sub == cM)   ? GAP_A
                         : (db_ + sub == cM) ? GAP_B
                         : (dm + sub == cM)  ? MATCH
                                             : ALN_TRACE_NONE;
            uint8_t ta = (ua + ext == cA)    ? GAP_A
                         : (ub + open == cA) ? GAP_B
                         : (um + open == cA) ? MATCH
                                             : ALN_TRACE_NONE;
            uint8_t tb = (la + open == cB)   ? GAP_A
                         : (lb + ext == cB)  ? GAP_B
                         : (lm + open == cB) ? MATCH
                                             : ALN_TRACE_NONE;
            trow[x] = (uint8_t)(tm | (ta << 2) | (tb << 4));
        }
        memcpy(prevM, curM, (da + 1) * sizeof(score_t));
        memcpy(prevA, curA, (da + 1) * sizeof(score_t));
        memcpy(prevB, curB, (da + 1) * sizeof(score_t));
    }

    enum Matrix cur = MATCH;
    score_t best = prevM[da];
    if (prevB[da] >= best) {
        cur = GAP_B;
        best = prevB[da];
    }
    if (prevA[da] >= best) {
        cur = GAP_A;
        best = prevA[da];
    }

    char tmp_a[128], tmp_b[128];
    size_t n = 0, x = da, y = db;
    while (x > 0 && y > 0) {
        tmp_a[n] = (cur == GAP_A) ? '-' : a[x - 1];
        tmp_b[n] = (cur == GAP_B) ? '-' : b[y - 1];
        n++;
        uint8_t code = (uint8_t)((trace[y * 65 + x] >> (2 * (int)cur)) & 3);
        if (code == ALN_TRACE_NONE) return false;
        if (cur != GAP_A) x--;
        if (cur != GAP_B) y--;
        cur = (enum Matrix)code;
    }
    while (y > 0) {
        if (n >= sizeof(tmp_a)) return false;
        tmp_a[n] = '-';
        tmp_b[n] = b[y - 1];
        n++;
        y--;
    }
    while (x > 0) {
        if (n >= sizeof(tmp_a)) return false;
        tmp_a[n] = a[x - 1];
        tmp_b[n] = '-';
        n++;
        x--;
    }

    for (size_t i = 0; i < n; i++) {
        out_a[i] = tmp_a[n - 1 - i];
        out_b[i] = tmp_b[n - 1 - i];
    }
    *out_len = n;
    *out_score = best;
    return true;
}

// Certified interior waypoint cut decomposition (alignment_cuts.c):
// splits long global alignments at exact certified K-mer midpoints into
// independent subproblems, turning O(d * L^2) long-read work into near-linear
// time. Uses strict certification for AUTO (preserving canonical DP traceback)
// and non-strict certification for WFA mode.
static aln_status_t _nw_cuts(const char* a, const char* b, size_t len_a, size_t len_b, const scoring_t* scoring,
                             nw_aligner_t* nw, alignment_t* result) {
    alignment_options_t defaults;
    const alignment_options_t* opts = _nw_opts(nw, &defaults);
    if (!nw->compact || !opts->cuts) return ALN_ERR_UNSUPPORTED;
    // Preserve explicit user WFA budgets as a strict whole-pair budget
    if (opts->wfa_align && opts->wfa_budget > 0) return ALN_ERR_UNSUPPORTED;

    sub_table_t table;
    if (!sub_table_build(&table, scoring, a, len_a, b, len_b)) return ALN_ERR_NOMEM;

    const bool strict = !opts->wfa_align;
    aln_cut_t* cuts = NULL;
    size_t ncuts = 0;
    if (!alignment_find_cuts(&table, scoring, a, len_a, b, len_b, strict, 0, &cuts, &ncuts)) {
        sub_table_free(&table);
        return ALN_ERR_UNSUPPORTED;
    }

    // Reserve output buffer for full alignment (at most len_a + len_b columns)
    if (len_a > SIZE_MAX - len_b || !alignment_reserve(result, len_a + len_b)) {
        free(cuts);
        sub_table_free(&table);
        return ALN_ERR_NOMEM;
    }

    alignment_t* seg_res = alignment_try_create(256);
    if (seg_res == NULL) {
        free(cuts);
        sub_table_free(&table);
        return ALN_ERR_NOMEM;
    }

    alignment_options_t seg_opts = *opts;
    seg_opts.cuts = false; // prevent recursive cut discovery
    const alignment_options_t* saved_opts = nw->options;
    // The original options are restored before leaving this function.
    // cppcheck-suppress autoVariables
    nw->options = &seg_opts;

    size_t out_pos = 0;
    long long total_score = 0;
    aln_status_t status = ALN_OK;
    const size_t tn = table.n;

    for (size_t t = 0; t + 1 < ncuts; t++) {
        const size_t a0 = cuts[t].a, a1 = cuts[t + 1].a;
        const size_t b0 = cuts[t].b, b1 = cuts[t + 1].b;
        const size_t da = a1 - a0, db = b1 - b0;

        // Fast path: equal-length segment where every aligned pair is an exact match
        if (da == db) {
            bool all_match = true;
            long long seg_sc = 0;
            for (size_t k = 0; k < da; k++) {
                const size_t ca = table.code[(unsigned char)a[a0 + k]];
                const size_t cb = table.code[(unsigned char)b[b0 + k]];
                if (!table.is_match[cb * tn + ca]) {
                    all_match = false;
                    break;
                }
                seg_sc += table.scores[cb * tn + ca];
            }
            if (all_match) {
                memcpy(result->result_a + out_pos, a + a0, da);
                memcpy(result->result_b + out_pos, b + b0, da);
                out_pos += da;
                total_score += seg_sc;
                continue;
            }
        }

        // Fast path 2: tiny non-exact segment solved directly in stack Gotoh
        if (da <= 64 && db <= 64 && da > 0 && db > 0 && out_pos + da + db <= len_a + len_b) {
            size_t slen = 0;
            score_t ssc = 0;
            if (_nw_small_canonical(&table, scoring, a + a0, da, b + b0, db, result->result_a + out_pos,
                                    result->result_b + out_pos, &slen, &ssc)) {
                out_pos += slen;
                total_score += ssc;
                continue;
            }
        }

        aln_status_t sst = ALN_ERR_UNSUPPORTED;
        if (seg_opts.wfa_align) sst = _nw_wfa(a + a0, b + b0, da, db, scoring, nw, seg_res);
        if (sst == ALN_ERR_UNSUPPORTED && seg_opts.linear_above != 0 && MAX2(len_a, len_b) >= seg_opts.linear_above) {
            aln_status_t lst = hirschberg_align_checked(a + a0, b + b0, da, db, scoring, &seg_opts, seg_res, NULL);
            if (lst == ALN_OK || lst == ALN_ERR_NOMEM) sst = lst;
        }
        if (sst == ALN_ERR_UNSUPPORTED) {
            sst = _nw_align(a + a0, b + b0, da, db, scoring, nw, seg_res);
            if (_nw_linear(a + a0, b + b0, da, db, scoring, nw, seg_res, sst)) sst = ALN_OK;
        }
        if (sst != ALN_OK) {
            status = sst;
            break;
        }
        if (out_pos + seg_res->length > len_a + len_b) {
            status = ALN_ERR_UNSUPPORTED;
            break;
        }
        memcpy(result->result_a + out_pos, seg_res->result_a, seg_res->length);
        memcpy(result->result_b + out_pos, seg_res->result_b, seg_res->length);
        out_pos += seg_res->length;
        total_score += seg_res->score;
    }

    nw->options = saved_opts;
    alignment_free(seg_res);
    free(cuts);
    sub_table_free(&table);

    if (status == ALN_OK) {
        if (total_score < INT_MIN || total_score > INT_MAX) {
            status = ALN_ERR_OVERFLOW;
        } else {
            result->result_a[out_pos] = '\0';
            result->result_b[out_pos] = '\0';
            result->length = out_pos;
            result->score = (score_t)total_score;
            result->pos_a = result->pos_b = 0;
            result->len_a = len_a;
            result->len_b = len_b;
        }
    }
    if (status != ALN_OK) {
        if (result->result_a != NULL) result->result_a[0] = '\0';
        if (result->result_b != NULL) result->result_b[0] = '\0';
        result->length = 0;
        result->score = 0;
        result->pos_a = result->pos_b = 0;
        result->len_a = result->len_b = 0;
    }
    return status;
}

// The fast paths that go before the matrices, for input that has passed
// alignment_check(): ALN_OK or ALN_ERR_NOMEM settle it,
// ALN_ERR_UNSUPPORTED leaves it to the matrices
static aln_status_t _nw_fast_paths(const char* a, const char* b, size_t len_a, size_t len_b, const scoring_t* scoring,
                                   nw_aligner_t* nw, alignment_t* result) {
    alignment_options_t defaults;
    const alignment_options_t* opts = _nw_opts(nw, &defaults);
    // Respect linear_above before compact DP cuts when not in WFA mode
    if (!opts->wfa_align && opts->linear_above != 0 && MAX2(len_a, len_b) >= opts->linear_above) {
        aln_status_t st = _nw_long(a, b, len_a, len_b, scoring, nw, result);
        if (st != ALN_ERR_UNSUPPORTED) return st;
    }
    aln_status_t status = _nw_cuts(a, b, len_a, len_b, scoring, nw, result);
    if (status == ALN_ERR_UNSUPPORTED) status = _nw_wfa(a, b, len_a, len_b, scoring, nw, result);
    if (status == ALN_ERR_UNSUPPORTED) status = _nw_long(a, b, len_a, len_b, scoring, nw, result);
    return status;
}

// Gaps before the first aligned pair, then shift the alignment (written
// backwards from next_char) to the start of the buffers. (With two empty
// sequences longest_alignment is 0 and next_char has wrapped to SIZE_MAX:
// first_char = next_char + 1 wraps back to 0, and the alignment is empty)
static void _nw_finish(const nw_aligner_t* nw, alignment_t* result, size_t score_x, size_t score_y, size_t next_char,
                       size_t longest_alignment) {
    char *alignment_a = result->result_a, *alignment_b = result->result_b;

    // Gap in A
    while (score_y > 0) {
        alignment_a[next_char] = '-';
        alignment_b[next_char] = nw->seq_b[score_y - 1];
        next_char--;
        score_y--;
    }

    // Gap in B
    while (score_x > 0) {
        alignment_a[next_char] = nw->seq_a[score_x - 1];
        alignment_b[next_char] = '-';
        next_char--;
        score_x--;
    }

    // Shift alignment strings back into 0th position in char arrays
    size_t first_char = next_char + 1;
    size_t alignment_len = longest_alignment - first_char;

    // Use memmove
    memmove(alignment_a, alignment_a + first_char, alignment_len);
    memmove(alignment_b, alignment_b + first_char, alignment_len);

    alignment_a[alignment_len] = '\0';
    alignment_b[alignment_len] = '\0';

    result->length = alignment_len;
    // A global alignment covers both sequences (a result reused from
    // Smith-Waterman would otherwise keep its hit's positions)
    result->pos_a = result->pos_b = 0;
    result->len_a = nw->score_width - 1;
    result->len_b = nw->score_height - 1;
}

// The traceback from the traceback bytes of a compact fill. Returns 1, or
// 0 if a step has no predecessor (the caller then fills the matrices, to
// report it), or -1 if out of memory (filling a band's strip again, see
// alignment_trace_load())
int alignment_nw_follow_trace(nw_aligner_t* nw, alignment_t* result) {
    const size_t w = nw->score_width;
    size_t longest_alignment = w - 1 + nw->score_height - 1;
    size_t next_char = longest_alignment - 1;

    enum Matrix curr_matrix = MATCH;
    score_t curr_score = nw->final_scores[MATCH];
    if (nw->final_scores[GAP_B] >= curr_score) {
        curr_matrix = GAP_B;
        curr_score = nw->final_scores[GAP_B];
    }
    if (nw->final_scores[GAP_A] >= curr_score) {
        curr_matrix = GAP_A;
        curr_score = nw->final_scores[GAP_A];
    }
    result->score = curr_score;

    const bool track_score = nw->trace_strips != NULL;
    const scoring_t* scoring = nw->scoring;
    const score_t open = scoring->gap_open + scoring->gap_extend;
    const score_t ext = scoring->gap_extend;
    long long rem_score = curr_score;

    size_t score_x = w - 1, score_y = nw->score_height - 1;
    for (; score_x > 0 && score_y > 0; next_char--) {
        result->result_a[next_char] = curr_matrix == GAP_A ? '-' : nw->seq_a[score_x - 1];
        result->result_b[next_char] = curr_matrix == GAP_B ? '-' : nw->seq_b[score_y - 1];

        if (track_score && !alignment_trace_load_scored(nw, score_x, score_y, rem_score)) return -1;
        int next = alignment_trace_next(nw, alignment_trace_index(nw, score_x, score_y), curr_matrix);
        if (next == ALN_TRACE_NONE) return 0;
        if (track_score) {
            if (curr_matrix == MATCH) {
                int sub;
                bool is_match;
                scoring_lookup(scoring, nw->seq_a[score_x - 1], nw->seq_b[score_y - 1], &sub, &is_match);
                rem_score -= sub;
            } else {
                rem_score -= (next == (int)curr_matrix ? ext : open);
            }
        }
        if (curr_matrix != GAP_A) score_x--;
        if (curr_matrix != GAP_B) score_y--;
        // The fourth two-bit value (ALN_TRACE_NONE) was rejected above.
        // NOLINTNEXTLINE(clang-analyzer-optin.core.EnumCastOutOfRange)
        curr_matrix = (enum Matrix)next;
    }

    _nw_finish(nw, result, score_x, score_y, next_char, longest_alignment);
    return 1;
}

aln_status_t needleman_wunsch_align_checked(const char* a, const char* b, size_t len_a, size_t len_b,
                                            const scoring_t* scoring, nw_aligner_t* nw, alignment_t* result,
                                            aln_error_t* err) {
    aln_status_t status = alignment_check(scoring, a, len_a, b, len_b, false, err);
    if (status == ALN_OK) {
        status = _nw_fast_paths(a, b, len_a, len_b, scoring, nw, result);
        if (status == ALN_ERR_UNSUPPORTED) {
            status = _nw_align(a, b, len_a, len_b, scoring, nw, result);
            if (_nw_linear(a, b, len_a, len_b, scoring, nw, result, status)) status = ALN_OK;
        }
    }
    if (status != ALN_OK && result != NULL) {
        if (result->result_a != NULL) result->result_a[0] = '\0';
        if (result->result_b != NULL) result->result_b[0] = '\0';
        result->length = 0;
        result->score = 0;
        result->pos_a = result->pos_b = 0;
        result->len_a = result->len_b = 0;
    }
    if (err != NULL) err->status = status;
    return status;
}

// needleman_wunsch_align_checked(), printing the error and exiting instead
// of returning it
void needleman_wunsch_align2(const char* a, const char* b, size_t len_a, size_t len_b, const scoring_t* scoring,
                             nw_aligner_t* nw, alignment_t* result) {
    aln_error_t e = {ALN_OK, 0, 0};
    if (needleman_wunsch_align_checked(a, b, len_a, len_b, scoring, nw, result, &e) != ALN_OK) {
        alignment_fprint_error(stderr, &e);
        exit(EXIT_FAILURE);
    }
}

// Returns ALN_ERR_TOO_LONG or ALN_ERR_OVERFLOW (see aligner_align()), or
// ALN_ERR_NOMEM with no alignment in result
static aln_status_t _nw_align(const char* a, const char* b, size_t len_a, size_t len_b, const scoring_t* scoring,
                              nw_aligner_t* nw, alignment_t* result) {
    aln_status_t status;
#ifdef NUCLEICS_ALIGN_VERBOSE
    // The diagnostics below need the score matrices
    bool compact = nw->compact;
    nw->compact = false;
    status = aligner_align_checked(nw, a, b, len_a, len_b, scoring, 0);
    nw->compact = compact;
#else
    status = aligner_align_checked(nw, a, b, len_a, len_b, scoring, 0);
#endif
    if (status != ALN_OK) return status;

    // note: longest_alignment = strlen(seq_a) + strlen(seq_b)
    size_t longest_alignment = nw->score_width - 1 + nw->score_height - 1;
    if (!alignment_reserve(result, longest_alignment)) return ALN_ERR_NOMEM;

    if (nw->traced) {
        const int followed = alignment_nw_follow_trace(nw, result);
        if (followed > 0) return ALN_OK;
        if (followed < 0) return ALN_ERR_NOMEM;
        // Fill the matrices, so the traceback below reports the failed step
        nw->compact = false;
        status = aligner_align_checked(nw, a, b, len_a, len_b, scoring, 0);
        nw->compact = true;
        if (status != ALN_OK) return status;
    }

    // work backwards re-tracing optimal alignment, then shift sequences into place

    // Position of next alignment character in buffer (working backwards)
    size_t next_char = longest_alignment - 1;

    size_t arr_size = nw->score_width * nw->score_height;

    // Get max score (and therefore current matrix)
    enum Matrix curr_matrix = MATCH;
    score_t curr_score = nw->match_scores[arr_size - 1];

    if (nw->gap_b_scores[arr_size - 1] >= curr_score) {
        curr_matrix = GAP_B;
        curr_score = nw->gap_b_scores[arr_size - 1];
    }

    if (nw->gap_a_scores[arr_size - 1] >= curr_score) {
        curr_matrix = GAP_A;
        curr_score = nw->gap_a_scores[arr_size - 1];
    }

#ifdef NUCLEICS_ALIGN_VERBOSE
    alignment_print_matrices(nw);
#endif

    result->score = curr_score;
    char *alignment_a = result->result_a, *alignment_b = result->result_b;

    // coords in score matrices
    size_t score_x = nw->score_width - 1, score_y = nw->score_height - 1;
    size_t arr_index = arr_size - 1;

    for (; score_x > 0 && score_y > 0; next_char--) {
#ifdef NUCLEICS_ALIGN_VERBOSE
        printf("matrix: %s (%zu,%zu) score: %i\n", MATRIX_NAME(curr_matrix), score_x - 1, score_y - 1, curr_score);
#endif

        switch (curr_matrix) {
        case MATCH:
            alignment_a[next_char] = nw->seq_a[score_x - 1];
            alignment_b[next_char] = nw->seq_b[score_y - 1];
            break;

        case GAP_A:
            alignment_a[next_char] = '-';
            alignment_b[next_char] = nw->seq_b[score_y - 1];
            break;

        case GAP_B:
            alignment_a[next_char] = nw->seq_a[score_x - 1];
            alignment_b[next_char] = '-';
            break;

        default:
            fprintf(stderr, "Program error: invalid matrix number\n");
            fprintf(stderr, "Please submit a bug report to: https://github.com/DanielTillett/nucleics-align/issues\n");
            exit(EXIT_FAILURE);
        }

        alignment_reverse_move(&curr_matrix, &curr_score, &score_x, &score_y, &arr_index, nw);
    }

    _nw_finish(nw, result, score_x, score_y, next_char, longest_alignment);
    return ALN_OK;
}
