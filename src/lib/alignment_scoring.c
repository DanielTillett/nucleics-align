/*
 alignment_scoring.c
 url: https://github.com/DanielTillett/nucleics-align
 original author: Isaac Turner <turner.isaac@gmail.com>
 Copyright (c) 2026, Daniel Tillett
 SPDX-License-Identifier: BSD-3-Clause
 license: BSD 3-Clause, see LICENSE
 date: Nov 2013
 */

// Turn on debugging output by defining NUCLEICS_ALIGN_VERBOSE
// #define NUCLEICS_ALIGN_VERBOSE

// strcasecmp() is POSIX: a strict C11 build (-std=c11) on a libc that
// keeps to the standard hides it without this
#ifndef _POSIX_C_SOURCE
#define _POSIX_C_SOURCE 200809L
#endif

#include <stdlib.h>
#include <stdio.h>
#include <limits.h>  // INT_MAX
#include <string.h>  // memset
#include <strings.h> // strcasecmp
#include <ctype.h>   // tolower

#include "alignment_scoring.h"
#include "alignment_macros.h"

void scoring_init(scoring_t* scoring, int match, int mismatch, int gap_open, int gap_extend, bool no_start_gap_penalty,
                  bool no_end_gap_penalty, bool no_gaps_in_a, bool no_gaps_in_b, bool no_mismatches,
                  bool case_sensitive) {
    // Gap of length 1 has penalty (gap_open+gap_extend)
    // of length N: (gap_open + gap_extend*N)
    scoring->gap_open = gap_open;
    scoring->gap_extend = gap_extend;

    scoring->no_start_gap_penalty = no_start_gap_penalty;
    scoring->no_end_gap_penalty = no_end_gap_penalty;

    scoring->no_gaps_in_a = no_gaps_in_a;
    scoring->no_gaps_in_b = no_gaps_in_b;
    scoring->no_mismatches = no_mismatches;
    scoring->no_gaps_in_longest = false;

    scoring->use_match_mismatch = 1;
    scoring->match = match;
    scoring->mismatch = mismatch;

    scoring->case_sensitive = case_sensitive;

    memset(scoring->wildcards, 0, sizeof(scoring->wildcards));
    memset(scoring->swap_set, 0, sizeof(scoring->swap_set));

    scoring_update_penalty_range(scoring);
}

void scoring_update_penalty_range(scoring_t* scoring) {
    // Gaps are always included: even with no_gaps_in_a/b set, gaps are
    // permitted at the ends of an alignment
    int lo = MIN2(scoring->gap_open + scoring->gap_extend, scoring->gap_extend);
    int hi = MAX2(scoring->gap_open + scoring->gap_extend, scoring->gap_extend);
    if (scoring->use_match_mismatch) {
        lo = MIN3(lo, scoring->match, scoring->mismatch);
        hi = MAX3(hi, scoring->match, scoring->mismatch);
    }
    size_t a, b;
    for (a = 0; a < 256; a++) {
        if (get_wildcard_bit(scoring, (char)a)) {
            lo = MIN2(lo, scoring->wildscores[a]);
            hi = MAX2(hi, scoring->wildscores[a]);
        }
        for (b = 0; b < 256; b++) {
            if (get_swap_bit(scoring, (char)a, (char)b)) {
                lo = MIN2(lo, scoring->swap_scores[a][b]);
                hi = MAX2(hi, scoring->swap_scores[a][b]);
            }
        }
    }
    scoring->min_penalty = lo;
    scoring->max_penalty = hi;
}

void scoring_add_wildcard(scoring_t* scoring, char c, int score) {
    if (!scoring->case_sensitive) c = (char)tolower((unsigned char)c);
    set_wildcard_bit(scoring, c);
    scoring->wildscores[(unsigned char)c] = score;
    scoring->min_penalty = MIN2(scoring->min_penalty, score);
    scoring->max_penalty = MAX2(scoring->max_penalty, score);
}

// Pairs and wildcards set while case insensitive were stored in lower case:
// give every mix of cases the same scores, so text in either case scores as
// before, apart from a character against the other case of itself
void scoring_make_case_sensitive(scoring_t* scoring) {
    if (scoring->case_sensitive) return;
    scoring->case_sensitive = true;
    int a, b, i, j;
    for (a = 0; a < 256; a++) {
        if (get_wildcard_bit(scoring, a) && toupper(a) != a && !get_wildcard_bit(scoring, toupper(a)))
            scoring_add_wildcard(scoring, (char)toupper(a), scoring->wildscores[a]);
        // Pairs added hold an upper-case character in place of a lower-case one
        // the loop has passed, so none is copied again
        for (b = 0; b < 256; b++) {
            if (!get_swap_bit(scoring, a, b) || (!islower(a) && !islower(b))) continue;
            const int ca[2] = {a, toupper(a)}, cb[2] = {b, toupper(b)};
            for (i = 0; i < 2; i++) {
                for (j = 0; j < 2; j++) {
                    // Not a character against the other case of itself
                    if ((i != j && a == b) || get_swap_bit(scoring, ca[i], cb[j])) continue;
                    scoring_add_mutation(scoring, (char)ca[i], (char)cb[j], scoring->swap_scores[a][b]);
                }
            }
        }
    }
}

void scoring_add_mutation(scoring_t* scoring, char a, char b, int score) {
    if (!scoring->case_sensitive) {
        a = (char)tolower((unsigned char)a);
        b = (char)tolower((unsigned char)b);
    }
    scoring->swap_scores[(unsigned char)a][(unsigned char)b] = score;
    set_swap_bit(scoring, a, b);
    scoring->min_penalty = MIN2(scoring->min_penalty, score);
    scoring->max_penalty = MAX2(scoring->max_penalty, score);
}

// The scores of every pair of the letters in str, from a square matrix
// (used by the built-in scoring systems below)
static void scoring_add_mutations(scoring_t* scoring, const char* str, const int* scores, char use_match_mismatch) {
    size_t i, j, len = strlen(str);
    char a, b;
    int score;

    for (i = 0; i < len; i++) {
        a = scoring->case_sensitive ? str[i] : (char)tolower((unsigned char)str[i]);

        for (j = 0; j < len; j++) {
            b = scoring->case_sensitive ? str[j] : (char)tolower((unsigned char)str[j]);
            score = ARR_LOOKUP(scores, len, i, j);

            scoring_add_mutation(scoring, a, b, score);
        }
    }

    scoring->use_match_mismatch = use_match_mismatch;
}

// a, b must be lowercase if !scoring->case_sensitive
static char _scoring_check_wildcards(const scoring_t* scoring, char a, char b, int* score) {
    // Either character a wildcard: its score, the lower where both are
    const bool wild_a = get_wildcard_bit(scoring, a), wild_b = get_wildcard_bit(scoring, b);
    if (wild_a && wild_b)
        *score = MIN2(scoring->wildscores[(unsigned char)a], scoring->wildscores[(unsigned char)b]);
    else if (wild_a)
        *score = scoring->wildscores[(unsigned char)a];
    else if (wild_b)
        *score = scoring->wildscores[(unsigned char)b];
    else {
        *score = 0;
        return 0;
    }
    return 1;
}

// Considered match if lc(a)==lc(b) or if a or b are wildcards
// Sets score and is_match, or returns false where the scoring has no
// score for the pair (score and is_match may then be changed). Inlined
// into both entry points below: scoring_lookup() is called per letter in
// places (hirschberg.c), where a further call costs
static inline bool lookup_pair(const scoring_t* scoring, char a, char b, int* score, bool* is_match) {
    if (!scoring->case_sensitive) {
        a = (char)tolower((unsigned char)a);
        b = (char)tolower((unsigned char)b);
    }

    *is_match = (a == b);

    if (scoring->no_mismatches && !*is_match) {
        // Check wildcards
        *is_match = _scoring_check_wildcards(scoring, a, b, score);
        return true;
    }

    // Look up in table
    if (get_swap_bit(scoring, a, b)) {
        *score = scoring->swap_scores[(unsigned char)a][(unsigned char)b];
        return true;
    }

    // Check wildcards: two of them score the lower of their scores, e.g.
    // with '--wildcard X 2 --wildcard Y 3' X against Y scores 2
    if (_scoring_check_wildcards(scoring, a, b, score)) {
        *is_match = 1;
        return true;
    }

    // Use match/mismatch
    if (scoring->use_match_mismatch) {
        *score = (*is_match ? scoring->match : scoring->mismatch);
        return true;
    }

    return false;
}

// Sets nothing unless the pair has a score
bool scoring_try_lookup(const scoring_t* scoring, char a, char b, int* score, bool* is_match) {
    int s;
    bool m;
    if (!lookup_pair(scoring, a, b, &s, &m)) return false;
    *score = s;
    *is_match = m;
    return true;
}

// As scoring_try_lookup(), but exits on a pair with no score
void scoring_lookup(const scoring_t* scoring, char a, char b, int* score, bool* is_match) {
    if (lookup_pair(scoring, a, b, score, is_match)) return;
    if (!scoring->case_sensitive) {
        a = (char)tolower((unsigned char)a);
        b = (char)tolower((unsigned char)b);
    }
    fprintf(stderr,
            "Error: Unknown character pair (%c,%c) and "
            "match/mismatch have not been set\n",
            a, b);
    exit(EXIT_FAILURE);
}

// The same checks as scoring_lookup(), in the same order
bool scoring_has_pair(const scoring_t* scoring, char a, char b) {
    if (!scoring->case_sensitive) {
        a = (char)tolower((unsigned char)a);
        b = (char)tolower((unsigned char)b);
    }

    if (scoring->no_mismatches && a != b) return true;

    return get_swap_bit(scoring, a, b) || get_wildcard_bit(scoring, a) || get_wildcard_bit(scoring, b) ||
           scoring->use_match_mismatch;
}

//
// Some scoring systems
//

static const char amino_acids[] = "ARNDCQEGHILKMFPSTWYVBZX*";

static const int pam30[576] = {
    6,   -7,  -4,  -3,  -6,  -4,  -2,  -2,  -7,  -5,  -6,  -7,  -5,  -8,  -2,  0,   -1,  -13, -8,  -2,  -3,  -3,  -3,
    -17, -7,  8,   -6,  -10, -8,  -2,  -9,  -9,  -2,  -5,  -8,  0,   -4,  -9,  -4,  -3,  -6,  -2,  -10, -8,  -7,  -4,
    -6,  -17, -4,  -6,  8,   2,   -11, -3,  -2,  -3,  0,   -5,  -7,  -1,  -9,  -9,  -6,  0,   -2,  -8,  -4,  -8,  6,
    -3,  -3,  -17, -3,  -10, 2,   8,   -14, -2,  2,   -3,  -4,  -7,  -12, -4,  -11, -15, -8,  -4,  -5,  -15, -11, -8,
    6,   1,   -5,  -17, -6,  -8,  -11, -14, 10,  -14, -14, -9,  -7,  -6,  -15, -14, -13, -13, -8,  -3,  -8,  -15, -4,
    -6,  -12, -14, -9,  -17, -4,  -2,  -3,  -2,  -14, 8,   1,   -7,  1,   -8,  -5,  -3,  -4,  -13, -3,  -5,  -5,  -13,
    -12, -7,  -3,  6,   -5,  -17, -2,  -9,  -2,  2,   -14, 1,   8,   -4,  -5,  -5,  -9,  -4,  -7,  -14, -5,  -4,  -6,
    -17, -8,  -6,  1,   6,   -5,  -17, -2,  -9,  -3,  -3,  -9,  -7,  -4,  6,   -9,  -11, -10, -7,  -8,  -9,  -6,  -2,
    -6,  -15, -14, -5,  -3,  -5,  -5,  -17, -7,  -2,  0,   -4,  -7,  1,   -5,  -9,  9,   -9,  -6,  -6,  -10, -6,  -4,
    -6,  -7,  -7,  -3,  -6,  -1,  -1,  -5,  -17, -5,  -5,  -5,  -7,  -6,  -8,  -5,  -11, -9,  8,   -1,  -6,  -1,  -2,
    -8,  -7,  -2,  -14, -6,  2,   -6,  -6,  -5,  -17, -6,  -8,  -7,  -12, -15, -5,  -9,  -10, -6,  -1,  7,   -8,  1,
    -3,  -7,  -8,  -7,  -6,  -7,  -2,  -9,  -7,  -6,  -17, -7,  0,   -1,  -4,  -14, -3,  -4,  -7,  -6,  -6,  -8,  7,
    -2,  -14, -6,  -4,  -3,  -12, -9,  -9,  -2,  -4,  -5,  -17, -5,  -4,  -9,  -11, -13, -4,  -7,  -8,  -10, -1,  1,
    -2,  11,  -4,  -8,  -5,  -4,  -13, -11, -1,  -10, -5,  -5,  -17, -8,  -9,  -9,  -15, -13, -13, -14, -9,  -6,  -2,
    -3,  -14, -4,  9,   -10, -6,  -9,  -4,  2,   -8,  -10, -13, -8,  -17, -2,  -4,  -6,  -8,  -8,  -3,  -5,  -6,  -4,
    -8,  -7,  -6,  -8,  -10, 8,   -2,  -4,  -14, -13, -6,  -7,  -4,  -5,  -17, 0,   -3,  0,   -4,  -3,  -5,  -4,  -2,
    -6,  -7,  -8,  -4,  -5,  -6,  -2,  6,   0,   -5,  -7,  -6,  -1,  -5,  -3,  -17, -1,  -6,  -2,  -5,  -8,  -5,  -6,
    -6,  -7,  -2,  -7,  -3,  -4,  -9,  -4,  0,   7,   -13, -6,  -3,  -3,  -6,  -4,  -17, -13, -2,  -8,  -15, -15, -13,
    -17, -15, -7,  -14, -6,  -12, -13, -4,  -14, -5,  -13, 13,  -5,  -15, -10, -14, -11, -17, -8,  -10, -4,  -11, -4,
    -12, -8,  -14, -3,  -6,  -7,  -9,  -11, 2,   -13, -7,  -6,  -5,  10,  -7,  -6,  -9,  -7,  -17, -2,  -8,  -8,  -8,
    -6,  -7,  -6,  -5,  -6,  2,   -2,  -9,  -1,  -8,  -6,  -6,  -3,  -15, -7,  7,   -8,  -6,  -5,  -17, -3,  -7,  6,
    6,   -12, -3,  1,   -3,  -1,  -6,  -9,  -2,  -10, -10, -7,  -1,  -3,  -10, -6,  -8,  6,   0,   -5,  -17, -3,  -4,
    -3,  1,   -14, 6,   6,   -5,  -1,  -6,  -7,  -4,  -5,  -13, -4,  -5,  -6,  -14, -9,  -6,  0,   6,   -5,  -17, -3,
    -6,  -3,  -5,  -9,  -5,  -5,  -5,  -5,  -5,  -6,  -5,  -5,  -8,  -5,  -3,  -4,  -11, -7,  -5,  -5,  -5,  -5,  -17,
    -17, -17, -17, -17, -17, -17, -17, -17, -17, -17, -17, -17, -17, -17, -17, -17, -17, -17, -17, -17, -17, -17, -17,
    1};

static const int pam70[576] = {
    5,   -4,  -2,  -1,  -4,  -2,  -1,  0,   -4,  -2,  -4,  -4,  -3,  -6,  0,   1,   1,   -9,  -5,  -1,  -1,  -1,  -2,
    -11, -4,  8,   -3,  -6,  -5,  0,   -5,  -6,  0,   -3,  -6,  2,   -2,  -7,  -2,  -1,  -4,  0,   -7,  -5,  -4,  -2,
    -3,  -11, -2,  -3,  6,   3,   -7,  -1,  0,   -1,  1,   -3,  -5,  0,   -5,  -6,  -3,  1,   0,   -6,  -3,  -5,  5,
    -1,  -2,  -11, -1,  -6,  3,   6,   -9,  0,   3,   -1,  -1,  -5,  -8,  -2,  -7,  -10, -4,  -1,  -2,  -10, -7,  -5,
    5,   2,   -3,  -11, -4,  -5,  -7,  -9,  9,   -9,  -9,  -6,  -5,  -4,  -10, -9,  -9,  -8,  -5,  -1,  -5,  -11, -2,
    -4,  -8,  -9,  -6,  -11, -2,  0,   -1,  0,   -9,  7,   2,   -4,  2,   -5,  -3,  -1,  -2,  -9,  -1,  -3,  -3,  -8,
    -8,  -4,  -1,  5,   -2,  -11, -1,  -5,  0,   3,   -9,  2,   6,   -2,  -2,  -4,  -6,  -2,  -4,  -9,  -3,  -2,  -3,
    -11, -6,  -4,  2,   5,   -3,  -11, 0,   -6,  -1,  -1,  -6,  -4,  -2,  6,   -6,  -6,  -7,  -5,  -6,  -7,  -3,  0,
    -3,  -10, -9,  -3,  -1,  -3,  -3,  -11, -4,  0,   1,   -1,  -5,  2,   -2,  -6,  8,   -6,  -4,  -3,  -6,  -4,  -2,
    -3,  -4,  -5,  -1,  -4,  0,   1,   -3,  -11, -2,  -3,  -3,  -5,  -4,  -5,  -4,  -6,  -6,  7,   1,   -4,  1,   0,
    -5,  -4,  -1,  -9,  -4,  3,   -4,  -4,  -3,  -11, -4,  -6,  -5,  -8,  -10, -3,  -6,  -7,  -4,  1,   6,   -5,  2,
    -1,  -5,  -6,  -4,  -4,  -4,  0,   -6,  -4,  -4,  -11, -4,  2,   0,   -2,  -9,  -1,  -2,  -5,  -3,  -4,  -5,  6,
    0,   -9,  -4,  -2,  -1,  -7,  -7,  -6,  -1,  -2,  -3,  -11, -3,  -2,  -5,  -7,  -9,  -2,  -4,  -6,  -6,  1,   2,
    0,   10,  -2,  -5,  -3,  -2,  -8,  -7,  0,   -6,  -3,  -3,  -11, -6,  -7,  -6,  -10, -8,  -9,  -9,  -7,  -4,  0,
    -1,  -9,  -2,  8,   -7,  -4,  -6,  -2,  4,   -5,  -7,  -9,  -5,  -11, 0,   -2,  -3,  -4,  -5,  -1,  -3,  -3,  -2,
    -5,  -5,  -4,  -5,  -7,  7,   0,   -2,  -9,  -9,  -3,  -4,  -2,  -3,  -11, 1,   -1,  1,   -1,  -1,  -3,  -2,  0,
    -3,  -4,  -6,  -2,  -3,  -4,  0,   5,   2,   -3,  -5,  -3,  0,   -2,  -1,  -11, 1,   -4,  0,   -2,  -5,  -3,  -3,
    -3,  -4,  -1,  -4,  -1,  -2,  -6,  -2,  2,   6,   -8,  -4,  -1,  -1,  -3,  -2,  -11, -9,  0,   -6,  -10, -11, -8,
    -11, -10, -5,  -9,  -4,  -7,  -8,  -2,  -9,  -3,  -8,  13,  -3,  -10, -7,  -10, -7,  -11, -5,  -7,  -3,  -7,  -2,
    -8,  -6,  -9,  -1,  -4,  -4,  -7,  -7,  4,   -9,  -5,  -4,  -3,  9,   -5,  -4,  -7,  -5,  -11, -1,  -5,  -5,  -5,
    -4,  -4,  -4,  -3,  -4,  3,   0,   -6,  0,   -5,  -3,  -3,  -1,  -10, -5,  6,   -5,  -4,  -2,  -11, -1,  -4,  5,
    5,   -8,  -1,  2,   -1,  0,   -4,  -6,  -1,  -6,  -7,  -4,  0,   -1,  -7,  -4,  -5,  5,   1,   -2,  -11, -1,  -2,
    -1,  2,   -9,  5,   5,   -3,  1,   -4,  -4,  -2,  -3,  -9,  -2,  -2,  -3,  -10, -7,  -4,  1,   5,   -3,  -11, -2,
    -3,  -2,  -3,  -6,  -2,  -3,  -3,  -3,  -3,  -4,  -3,  -3,  -5,  -3,  -1,  -2,  -7,  -5,  -2,  -2,  -3,  -3,  -11,
    -11, -11, -11, -11, -11, -11, -11, -11, -11, -11, -11, -11, -11, -11, -11, -11, -11, -11, -11, -11, -11, -11, -11,
    1};

static const int blosum80[576] = {
    7,  -3, -3, -3, -1, -2, -2, 0,  -3, -3, -3, -1, -2, -4, -1, 2,  0,  -5, -4, -1, -3, -2, -1, -8, -3, 9,  -1, -3, -6,
    1,  -1, -4, 0,  -5, -4, 3,  -3, -5, -3, -2, -2, -5, -4, -4, -2, 0,  -2, -8, -3, -1, 9,  2,  -5, 0,  -1, -1, 1,  -6,
    -6, 0,  -4, -6, -4, 1,  0,  -7, -4, -5, 5,  -1, -2, -8, -3, -3, 2,  10, -7, -1, 2,  -3, -2, -7, -7, -2, -6, -6, -3,
    -1, -2, -8, -6, -6, 6,  1,  -3, -8, -1, -6, -5, -7, 13, -5, -7, -6, -7, -2, -3, -6, -3, -4, -6, -2, -2, -5, -5, -2,
    -6, -7, -4, -8, -2, 1,  0,  -1, -5, 9,  3,  -4, 1,  -5, -4, 2,  -1, -5, -3, -1, -1, -4, -3, -4, -1, 5,  -2, -8, -2,
    -1, -1, 2,  -7, 3,  8,  -4, 0,  -6, -6, 1,  -4, -6, -2, -1, -2, -6, -5, -4, 1,  6,  -2, -8, 0,  -4, -1, -3, -6, -4,
    -4, 9,  -4, -7, -7, -3, -5, -6, -5, -1, -3, -6, -6, -6, -2, -4, -3, -8, -3, 0,  1,  -2, -7, 1,  0,  -4, 12, -6, -5,
    -1, -4, -2, -4, -2, -3, -4, 3,  -5, -1, 0,  -2, -8, -3, -5, -6, -7, -2, -5, -6, -7, -6, 7,  2,  -5, 2,  -1, -5, -4,
    -2, -5, -3, 4,  -6, -6, -2, -8, -3, -4, -6, -7, -3, -4, -6, -7, -5, 2,  6,  -4, 3,  0,  -5, -4, -3, -4, -2, 1,  -7,
    -5, -2, -8, -1, 3,  0,  -2, -6, 2,  1,  -3, -1, -5, -4, 8,  -3, -5, -2, -1, -1, -6, -4, -4, -1, 1,  -2, -8, -2, -3,
    -4, -6, -3, -1, -4, -5, -4, 2,  3,  -3, 9,  0,  -4, -3, -1, -3, -3, 1,  -5, -3, -2, -8, -4, -5, -6, -6, -4, -5, -6,
    -6, -2, -1, 0,  -5, 0,  10, -6, -4, -4, 0,  4,  -2, -6, -6, -3, -8, -1, -3, -4, -3, -6, -3, -2, -5, -4, -5, -5, -2,
    -4, -6, 12, -2, -3, -7, -6, -4, -4, -2, -3, -8, 2,  -2, 1,  -1, -2, -1, -1, -1, -2, -4, -4, -1, -3, -4, -2, 7,  2,
    -6, -3, -3, 0,  -1, -1, -8, 0,  -2, 0,  -2, -2, -1, -2, -3, -3, -2, -3, -1, -1, -4, -3, 2,  8,  -5, -3, 0,  -1, -2,
    -1, -8, -5, -5, -7, -8, -5, -4, -6, -6, -4, -5, -4, -6, -3, 0,  -7, -6, -5, 16, 3,  -5, -8, -5, -5, -8, -4, -4, -4,
    -6, -5, -3, -5, -6, 3,  -3, -2, -4, -3, 4,  -6, -3, -3, 3,  11, -3, -5, -4, -3, -8, -1, -4, -5, -6, -2, -4, -4, -6,
    -5, 4,  1,  -4, 1,  -2, -4, -3, 0,  -5, -3, 7,  -6, -4, -2, -8, -3, -2, 5,  6,  -6, -1, 1,  -2, -1, -6, -7, -1, -5,
    -6, -4, 0,  -1, -8, -5, -6, 6,  0,  -3, -8, -2, 0,  -1, 1,  -7, 5,  6,  -4, 0,  -6, -5, 1,  -3, -6, -2, -1, -2, -5,
    -4, -4, 0,  6,  -1, -8, -1, -2, -2, -3, -4, -2, -2, -3, -2, -2, -2, -2, -2, -3, -3, -1, -1, -5, -3, -2, -3, -1, -2,
    -8, -8, -8, -8, -8, -8, -8, -8, -8, -8, -8, -8, -8, -8, -8, -8, -8, -8, -8, -8, -8, -8, -8, -8, 1};

static const int blosum62[576] = {
    4,  -1, -2, -2, 0,  -1, -1, 0,  -2, -1, -1, -1, -1, -2, -1, 1,  0,  -3, -2, 0,  -2, -1, 0,  -4, -1, 5,  0,  -2, -3,
    1,  0,  -2, 0,  -3, -2, 2,  -1, -3, -2, -1, -1, -3, -2, -3, -1, 0,  -1, -4, -2, 0,  6,  1,  -3, 0,  0,  0,  1,  -3,
    -3, 0,  -2, -3, -2, 1,  0,  -4, -2, -3, 3,  0,  -1, -4, -2, -2, 1,  6,  -3, 0,  2,  -1, -1, -3, -4, -1, -3, -3, -1,
    0,  -1, -4, -3, -3, 4,  1,  -1, -4, 0,  -3, -3, -3, 9,  -3, -4, -3, -3, -1, -1, -3, -1, -2, -3, -1, -1, -2, -2, -1,
    -3, -3, -2, -4, -1, 1,  0,  0,  -3, 5,  2,  -2, 0,  -3, -2, 1,  0,  -3, -1, 0,  -1, -2, -1, -2, 0,  3,  -1, -4, -1,
    0,  0,  2,  -4, 2,  5,  -2, 0,  -3, -3, 1,  -2, -3, -1, 0,  -1, -3, -2, -2, 1,  4,  -1, -4, 0,  -2, 0,  -1, -3, -2,
    -2, 6,  -2, -4, -4, -2, -3, -3, -2, 0,  -2, -2, -3, -3, -1, -2, -1, -4, -2, 0,  1,  -1, -3, 0,  0,  -2, 8,  -3, -3,
    -1, -2, -1, -2, -1, -2, -2, 2,  -3, 0,  0,  -1, -4, -1, -3, -3, -3, -1, -3, -3, -4, -3, 4,  2,  -3, 1,  0,  -3, -2,
    -1, -3, -1, 3,  -3, -3, -1, -4, -1, -2, -3, -4, -1, -2, -3, -4, -3, 2,  4,  -2, 2,  0,  -3, -2, -1, -2, -1, 1,  -4,
    -3, -1, -4, -1, 2,  0,  -1, -3, 1,  1,  -2, -1, -3, -2, 5,  -1, -3, -1, 0,  -1, -3, -2, -2, 0,  1,  -1, -4, -1, -1,
    -2, -3, -1, 0,  -2, -3, -2, 1,  2,  -1, 5,  0,  -2, -1, -1, -1, -1, 1,  -3, -1, -1, -4, -2, -3, -3, -3, -2, -3, -3,
    -3, -1, 0,  0,  -3, 0,  6,  -4, -2, -2, 1,  3,  -1, -3, -3, -1, -4, -1, -2, -2, -1, -3, -1, -1, -2, -2, -3, -3, -1,
    -2, -4, 7,  -1, -1, -4, -3, -2, -2, -1, -2, -4, 1,  -1, 1,  0,  -1, 0,  0,  0,  -1, -2, -2, 0,  -1, -2, -1, 4,  1,
    -3, -2, -2, 0,  0,  0,  -4, 0,  -1, 0,  -1, -1, -1, -1, -2, -2, -1, -1, -1, -1, -2, -1, 1,  5,  -2, -2, 0,  -1, -1,
    0,  -4, -3, -3, -4, -4, -2, -2, -3, -2, -2, -3, -2, -3, -1, 1,  -4, -3, -2, 11, 2,  -3, -4, -3, -2, -4, -2, -2, -2,
    -3, -2, -1, -2, -3, 2,  -1, -1, -2, -1, 3,  -3, -2, -2, 2,  7,  -1, -3, -2, -1, -4, 0,  -3, -3, -3, -1, -2, -2, -3,
    -3, 3,  1,  -2, 1,  -1, -2, -2, 0,  -3, -1, 4,  -3, -2, -1, -4, -2, -1, 3,  4,  -3, 0,  1,  -1, 0,  -3, -4, 0,  -3,
    -3, -2, 0,  -1, -4, -3, -3, 4,  1,  -1, -4, -1, 0,  0,  1,  -3, 3,  4,  -2, 0,  -3, -3, 1,  -1, -3, -1, 0,  -1, -3,
    -2, -2, 1,  4,  -1, -4, 0,  -1, -1, -1, -2, -1, -1, -1, -1, -1, -1, -1, -1, -1, -2, 0,  0,  -2, -1, -1, -1, -1, -1,
    -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, 1};

static const char dna_bases[] = "AaCcGgTt";

static const int sub_matrix[64] = {2,  2,  -4, -4, -4, -4, -4, -4, 2,  2,  -4, -4, -4, -4, -4, -4,
                                   -4, -4, 5,  5,  -4, -4, -4, -4, -4, -4, 5,  5,  -4, -4, -4, -4,
                                   -4, -4, -4, -4, 5,  5,  -4, -4, -4, -4, -4, -4, 5,  5,  -4, -4,
                                   -4, -4, -4, -4, -4, -4, 2,  2,  -4, -4, -4, -4, -4, -4, 2,  2};

// A built-in scoring system: the scores of the matrix over alphabet, and
// match/mismatch for other pairs where use_match_mismatch (no free end
// gaps, case insensitive)
static void scoring_system_matrix(scoring_t* scoring, int match, int mismatch, int gap_open, int gap_extend,
                                  const char* alphabet, const int* matrix, char use_match_mismatch) {
    scoring_init(scoring, match, mismatch, gap_open, gap_extend, 0, 0, 0, 0, 0, 0);
    scoring_add_mutations(scoring, alphabet, matrix, use_match_mismatch);
}

// Scoring for protein comparisons of length <35bp
void scoring_system_PAM30(scoring_t* scoring) {
    scoring_system_matrix(scoring, 1, -17, -9, -1, amino_acids, pam30, 1);
}

// Scoring for protein comparisons of length 35-50
void scoring_system_PAM70(scoring_t* scoring) {
    scoring_system_matrix(scoring, 1, -11, -10, -1, amino_acids, pam70, 1);
}

// Scoring for protein comparisons of length 50-85
void scoring_system_BLOSUM80(scoring_t* scoring) {
    scoring_system_matrix(scoring, 1, -8, -10, -1, amino_acids, blosum80, 1);
}

// Scoring for protein comparisons of length >85
void scoring_system_BLOSUM62(scoring_t* scoring) {
    scoring_system_matrix(scoring, 1, -4, -10, -1, amino_acids, blosum62, 1);
}

// Scoring system for predicting DNA hybridization
// "Optimization of the BLASTN substitution matrix for prediction of
//   non-specific DNA microarray hybridization" (2009)
// http://www.ncbi.nlm.nih.gov/pmc/articles/PMC2831327/
void scoring_system_DNA_hybridization(scoring_t* scoring) {
    // match and mismatch 0: only the matrix's pairs are scored
    scoring_system_matrix(scoring, 0, 0, -10, -10, dna_bases, sub_matrix, 0);
}

// The built-in scoring systems by name (--scoring)
static const struct {
    const char* name;
    void (*set)(scoring_t* scoring);
} scoring_systems[] = {{"PAM30", scoring_system_PAM30},
                       {"PAM70", scoring_system_PAM70},
                       {"BLOSUM80", scoring_system_BLOSUM80},
                       {"BLOSUM62", scoring_system_BLOSUM62},
                       {"DNA_HYBRIDIZATION", scoring_system_DNA_hybridization}};

#define NUM_SCORING_SYSTEMS (sizeof(scoring_systems) / sizeof(scoring_systems[0]))

bool scoring_system_by_name(scoring_t* scoring, const char* name) {
    size_t i;
    for (i = 0; i < NUM_SCORING_SYSTEMS; i++) {
        if (strcasecmp(name, scoring_systems[i].name) == 0) {
            scoring_systems[i].set(scoring);
            return true;
        }
    }
    return false;
}

const char* scoring_system_names(void) {
    return "PAM30|PAM70|BLOSUM80|BLOSUM62|DNA_HYBRIDIZATION";
}

// Default
void scoring_system_default(scoring_t* scoring) {
    int match_default = 1;
    int mismatch_default = -2;
    int gap_open_default = -4;
    int gap_extend_default = -1;

    // no_start_gap_penalty, no_end_gap_penalty = 0
    // case_sensitive = 0
    scoring_init(scoring, match_default, mismatch_default, gap_open_default, gap_extend_default, 0, 0, 0, 0, 0, 0);
}
