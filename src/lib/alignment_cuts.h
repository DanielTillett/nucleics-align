/*
 alignment_cuts.h
 url: https://github.com/DanielTillett/nucleics-align
 Copyright (c) 2026, Daniel Tillett
 SPDX-License-Identifier: BSD-3-Clause
 license: BSD 3-Clause, see LICENSE
 date: Dec 2026
 */

#ifndef ALIGNMENT_CUTS_HEADER_SEEN
#define ALIGNMENT_CUTS_HEADER_SEEN

#include <stddef.h>
#include <stdbool.h>
#include "alignment.h"

typedef struct {
  size_t a; // cut coordinate in seq_a (0..len_a)
  size_t b; // cut coordinate in seq_b (0..len_b)
} aln_cut_t;

// Minimum shorter-sequence length before cut discovery runs (tests may lower)
extern size_t alignment_cuts_min_len;
// Global enable switch (copied into alignment_options_t.cuts)
extern bool alignment_cuts_enabled;

// Find certified interior waypoint cuts for exact global single-affine
// alignment of a[0..len_a) and b[0..len_b) under scoring.
//
// strict == true:  certifies EVERY optimal global alignment visits every
//                  returned cut vertex (preserves deterministic Gotoh
//                  tie-breaking / canonical traceback for NA_METHOD_AUTO).
// strict == false: certifies an optimal global alignment EXISTS through
//                  every returned cut vertex (valid for NA_METHOD_LINEAR,
//                  NA_METHOD_WFA, and score-only queries).
//
// On success (at least one interior cut certified), allocates and returns
// *cuts_out (caller frees) with *ncuts_out >= 3 endpoints+cuts, starting at
// (0, 0) and ending at (len_a, len_b), and returns true.
// Returns false on unsupported scoring, short sequences, no certified cuts,
// arithmetic overflow, or out of memory (caller falls back transparently).
bool alignment_find_cuts(const sub_table_t *table, const scoring_t *scoring,
                         const char *a, size_t len_a,
                         const char *b, size_t len_b,
                         bool strict, size_t k_override,
                         aln_cut_t **cuts_out, size_t *ncuts_out);

// Diagnostic counters (for tests/benchmarks)
void alignment_cuts_counts(size_t *calls, size_t *hits, size_t *total_cuts);

#endif /* ALIGNMENT_CUTS_HEADER_SEEN */
