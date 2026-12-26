/*
 tools/lcs_cmdline.c
 url: https://github.com/DanielTillett/nucleics-align
 original author: Isaac Turner <turner.isaac@gmail.com>
 Copyright (c) 2026, Daniel Tillett
 SPDX-License-Identifier: BSD-3-Clause
 license: BSD 3-Clause, see LICENSE
 date: Feb 2015
 */

// request decent POSIX version
#define _XOPEN_SOURCE 700
#define _DEFAULT_SOURCE

#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <ctype.h> // tolower

#include "smith_waterman.h"

static void print_usage(char** argv, int status) {
    fprintf(stderr, "usage: %s <sequence>\n", argv[0]);
    fprintf(stderr, "  Print the substrings the sequence repeats, longest "
                    "first, with their positions\n");
    exit(status);
}

int main(int argc, char** argv) {
    if (argc == 2 && (strcmp(argv[1], "-h") == 0 || strcmp(argv[1], "--help") == 0)) print_usage(argv, EXIT_SUCCESS);
    if (argc != 2) print_usage(argv, EXIT_FAILURE);

    char* seq = argv[1];
    size_t seqlen = strlen(seq);

    // Go
    int match = 1, mismatch = -1, gap_open = -4, gap_extend = -1;

    bool no_start_gap_penalty = false, no_end_gap_penalty = false;
    bool no_gaps_in_a = true, no_gaps_in_b = true;
    bool no_mismatches = true, case_sensitive = true;

    scoring_t scoring;
    scoring_init(&scoring, match, mismatch, gap_open, gap_extend, no_start_gap_penalty, no_end_gap_penalty,
                 no_gaps_in_a, no_gaps_in_b, no_mismatches, case_sensitive);

    // Alignment results stored here
    sw_aligner_t* sw = smith_waterman_new();
    alignment_t* aln = alignment_create(seqlen + 1);

    smith_waterman_align(seq, seq, &scoring, sw);

    // Loop over results
    while (smith_waterman_fetch(sw, aln)) {
        if (aln->pos_a < aln->pos_b) {
            fputs(aln->result_a, stdout);
            printf(" [%zu,%zu]\n", aln->pos_a, aln->pos_b);
        }
    }

    smith_waterman_free(sw);
    alignment_free(aln);

    return EXIT_SUCCESS;
}
