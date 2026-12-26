/*
 * Copyright (c) 2026, Daniel Tillett
 * SPDX-License-Identifier: BSD-3-Clause
 */
#ifndef BENCH_FASTA_H
#define BENCH_FASTA_H

#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

// These drivers concatenate all records in one file. Track physical lines
// across reads so a long header never contributes to the measured input.
static inline char* bench_read_stream(FILE* f, size_t* out_len) {
    size_t cap = 16384, len = 0;
    char* buf = malloc(cap);
    if (buf == NULL) return NULL;
    bool start = true, header = false;
    char chunk[8192];
    size_t n;
    while ((n = fread(chunk, 1, sizeof(chunk), f)) != 0) {
        for (size_t i = 0; i < n; i++) {
            char ch = chunk[i];
            if (start) header = ch == '>';
            start = ch == '\n';
            if (header || start || ch == '\r' || ch == ' ' || ch == '\t') continue;
            if (len == cap - 1) {
                char* grown = cap <= SIZE_MAX / 2 ? realloc(buf, cap * 2) : NULL;
                if (grown == NULL) {
                    free(buf);
                    return NULL;
                }
                buf = grown;
                cap *= 2;
            }
            buf[len++] = ch;
        }
    }
    if (ferror(f)) {
        free(buf);
        return NULL;
    }
    buf[len] = '\0';
    *out_len = len;
    return buf;
}

static inline char* read_fasta(const char* path, size_t* out_len) {
    FILE* f = fopen(path, "r");
    if (f == NULL) {
        perror(path);
        exit(EXIT_FAILURE);
    }
    char* data = bench_read_stream(f, out_len);
    if (data == NULL) {
        perror(path);
        fclose(f);
        exit(EXIT_FAILURE);
    }
    fclose(f);
    return data;
}

#endif
