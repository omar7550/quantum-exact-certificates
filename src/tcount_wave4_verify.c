/*
 * tcount_wave4_verify.c - Standalone strict-UBSan exact zero-float GF(2) 3-tensor verifier.
 *
 * Independently verifies that two factor sets (reference and candidate) over GF(2)^n (n <= 64):
 *   1. Both contain only nonzero, in-range (< 2^n), pairwise-distinct columns (checked BEFORE
 *      any canonicalization or cancellation).
 *   2. Produce identical full symmetric signature 3-tensors
 *         S(a, b, c) = sum_{u in U} u_a u_b u_c  (mod 2)
 *      for ALL triples 0 <= a <= b <= c < n (including diagonal Q_{a,b} = S(a,a,b) and linear
 *      L_a = S(a,a,a) entries).
 *
 * Build (strict UBSan):
 *   gcc -std=c11 -pedantic-errors -O3 -Wall -Wextra -Werror -DNDEBUG \
 *       -fsanitize=undefined -fno-sanitize-recover=all \
 *       scripts/tcount_wave4_verify.c -o tcount_w4_verify
 *
 * Usage:
 *   tcount_w4_verify <reference_file> <candidate_file>
 *
 * File format:
 *   Line 1: <n> <r>
 *   Next <r> lines: one decimal uint64 per factor (bit i = coordinate i).
 */

#include <errno.h>
#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAX_N 64

typedef struct {
    int n;
    int r;
    uint64_t *cols;
} FactorList;

static int cmp_u64(const void *a, const void *b) {
    uint64_t x = *(const uint64_t *)a;
    uint64_t y = *(const uint64_t *)b;
    return (x > y) - (x < y);
}

static int load_factor_file(const char *path, FactorList *out, const char **err_msg) {
    FILE *fp = fopen(path, "r");
    if (!fp) {
        *err_msg = "failed to open file";
        return 0;
    }
    int n = 0, r = 0;
    if (fscanf(fp, "%d %d", &n, &r) != 2) {
        fclose(fp);
        *err_msg = "failed to parse header <n> <r>";
        return 0;
    }
    if (n < 1 || n > MAX_N || r < 0 || r > 1000000) {
        fclose(fp);
        *err_msg = "invalid n or r range";
        return 0;
    }
    uint64_t *cols = NULL;
    if (r > 0) {
        cols = (uint64_t *)malloc((size_t)r * sizeof(uint64_t));
        if (!cols) {
            fclose(fp);
            *err_msg = "out of memory";
            return 0;
        }
    }
    for (int i = 0; i < r; ++i) {
        char buf[128];
        if (fscanf(fp, "%127s", buf) != 1) {
            free(cols);
            fclose(fp);
            *err_msg = "unexpected EOF reading factor";
            return 0;
        }
        if (buf[0] == '-') {
            free(cols);
            fclose(fp);
            *err_msg = "negative factor value";
            return 0;
        }
        errno = 0;
        char *endp = NULL;
        unsigned long long val = strtoull(buf, &endp, 10);
        if (errno != 0 || !endp || *endp != '\0') {
            free(cols);
            fclose(fp);
            *err_msg = "invalid decimal integer factor";
            return 0;
        }
        uint64_t u = (uint64_t)val;
        if (u == 0ULL) {
            free(cols);
            fclose(fp);
            *err_msg = "zero factor column forbidden";
            return 0;
        }
        if (n < 64 && (u >> n) != 0ULL) {
            free(cols);
            fclose(fp);
            *err_msg = "factor exceeds n bits";
            return 0;
        }
        cols[i] = u;
    }
    /* Ensure no trailing garbage tokens */
    char extra[32];
    if (fscanf(fp, "%31s", extra) == 1) {
        free(cols);
        fclose(fp);
        *err_msg = "trailing unexpected tokens after r factors";
        return 0;
    }
    fclose(fp);

    /* Check pairwise distinctness via sorted copy */
    if (r > 1) {
        uint64_t *sorted = (uint64_t *)malloc((size_t)r * sizeof(uint64_t));
        if (!sorted) {
            free(cols);
            *err_msg = "out of memory sorting";
            return 0;
        }
        memcpy(sorted, cols, (size_t)r * sizeof(uint64_t));
        qsort(sorted, (size_t)r, sizeof(uint64_t), cmp_u64);
        for (int i = 1; i < r; ++i) {
            if (sorted[i] == sorted[i - 1]) {
                free(sorted);
                free(cols);
                *err_msg = "duplicate factor column detected";
                return 0;
            }
        }
        free(sorted);
    }

    out->n = n;
    out->r = r;
    out->cols = cols;
    return 1;
}

static void build_tensor(const FactorList *fl, uint64_t tri[MAX_N][MAX_N]) {
    memset(tri, 0, sizeof(uint64_t) * MAX_N * MAX_N);
    for (int t = 0; t < fl->r; ++t) {
        uint64_t u = fl->cols[t];
        uint64_t m1 = u;
        while (m1) {
            int a = __builtin_ctzll(m1);
            m1 &= m1 - 1ULL;
            uint64_t m2 = u;
            while (m2) {
                int b = __builtin_ctzll(m2);
                m2 &= m2 - 1ULL;
                tri[a][b] ^= u;
            }
        }
    }
}

int main(int argc, char **argv) {
    if (argc != 3) {
        fprintf(stderr, "Usage: %s <reference_file> <candidate_file>\n", argv[0]);
        return 2;
    }
    FactorList ref = {0, 0, NULL};
    FactorList cand = {0, 0, NULL};
    const char *err = NULL;

    if (!load_factor_file(argv[1], &ref, &err)) {
        printf("FAIL reference: %s\n", err);
        return 1;
    }
    if (!load_factor_file(argv[2], &cand, &err)) {
        free(ref.cols);
        printf("FAIL candidate: %s\n", err);
        return 1;
    }
    if (ref.n != cand.n) {
        free(ref.cols);
        free(cand.cols);
        printf("FAIL dimension mismatch: ref n=%d vs cand n=%d\n", ref.n, cand.n);
        return 1;
    }

    uint64_t tri_ref[MAX_N][MAX_N];
    uint64_t tri_cand[MAX_N][MAX_N];
    build_tensor(&ref, tri_ref);
    build_tensor(&cand, tri_cand);

    uint64_t checked_triples = 0;
    int mismatches = 0;
    int first_a = -1, first_b = -1, first_c = -1;
    for (int a = 0; a < ref.n; ++a) {
        for (int b = a; b < ref.n; ++b) {
            uint64_t diff = tri_ref[a][b] ^ tri_cand[a][b];
            for (int c = b; c < ref.n; ++c) {
                checked_triples++;
                if ((diff >> c) & 1ULL) {
                    if (mismatches == 0) {
                        first_a = a;
                        first_b = b;
                        first_c = c;
                    }
                    mismatches++;
                }
            }
        }
    }

    free(ref.cols);
    free(cand.cols);

    if (mismatches != 0) {
        printf("FAIL tensor_mismatch count=%d first=(%d,%d,%d)\n",
               mismatches, first_a, first_b, first_c);
        return 1;
    }
    printf("PASS n=%d ref_r=%d cand_r=%d checked_triples=%" PRIu64 "\n",
           ref.n, ref.r, cand.r, checked_triples);
    return 0;
}
