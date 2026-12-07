/*
 * tcount_wave3_verify.c - Standalone strict-UBSan C11 exact symmetric 3-tensor verifier (Oracle 1).
 *
 * Reads two factor-list files (reference and candidate) for n <= 64 coordinates:
 *   Line 1: <n> <r>
 *   Next <r> lines: one uint64_t decimal integer per factor (bit i = coordinate i).
 *
 * Verifies with zero floating-point arithmetic:
 *   1. All candidate factors are strictly nonzero, within [1, 2^n - 1], and pairwise distinct.
 *   2. For every symmetric triple 0 <= a <= b <= c < n:
 *        sum_{t} cand[t]_a cand[t]_b cand[t]_c == sum_{t} ref[t]_a ref[t]_b ref[t]_c  (mod 2).
 *
 * Build (strict UBSan):
 *   gcc -std=c11 -O3 -Wall -Wextra -Werror -fsanitize=undefined -fno-sanitize-recover=all \
 *       scripts/tcount_wave3_verify.c -o build_tcount_wave3_verify
 *
 * Exit code: 0 on exact pass, non-zero on any failure.
 */

#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAX_N 64

static int cmp_u64(const void *a, const void *b) {
    uint64_t x = *(const uint64_t *)a;
    uint64_t y = *(const uint64_t *)b;
    return (x > y) - (x < y);
}

static int read_factors(const char *path, int *out_n, int *out_r, uint64_t **out_arr) {
    FILE *fp = fopen(path, "r");
    if (!fp) {
        fprintf(stderr, "Error: cannot open %s\n", path);
        return 0;
    }
    int n = 0, r = 0;
    if (fscanf(fp, "%d %d", &n, &r) != 2 || n < 1 || n > MAX_N || r < 0 || r > 1000000) {
        fprintf(stderr, "Error: invalid header in %s (n=%d r=%d)\n", path, n, r);
        fclose(fp);
        return 0;
    }
    uint64_t *arr = (uint64_t *)malloc((size_t)(r > 0 ? r : 1) * sizeof(uint64_t));
    if (!arr) {
        fclose(fp);
        return 0;
    }
    for (int i = 0; i < r; ++i) {
        if (fscanf(fp, "%" SCNu64, &arr[i]) != 1) {
            fprintf(stderr, "Error: truncated input at factor %d in %s\n", i, path);
            free(arr);
            fclose(fp);
            return 0;
        }
    }
    fclose(fp);
    *out_n = n;
    *out_r = r;
    *out_arr = arr;
    return 1;
}

static void build_tensor(int n, int r, const uint64_t *arr, uint64_t tri[MAX_N][MAX_N]) {
    memset(tri, 0, sizeof(uint64_t) * MAX_N * MAX_N);
    (void)n;
    for (int t = 0; t < r; ++t) {
        uint64_t u = arr[t];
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
        fprintf(stderr, "Usage: %s <ref_factors_file> <cand_factors_file>\n", argv[0]);
        return 2;
    }
    int n_ref = 0, r_ref = 0, n_cand = 0, r_cand = 0;
    uint64_t *ref_arr = NULL;
    uint64_t *cand_arr = NULL;
    if (!read_factors(argv[1], &n_ref, &r_ref, &ref_arr)) return 1;
    if (!read_factors(argv[2], &n_cand, &r_cand, &cand_arr)) {
        free(ref_arr);
        return 1;
    }
    if (n_ref != n_cand) {
        fprintf(stderr, "FAIL: dimension mismatch ref n=%d vs cand n=%d\n", n_ref, n_cand);
        free(ref_arr);
        free(cand_arr);
        return 1;
    }
    int n = n_ref;

    /* Check every candidate factor is nonzero, in range, and pairwise distinct */
    uint64_t *sorted = (uint64_t *)malloc((size_t)(r_cand > 0 ? r_cand : 1) * sizeof(uint64_t));
    if (!sorted) {
        free(ref_arr);
        free(cand_arr);
        return 1;
    }
    memcpy(sorted, cand_arr, (size_t)r_cand * sizeof(uint64_t));
    qsort(sorted, (size_t)r_cand, sizeof(uint64_t), cmp_u64);
    for (int i = 0; i < r_cand; ++i) {
        if (sorted[i] == 0ULL) {
            fprintf(stderr, "FAIL: zero factor present in candidate\n");
            free(sorted); free(ref_arr); free(cand_arr);
            return 1;
        }
        if (n < 64 && (sorted[i] >> n) != 0ULL) {
            fprintf(stderr, "FAIL: factor %" PRIu64 " exceeds n=%d bits\n", sorted[i], n);
            free(sorted); free(ref_arr); free(cand_arr);
            return 1;
        }
        if (i > 0 && sorted[i] == sorted[i - 1]) {
            fprintf(stderr, "FAIL: duplicate factor %" PRIu64 " in candidate\n", sorted[i]);
            free(sorted); free(ref_arr); free(cand_arr);
            return 1;
        }
    }
    free(sorted);

    uint64_t tri_ref[MAX_N][MAX_N];
    uint64_t tri_cand[MAX_N][MAX_N];
    build_tensor(n, r_ref, ref_arr, tri_ref);
    build_tensor(n, r_cand, cand_arr, tri_cand);

    uint64_t checked_triples = 0;
    for (int a = 0; a < n; ++a) {
        for (int b = a; b < n; ++b) {
            uint64_t diff = tri_ref[a][b] ^ tri_cand[a][b];
            for (int c = b; c < n; ++c) {
                checked_triples++;
                if ((diff >> c) & 1ULL) {
                    fprintf(stderr, "FAIL: tensor mismatch at (%d,%d,%d)\n", a, b, c);
                    free(ref_arr);
                    free(cand_arr);
                    return 1;
                }
            }
        }
    }

    printf("{\"passed\":true,\"n\":%d,\"ref_r\":%d,\"cand_r\":%d,\"checked_triples\":%" PRIu64 "}\n",
           n, r_ref, r_cand, checked_triples);
    free(ref_arr);
    free(cand_arr);
    return 0;
}
