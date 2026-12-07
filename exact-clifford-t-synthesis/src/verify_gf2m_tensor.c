/*
 * verify_gf2m_tensor.c - Exact zero-float bit-packed GF(2) symmetric 3-tensor verifier
 * for arbitrary-size GF(2^m) multiplication witnesses (m up to 1024, n = 3m <= 3072).
 *
 * Verifies:
 *   1. All r factors are nonzero, within [1, 2^(3m) - 1], and pairwise distinct.
 *   2. Every symmetric triple 0 <= a <= b <= c < 3m matches the exact power-basis
 *      multiplication tensor S(a, b, c) = 1 iff (a < m <= b < 2m <= c < 3m and
 *      bit (c - 2m) of (t^(a + b - m) mod p(t)) is 1).
 *
 * Build (strict UBSan):
 *   cc -std=c11 -O3 -Wall -Wextra -Werror -DNDEBUG -fsanitize=undefined \
 *      -fno-sanitize-recover=all src/verify_gf2m_tensor.c -o verify_gf2m_tensor
 *
 * Input format (stdin or file):
 *   Line 1: <m> <r>
 *   Line 2: <poly_low_mask_hex>   (hex string without 0x, low m bits of irreducible modulus)
 *   Next r lines: <factor_hex>    (hex string without 0x, 3m-bit factor mask)
 */

#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAX_M 1024
#define MAX_N (3 * MAX_M)
#define MAX_WORDS ((MAX_N + 63) / 64)
#define MAX_MWORDS ((MAX_M + 63) / 64)

static void die(const char *msg) {
    fprintf(stderr, "ERROR: %s\n", msg);
    exit(1);
}

static int hex_val(char c) {
    if (c >= '0' && c <= '9') return c - '0';
    if (c >= 'a' && c <= 'f') return c - 'a' + 10;
    if (c >= 'A' && c <= 'F') return c - 'A' + 10;
    return -1;
}

static void parse_hex_bits(const char *hex, uint64_t *out, int nwords, int nbits) {
    memset(out, 0, (size_t)nwords * sizeof(uint64_t));
    size_t len = strlen(hex);
    while (len > 0 && (hex[len - 1] == '\n' || hex[len - 1] == '\r' || hex[len - 1] == ' ')) {
        len--;
    }
    if (len == 0) die("empty hex token");
    for (size_t i = 0; i < len; i++) {
        int v = hex_val(hex[len - 1 - i]);
        if (v < 0) die("invalid hex character");
        size_t bit_base = i * 4;
        for (int b = 0; b < 4; b++) {
            if ((v >> b) & 1) {
                size_t bit = bit_base + (size_t)b;
                if (bit >= (size_t)nbits) die("hex bit out of range");
                out[bit / 64] |= UINT64_C(1) << (bit % 64);
            }
        }
    }
}

static int g_cmp_words = 0;

static int cmp_factor(const void *pa, const void *pb) {
    const uint64_t *a = (const uint64_t *)pa;
    const uint64_t *b = (const uint64_t *)pb;
    for (int w = g_cmp_words - 1; w >= 0; w--) {
        if (a[w] < b[w]) return -1;
        if (a[w] > b[w]) return 1;
    }
    return 0;
}

static void shift_left_1(uint64_t *v, int mw) {
    uint64_t carry = 0;
    for (int w = 0; w < mw; w++) {
        uint64_t next_carry = v[w] >> 63;
        v[w] = (v[w] << 1) | carry;
        carry = next_carry;
    }
}

int main(int argc, char **argv) {
    FILE *fp = stdin;
    if (argc >= 2) {
        fp = fopen(argv[1], "r");
        if (!fp) die("cannot open input file");
    }

    int m = 0, r = 0;
    if (fscanf(fp, "%d %d", &m, &r) != 2) die("bad header");
    if (m < 1 || m > MAX_M || r < 1 || r > 200000) die("m or r out of range");

    int n = 3 * m;
    int nw = (n + 63) / 64;
    int mw = (m + 63) / 64;

    char buf[4096];
    if (fscanf(fp, "%4095s", buf) != 1) die("missing poly mask");
    uint64_t poly_low[MAX_MWORDS];
    parse_hex_bits(buf, poly_low, mw, m);

    uint64_t *facs = (uint64_t *)calloc((size_t)r * (size_t)nw, sizeof(uint64_t));
    if (!facs) die("oom facs");

    for (int i = 0; i < r; i++) {
        if (fscanf(fp, "%4095s", buf) != 1) die("unexpected EOF reading factors");
        uint64_t *u = facs + (size_t)i * (size_t)nw;
        parse_hex_bits(buf, u, nw, n);
        uint64_t any = 0;
        for (int w = 0; w < nw; w++) any |= u[w];
        if (any == 0) die("zero factor not allowed");
    }
    if (fp != stdin) fclose(fp);

    /* Sort and verify pairwise distinctness */
    g_cmp_words = nw;
    qsort(facs, (size_t)r, (size_t)nw * sizeof(uint64_t), cmp_factor);
    for (int i = 1; i < r; i++) {
        if (cmp_factor(facs + (size_t)(i - 1) * (size_t)nw, facs + (size_t)i * (size_t)nw) == 0) {
            die("duplicate factor detected");
        }
    }

    /* Precompute pow_t[e] = t^e mod p(t) for e = 0 .. 2m - 2 */
    int n_pows = 2 * m - 1;
    uint64_t *pow_t = (uint64_t *)calloc((size_t)n_pows * (size_t)mw, sizeof(uint64_t));
    if (!pow_t) die("oom pow_t");
    pow_t[0] = UINT64_C(1);
    int top_w = m / 64;
    int top_b = m % 64;
    for (int e = 1; e < n_pows; e++) {
        uint64_t *prev = pow_t + (size_t)(e - 1) * (size_t)mw;
        uint64_t *cur = pow_t + (size_t)e * (size_t)mw;
        memcpy(cur, prev, (size_t)mw * sizeof(uint64_t));
        uint64_t carry_out = (top_b == 0) ? (prev[mw - 1] >> 63) : 0;
        shift_left_1(cur, mw);
        int overflow = (top_b == 0) ? (int)carry_out : (int)((cur[top_w] >> top_b) & 1);
        if (overflow) {
            if (top_b != 0) cur[top_w] &= ~(UINT64_C(1) << top_b);
            for (int w = 0; w < mw; w++) cur[w] ^= poly_low[w];
        }
    }

    /* Precompute shifted pow_t_c[e] = pow_t[e] << (2*m) in nw words */
    uint64_t *pow_t_c = (uint64_t *)calloc((size_t)n_pows * (size_t)nw, sizeof(uint64_t));
    if (!pow_t_c) die("oom pow_t_c");
    int c_off = 2 * m;
    for (int e = 0; e < n_pows; e++) {
        uint64_t *src = pow_t + (size_t)e * (size_t)mw;
        uint64_t *dst = pow_t_c + (size_t)e * (size_t)nw;
        for (int k = 0; k < m; k++) {
            if ((src[k / 64] >> (k % 64)) & 1) {
                int bit = c_off + k;
                dst[bit / 64] |= UINT64_C(1) << (bit % 64);
            }
        }
    }

    /* Allocate 2D slice buffer slice[b][w] (n * nw * 8 bytes) */
    uint64_t *slice = (uint64_t *)calloc((size_t)n * (size_t)nw, sizeof(uint64_t));
    if (!slice) die("oom slice");

    uint64_t checked_triples = 0;
    for (int a = 0; a < n; a++) {
        memset(slice, 0, (size_t)n * (size_t)nw * sizeof(uint64_t));
        int aw = a / 64;
        uint64_t amask = UINT64_C(1) << (a % 64);
        for (int i = 0; i < r; i++) {
            const uint64_t *u = facs + (size_t)i * (size_t)nw;
            if ((u[aw] & amask) == 0) continue;
            for (int w = aw; w < nw; w++) {
                uint64_t bits = u[w];
                if (w == aw) bits &= ~(amask - 1); /* only b >= a */
                while (bits) {
                    int bit_in_w = __builtin_ctzll(bits);
                    int b = w * 64 + bit_in_w;
                    uint64_t *sb = slice + (size_t)b * (size_t)nw;
                    for (int ww = w; ww < nw; ww++) {
                        sb[ww] ^= u[ww];
                    }
                    bits &= bits - 1;
                }
            }
        }

        /* Compare upper triangle (c >= b) against exact GF(2^m) multiplication tensor */
        for (int b = a; b < n; b++) {
            const uint64_t *sb = slice + (size_t)b * (size_t)nw;
            const uint64_t *exp = NULL;
            if (a < m && b >= m && b < 2 * m) {
                exp = pow_t_c + (size_t)(a + (b - m)) * (size_t)nw;
            }
            int bw = b / 64;
            uint64_t bmask = ~((UINT64_C(1) << (b % 64)) - 1);
            for (int ww = bw; ww < nw; ww++) {
                uint64_t got = sb[ww];
                uint64_t want = exp ? exp[ww] : 0;
                if (ww == bw) {
                    got &= bmask;
                    want &= bmask;
                }
                if (got != want) {
                    fprintf(stderr, "MISMATCH at a=%d b=%d word=%d got=%016" PRIx64 " want=%016" PRIx64 "\n",
                            a, b, ww, got, want);
                    return 2;
                }
            }
            checked_triples += (uint64_t)(n - b);
        }
    }

    printf("{\"passed\": true, \"m\": %d, \"n\": %d, \"t_count\": %d, \"checked_triples\": %" PRIu64 "}\n",
           m, n, r, checked_triples);
    free(slice);
    free(pow_t_c);
    free(pow_t);
    free(facs);
    return 0;
}
