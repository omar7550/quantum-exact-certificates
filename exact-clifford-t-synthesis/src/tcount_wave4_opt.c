/*
 * tcount_wave4_opt.c - Next-generation strict-UBSan exact zero-float T-count optimizer (Wave 4).
 *
 * Supports n <= 64 coordinates (uint64_t columns) and r <= 320 factors (5x uint64_t rows),
 * with specialized register-packed 2-word (r <= 128) and 3-word (r <= 192) TODD nullspace kernels.
 *
 * Algorithmic upgrades over Wave 3:
 *   1. Full-signature TODD (padded-0 + pair shifts) with complete coset sampling and
 *      generalized 3-column / random-z neutral/+2/+4 TODD basin-hopping.
 *   2. Bounded heuristic 4-dimensional affine-flat reduction (RM(n-4, n) weight-16 codewords)
 *      and bounded heuristic Kasami-Tokura weight-24 RM(n-4, n) codeword search (two 4-flats
 *      meeting in a 2-plane: 6 cosets of a 2-plane via XOR-keyed heavy triple matching; capped at
 *      36 pairs per repeated difference group and top 20 coset buckets for weight-24, skipping
 *      weight-24 once a weight-16 reduction is found). Exact exhaustive exclusion for C_11 is
 *      performed separately by scripts/tcount_exhaust.c.
 *   3. Destructive Large Neighborhood Search (sub-tensor ruin-and-recreate on clusters of size
 *      12..26 factors): ruins a coordinate/XOR/random sub-tensor A subset U, applies deep
 *      collision-guided perturbations + local descent on A alone, re-merges A' ^ (U \ A), and
 *      descends globally.
 *   4. Multi-start diverse elite pool (supports loading multiple initial factor sets from input)
 *      + deep Iterated Local Search / Simulated Annealing walks + pure-cubic shift restarts.
 *   5. Independent exact full-signature 3-tensor verification before updating global best or
 *      writing output.
 *
 * Build (strict UBSan):
 *   gcc -std=c11 -pedantic-errors -O3 -Wall -Wextra -Werror -DNDEBUG \
 *       -fsanitize=undefined -fno-sanitize-recover=all \
 *       -pthread scripts/tcount_wave4_opt.c -o tcount_w4_opt
 *
 * Usage:
 *   tcount_w4_opt <input_file> <output_file> <seconds> <threads> <seed> [mode]
 *     mode: 0 = general full-signature LNS (default), 1 = pure-cubic enhanced LNS
 *
 * Input format:
 *   One or more factor sets concatenated:
 *     <n> <r>
 *     <r lines of decimal uint64 factors>
 *   (All factor sets must share the same signature tensor; verified on load.)
 */

#define _POSIX_C_SOURCE 200809L

#include <inttypes.h>
#include <pthread.h>
#include <stdatomic.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define MAX_N 64
#define MAX_R 320
#define ROW_WORDS 5
#define POOL_CAP 16
#define MAX_INIT_SETS 16

typedef struct {
    uint64_t w[ROW_WORDS];
} RowBits;

typedef struct {
    int n;
    int r;
    uint64_t col[MAX_R];
} FactorSet;

typedef struct {
    int n;
    uint64_t tri[MAX_N][MAX_N];
    int is_pure_cubic;
} RefTensor;

/* --- Fast deterministic xoshiro256** PRNG ---------------------------------------------------- */

typedef struct {
    uint64_t s[4];
} Rng;

static uint64_t splitmix64(uint64_t *x) {
    uint64_t z = (*x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

static void rng_seed(Rng *rng, uint64_t seed) {
    uint64_t x = seed + 0x243f6a8885a308d3ULL;
    for (int i = 0; i < 4; ++i) {
        rng->s[i] = splitmix64(&x);
    }
}

static inline uint64_t rotl64(uint64_t x, int k) {
    return (x << k) | (x >> (64 - k));
}

static inline uint64_t rng_next(Rng *rng) {
    const uint64_t res = rotl64(rng->s[1] * 5ULL, 7) * 9ULL;
    const uint64_t t = rng->s[1] << 17;
    rng->s[2] ^= rng->s[0];
    rng->s[3] ^= rng->s[1];
    rng->s[1] ^= rng->s[2];
    rng->s[0] ^= rng->s[3];
    rng->s[2] ^= t;
    rng->s[3] = rotl64(rng->s[3], 45);
    return res;
}

static inline int rng_int(Rng *rng, int bound) {
    return (int)(rng_next(rng) % (uint64_t)bound);
}

static double wall_seconds(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

/* --- Factor set canonicalization, hashing & exact tensor verification ------------------------ */

static int cmp_u64(const void *a, const void *b) {
    uint64_t x = *(const uint64_t *)a;
    uint64_t y = *(const uint64_t *)b;
    return (x > y) - (x < y);
}

static void canonicalize(FactorSet *fs) {
    if (fs->r <= 0) {
        fs->r = 0;
        return;
    }
    qsort(fs->col, (size_t)fs->r, sizeof(uint64_t), cmp_u64);
    int out = 0;
    int i = 0;
    while (i < fs->r) {
        uint64_t v = fs->col[i];
        if (v == 0ULL) {
            i++;
            continue;
        }
        int j = i + 1;
        while (j < fs->r && fs->col[j] == v) {
            j++;
        }
        if ((j - i) & 1) {
            fs->col[out++] = v;
        }
        i = j;
    }
    fs->r = out;
}

static uint64_t hash_factorset(const FactorSet *fs) {
    uint64_t h = (uint64_t)fs->r * 0x9e3779b97f4a7c15ULL;
    for (int i = 0; i < fs->r; ++i) {
        uint64_t x = fs->col[i] ^ (uint64_t)i;
        h ^= splitmix64(&x);
        h = rotl64(h, 13) * 0xbf58476d1ce4e5b9ULL;
    }
    return h;
}

static void compute_tensor(const FactorSet *fs, RefTensor *ref) {
    ref->n = fs->n;
    memset(ref->tri, 0, sizeof(ref->tri));
    for (int t = 0; t < fs->r; ++t) {
        uint64_t u = fs->col[t];
        uint64_t m1 = u;
        while (m1) {
            int a = __builtin_ctzll(m1);
            m1 &= m1 - 1ULL;
            uint64_t m2 = u;
            while (m2) {
                int b = __builtin_ctzll(m2);
                m2 &= m2 - 1ULL;
                ref->tri[a][b] ^= u;
            }
        }
    }
    int pure = 1;
    for (int a = 0; a < fs->n; ++a) {
        if (ref->tri[a][a] != 0ULL) {
            pure = 0;
            break;
        }
    }
    ref->is_pure_cubic = pure;
}

static int verify_exact(const FactorSet *fs, const RefTensor *ref) {
    if (fs->n != ref->n || fs->r < 0 || fs->r > MAX_R) {
        return 0;
    }
    for (int i = 0; i < fs->r; ++i) {
        if (fs->col[i] == 0ULL) {
            return 0;
        }
        if (fs->n < 64 && (fs->col[i] >> fs->n) != 0ULL) {
            return 0;
        }
        for (int j = i + 1; j < fs->r; ++j) {
            if (fs->col[i] == fs->col[j]) {
                return 0;
            }
        }
    }
    RefTensor cand;
    compute_tensor(fs, &cand);
    for (int a = 0; a < ref->n; ++a) {
        for (int b = a; b < ref->n; ++b) {
            if (cand.tri[a][b] != ref->tri[a][b]) {
                return 0;
            }
        }
    }
    return 1;
}

/* --- Bitset helpers for rows of length r <= 320 ---------------------------------------------- */

static inline int row_words(int r) {
    return (r + 63) >> 6;
}

static inline void rb_zero(RowBits *a, int nw) {
    for (int w = 0; w < nw; ++w) a->w[w] = 0ULL;
}

static inline void rb_xor(RowBits *dst, const RowBits *src, int nw) {
    for (int w = 0; w < nw; ++w) dst->w[w] ^= src->w[w];
}

static inline void rb_and(RowBits *dst, const RowBits *a, const RowBits *b, int nw) {
    for (int w = 0; w < nw; ++w) dst->w[w] = a->w[w] & b->w[w];
}

static inline int rb_first_bit(const RowBits *a, int nw) {
    for (int w = 0; w < nw; ++w) {
        if (a->w[w]) {
            return (w << 6) + __builtin_ctzll(a->w[w]);
        }
    }
    return -1;
}

static inline int rb_get(const RowBits *a, int idx) {
    return (int)((a->w[idx >> 6] >> (idx & 63)) & 1ULL);
}

static inline void rb_set(RowBits *a, int idx) {
    a->w[idx >> 6] |= (1ULL << (idx & 63));
}

static inline int rb_popcount(const RowBits *a, int nw) {
    int s = 0;
    for (int w = 0; w < nw; ++w) {
        s += __builtin_popcountll(a->w[w]);
    }
    return s;
}

/* --- Pivot-compressed full-nullspace TODD kernel --------------------------------------------- */

typedef struct {
    RowBits basis[MAX_R];
    int dim;
} Nullspace;

static void build_rows(const FactorSet *fs, RowBits P_row[MAX_N]) {
    int nw = row_words(fs->r);
    for (int i = 0; i < fs->n; ++i) {
        rb_zero(&P_row[i], nw);
    }
    for (int t = 0; t < fs->r; ++t) {
        uint64_t u = fs->col[t];
        int w = t >> 6;
        uint64_t bit = 1ULL << (t & 63);
        while (u) {
            int i = __builtin_ctzll(u);
            u &= u - 1ULL;
            P_row[i].w[w] |= bit;
        }
    }
}

/* Fast register-packed nullspace kernel for r <= 128 (2x uint64_t), popcount-sorted Q */
static void todd_nullspace_128(
    const RowBits P_row[MAX_N],
    int n,
    int r,
    uint64_t z,
    Nullspace *ns
) {
    int p = __builtin_ctzll(z);
    uint64_t pp0 = P_row[p].w[0];
    uint64_t pp1 = P_row[p].w[1];

    uint64_t q0[MAX_N], q1[MAX_N];
    int qpc[MAX_N];
    int m = 0;
    for (int i = 0; i < n; ++i) {
        if (i == p) continue;
        uint64_t mask = -((z >> i) & 1ULL);
        uint64_t a0 = P_row[i].w[0] ^ (mask & pp0);
        uint64_t a1 = P_row[i].w[1] ^ (mask & pp1);
        if ((a0 | a1) != 0ULL) {
            q0[m] = a0;
            q1[m] = a1;
            qpc[m] = __builtin_popcountll(a0) + __builtin_popcountll(a1);
            m++;
        }
    }

    /* Insertion sort Q by popcount descending so dense intersections hit rank==r fast! */
    for (int i = 1; i < m; ++i) {
        uint64_t t0 = q0[i], t1 = q1[i];
        int tp = qpc[i];
        int j = i - 1;
        while (j >= 0 && qpc[j] < tp) {
            q0[j + 1] = q0[j];
            q1[j + 1] = q1[j];
            qpc[j + 1] = qpc[j];
            j--;
        }
        q0[j + 1] = t0;
        q1[j + 1] = t1;
        qpc[j + 1] = tp;
    }

    uint64_t piv0[128], piv1[128];
    uint64_t occ0 = 0ULL, occ1 = 0ULL;
    int rank = 0;

    for (int i = 0; i < m && rank < r; ++i) {
        uint64_t v0 = q0[i], v1 = q1[i];
        while (v0) {
            int lead = __builtin_ctzll(v0);
            uint64_t bit = 1ULL << lead;
            if (!(occ0 & bit)) {
                piv0[lead] = v0;
                piv1[lead] = v1;
                occ0 |= bit;
                rank++;
                goto lin128_done;
            }
            v0 ^= piv0[lead];
            v1 ^= piv1[lead];
        }
        while (v1) {
            int lead = __builtin_ctzll(v1);
            uint64_t bit = 1ULL << lead;
            if (!(occ1 & bit)) {
                piv0[64 + lead] = 0ULL;
                piv1[64 + lead] = v1;
                occ1 |= bit;
                rank++;
                goto lin128_done;
            }
            v1 ^= piv1[64 + lead];
        }
    lin128_done:;
    }

    for (int i = 0; i < m && rank < r; ++i) {
        uint64_t qi0 = q0[i], qi1 = q1[i];
        for (int j = i + 1; j < m && rank < r; ++j) {
            uint64_t v0 = qi0 & q0[j];
            uint64_t v1 = qi1 & q1[j];
            if ((v0 | v1) == 0ULL) continue;
            while (v0) {
                int lead = __builtin_ctzll(v0);
                uint64_t bit = 1ULL << lead;
                if (!(occ0 & bit)) {
                    piv0[lead] = v0;
                    piv1[lead] = v1;
                    occ0 |= bit;
                    rank++;
                    goto quad128_done;
                }
                v0 ^= piv0[lead];
                v1 ^= piv1[lead];
            }
            while (v1) {
                int lead = __builtin_ctzll(v1);
                uint64_t bit = 1ULL << lead;
                if (!(occ1 & bit)) {
                    piv0[64 + lead] = 0ULL;
                    piv1[64 + lead] = v1;
                    occ1 |= bit;
                    rank++;
                    goto quad128_done;
                }
                v1 ^= piv1[64 + lead];
            }
        quad128_done:;
        }
    }

    if (rank == r) {
        ns->dim = 0;
        return;
    }

    for (int c = r - 1; c >= 0; --c) {
        int is_occ = (c < 64) ? (int)((occ0 >> c) & 1ULL) : (int)((occ1 >> (c - 64)) & 1ULL);
        if (!is_occ) continue;
        uint64_t pc0 = piv0[c], pc1 = piv1[c];
        if (c < 64) {
            uint64_t bit = 1ULL << c;
            for (int k = 0; k < c; ++k) {
                if (((occ0 >> k) & 1ULL) && (piv0[k] & bit)) {
                    piv0[k] ^= pc0;
                    piv1[k] ^= pc1;
                }
            }
        } else {
            uint64_t bit = 1ULL << (c - 64);
            for (int k = 0; k < 64; ++k) {
                if (((occ0 >> k) & 1ULL) && (piv1[k] & bit)) {
                    piv1[k] ^= pc1;
                }
            }
            for (int k = 64; k < c; ++k) {
                if (((occ1 >> (k - 64)) & 1ULL) && (piv1[k] & bit)) {
                    piv1[k] ^= pc1;
                }
            }
        }
    }

    int dim = 0;
    for (int f = 0; f < r; ++f) {
        int is_occ = (f < 64) ? (int)((occ0 >> f) & 1ULL) : (int)((occ1 >> (f - 64)) & 1ULL);
        if (is_occ) continue;
        uint64_t b0 = 0ULL, b1 = 0ULL;
        if (f < 64) {
            b0 |= 1ULL << f;
            uint64_t fbit = 1ULL << f;
            for (int c = 0; c < f; ++c) {
                if (((occ0 >> c) & 1ULL) && (piv0[c] & fbit)) {
                    b0 |= 1ULL << c;
                }
            }
        } else {
            b1 |= 1ULL << (f - 64);
            uint64_t fbit = 1ULL << (f - 64);
            for (int c = 0; c < 64; ++c) {
                if (((occ0 >> c) & 1ULL) && (piv1[c] & fbit)) {
                    b0 |= 1ULL << c;
                }
            }
            for (int c = 64; c < f; ++c) {
                if (((occ1 >> (c - 64)) & 1ULL) && (piv1[c] & fbit)) {
                    b1 |= 1ULL << (c - 64);
                }
            }
        }
        ns->basis[dim].w[0] = b0;
        ns->basis[dim].w[1] = b1;
        ns->basis[dim].w[2] = 0ULL;
        ns->basis[dim].w[3] = 0ULL;
        ns->basis[dim].w[4] = 0ULL;
        dim++;
    }
    ns->dim = dim;
}

/* Fast register-packed nullspace kernel for r <= 192 (3x uint64_t), popcount-sorted Q */
static void todd_nullspace_192(
    const RowBits P_row[MAX_N],
    int n,
    int r,
    uint64_t z,
    Nullspace *ns
) {
    int p = __builtin_ctzll(z);
    uint64_t pp0 = P_row[p].w[0];
    uint64_t pp1 = P_row[p].w[1];
    uint64_t pp2 = P_row[p].w[2];

    uint64_t q0[MAX_N], q1[MAX_N], q2[MAX_N];
    int qpc[MAX_N];
    int m = 0;
    for (int i = 0; i < n; ++i) {
        if (i == p) continue;
        uint64_t mask = -((z >> i) & 1ULL);
        uint64_t a0 = P_row[i].w[0] ^ (mask & pp0);
        uint64_t a1 = P_row[i].w[1] ^ (mask & pp1);
        uint64_t a2 = P_row[i].w[2] ^ (mask & pp2);
        if ((a0 | a1 | a2) != 0ULL) {
            q0[m] = a0;
            q1[m] = a1;
            q2[m] = a2;
            qpc[m] = __builtin_popcountll(a0) + __builtin_popcountll(a1) + __builtin_popcountll(a2);
            m++;
        }
    }

    for (int i = 1; i < m; ++i) {
        uint64_t t0 = q0[i], t1 = q1[i], t2 = q2[i];
        int tp = qpc[i];
        int j = i - 1;
        while (j >= 0 && qpc[j] < tp) {
            q0[j + 1] = q0[j]; q1[j + 1] = q1[j]; q2[j + 1] = q2[j];
            qpc[j + 1] = qpc[j];
            j--;
        }
        q0[j + 1] = t0; q1[j + 1] = t1; q2[j + 1] = t2; qpc[j + 1] = tp;
    }

    uint64_t piv0[192], piv1[192], piv2[192];
    uint64_t occ0 = 0ULL, occ1 = 0ULL, occ2 = 0ULL;
    int rank = 0;

    for (int i = 0; i < m && rank < r; ++i) {
        uint64_t v0 = q0[i], v1 = q1[i], v2 = q2[i];
        while (v0) {
            int lead = __builtin_ctzll(v0);
            uint64_t bit = 1ULL << lead;
            if (!(occ0 & bit)) {
                piv0[lead] = v0; piv1[lead] = v1; piv2[lead] = v2;
                occ0 |= bit; rank++; goto lin192_done;
            }
            v0 ^= piv0[lead]; v1 ^= piv1[lead]; v2 ^= piv2[lead];
        }
        while (v1) {
            int lead = __builtin_ctzll(v1);
            uint64_t bit = 1ULL << lead;
            if (!(occ1 & bit)) {
                piv0[64 + lead] = 0ULL; piv1[64 + lead] = v1; piv2[64 + lead] = v2;
                occ1 |= bit; rank++; goto lin192_done;
            }
            v1 ^= piv1[64 + lead]; v2 ^= piv2[64 + lead];
        }
        while (v2) {
            int lead = __builtin_ctzll(v2);
            uint64_t bit = 1ULL << lead;
            if (!(occ2 & bit)) {
                piv0[128 + lead] = 0ULL; piv1[128 + lead] = 0ULL; piv2[128 + lead] = v2;
                occ2 |= bit; rank++; goto lin192_done;
            }
            v2 ^= piv2[128 + lead];
        }
    lin192_done:;
    }

    for (int i = 0; i < m && rank < r; ++i) {
        uint64_t qi0 = q0[i], qi1 = q1[i], qi2 = q2[i];
        for (int j = i + 1; j < m && rank < r; ++j) {
            uint64_t v0 = qi0 & q0[j];
            uint64_t v1 = qi1 & q1[j];
            uint64_t v2 = qi2 & q2[j];
            if ((v0 | v1 | v2) == 0ULL) continue;
            while (v0) {
                int lead = __builtin_ctzll(v0);
                uint64_t bit = 1ULL << lead;
                if (!(occ0 & bit)) {
                    piv0[lead] = v0; piv1[lead] = v1; piv2[lead] = v2;
                    occ0 |= bit; rank++; goto quad192_done;
                }
                v0 ^= piv0[lead]; v1 ^= piv1[lead]; v2 ^= piv2[lead];
            }
            while (v1) {
                int lead = __builtin_ctzll(v1);
                uint64_t bit = 1ULL << lead;
                if (!(occ1 & bit)) {
                    piv0[64 + lead] = 0ULL; piv1[64 + lead] = v1; piv2[64 + lead] = v2;
                    occ1 |= bit; rank++; goto quad192_done;
                }
                v1 ^= piv1[64 + lead]; v2 ^= piv2[64 + lead];
            }
            while (v2) {
                int lead = __builtin_ctzll(v2);
                uint64_t bit = 1ULL << lead;
                if (!(occ2 & bit)) {
                    piv0[128 + lead] = 0ULL; piv1[128 + lead] = 0ULL; piv2[128 + lead] = v2;
                    occ2 |= bit; rank++; goto quad192_done;
                }
                v2 ^= piv2[128 + lead];
            }
        quad192_done:;
        }
    }

    if (rank == r) {
        ns->dim = 0;
        return;
    }

    uint64_t occ[3] = {occ0, occ1, occ2};
    for (int c = r - 1; c >= 0; --c) {
        if (!((occ[c >> 6] >> (c & 63)) & 1ULL)) continue;
        uint64_t pc0 = piv0[c], pc1 = piv1[c], pc2 = piv2[c];
        int cw = c >> 6;
        uint64_t cbit = 1ULL << (c & 63);
        for (int k = 0; k < c; ++k) {
            if (!((occ[k >> 6] >> (k & 63)) & 1ULL)) continue;
            uint64_t test = (cw == 0) ? piv0[k] : (cw == 1 ? piv1[k] : piv2[k]);
            if (test & cbit) {
                piv0[k] ^= pc0;
                piv1[k] ^= pc1;
                piv2[k] ^= pc2;
            }
        }
    }

    int dim = 0;
    for (int f = 0; f < r; ++f) {
        if ((occ[f >> 6] >> (f & 63)) & 1ULL) continue;
        uint64_t b[3] = {0ULL, 0ULL, 0ULL};
        int fw = f >> 6;
        uint64_t fbit = 1ULL << (f & 63);
        b[fw] |= fbit;
        for (int c = 0; c < f; ++c) {
            if (!((occ[c >> 6] >> (c & 63)) & 1ULL)) continue;
            uint64_t test = (fw == 0) ? piv0[c] : (fw == 1 ? piv1[c] : piv2[c]);
            if (test & fbit) {
                b[c >> 6] |= 1ULL << (c & 63);
            }
        }
        ns->basis[dim].w[0] = b[0];
        ns->basis[dim].w[1] = b[1];
        ns->basis[dim].w[2] = b[2];
        ns->basis[dim].w[3] = 0ULL;
        ns->basis[dim].w[4] = 0ULL;
        dim++;
    }
    ns->dim = dim;
}

static void todd_nullspace(
    const RowBits P_row[MAX_N],
    int n,
    int r,
    uint64_t z,
    Nullspace *ns
) {
    if (r <= 128) {
        todd_nullspace_128(P_row, n, r, z, ns);
        return;
    }
    if (r <= 192) {
        todd_nullspace_192(P_row, n, r, z, ns);
        return;
    }
    int nw = row_words(r);
    int p = __builtin_ctzll(z);

    RowBits Q[MAX_N];
    int qpc[MAX_N];
    int m = 0;
    for (int i = 0; i < n; ++i) {
        if (i == p) continue;
        Q[m] = P_row[i];
        if ((z >> i) & 1ULL) {
            rb_xor(&Q[m], &P_row[p], nw);
        }
        int pc = rb_popcount(&Q[m], nw);
        if (pc > 0) {
            qpc[m] = pc;
            m++;
        }
    }

    for (int i = 1; i < m; ++i) {
        RowBits tq = Q[i];
        int tp = qpc[i];
        int j = i - 1;
        while (j >= 0 && qpc[j] < tp) {
            Q[j + 1] = Q[j];
            qpc[j + 1] = qpc[j];
            j--;
        }
        Q[j + 1] = tq;
        qpc[j + 1] = tp;
    }

    RowBits piv_row[MAX_R];
    int has_piv[MAX_R];
    memset(has_piv, 0, sizeof(int) * (size_t)r);
    int rank = 0;

    for (int i = 0; i < m && rank < r; ++i) {
        RowBits v = Q[i];
        while (1) {
            int lead = rb_first_bit(&v, nw);
            if (lead < 0) break;
            if (!has_piv[lead]) {
                piv_row[lead] = v;
                has_piv[lead] = 1;
                rank++;
                break;
            }
            rb_xor(&v, &piv_row[lead], nw);
        }
    }

    for (int i = 0; i < m && rank < r; ++i) {
        for (int j = i + 1; j < m && rank < r; ++j) {
            RowBits v;
            uint64_t any = 0ULL;
            for (int w = 0; w < nw; ++w) {
                v.w[w] = Q[i].w[w] & Q[j].w[w];
                any |= v.w[w];
            }
            if (!any) continue;
            while (1) {
                int lead = rb_first_bit(&v, nw);
                if (lead < 0) break;
                if (!has_piv[lead]) {
                    piv_row[lead] = v;
                    has_piv[lead] = 1;
                    rank++;
                    break;
                }
                rb_xor(&v, &piv_row[lead], nw);
            }
        }
    }

    if (rank == r) {
        ns->dim = 0;
        return;
    }

    for (int c = r - 1; c >= 0; --c) {
        if (!has_piv[c]) continue;
        for (int k = c - 1; k >= 0; --k) {
            if (has_piv[k] && rb_get(&piv_row[k], c)) {
                rb_xor(&piv_row[k], &piv_row[c], nw);
            }
        }
    }

    int dim = 0;
    for (int f = 0; f < r; ++f) {
        if (has_piv[f]) continue;
        RowBits b;
        rb_zero(&b, nw);
        rb_set(&b, f);
        for (int c = 0; c < f; ++c) {
            if (has_piv[c] && rb_get(&piv_row[c], f)) {
                rb_set(&b, c);
            }
        }
        ns->basis[dim++] = b;
    }
    ns->dim = dim;
}

static int apply_todd_move(const FactorSet *fs, uint64_t z, const RowBits *y, FactorSet *dst) {
    int nw = row_words(fs->r);
    int wt = rb_popcount(y, nw);
    if (fs->r + (wt & 1) > MAX_R) {
        return MAX_R + 1;
    }
    FactorSet tmp;
    tmp.n = fs->n;
    tmp.r = fs->r;
    for (int t = 0; t < fs->r; ++t) {
        uint64_t u = fs->col[t];
        if (rb_get(y, t)) {
            u ^= z;
        }
        tmp.col[t] = u;
    }
    if (wt & 1) {
        tmp.col[tmp.r++] = z;
    }
    canonicalize(&tmp);
    if (dst) {
        *dst = tmp;
    }
    return tmp.r;
}

typedef struct {
    uint64_t z;
    int16_t a;
    int16_t b;
} ZPair;

static int cmp_zpair(const void *x, const void *y) {
    uint64_t zx = ((const ZPair *)x)->z;
    uint64_t zy = ((const ZPair *)y)->z;
    return (zx > zy) - (zx < zy);
}

/* Greedy randomized-order TODD descent with exact z-deduplication and active-nullspace capture */
static int todd_step_once_ex(
    FactorSet *fs,
    Rng *rng,
    uint64_t *active_z,
    int max_active_z,
    int *n_active_z,
    double deadline
) {
    if (n_active_z) *n_active_z = 0;
    int r = fs->r;
    if (r <= 1) return 0;
    RowBits P_row[MAX_N];
    build_rows(fs, P_row);

    int np_max = r * (r + 1) / 2;
    ZPair *zps = (ZPair *)malloc((size_t)np_max * sizeof(ZPair));
    if (!zps) return 0;

    int np = 0;
    for (int a = 0; a < r; ++a) {
        zps[np].z = fs->col[a];
        zps[np].a = (int16_t)a;
        zps[np].b = -1;
        np++;
        for (int b = a + 1; b < r; ++b) {
            uint64_t z = fs->col[a] ^ fs->col[b];
            if (z != 0ULL) {
                zps[np].z = z;
                zps[np].a = (int16_t)a;
                zps[np].b = (int16_t)b;
                np++;
            }
        }
    }
    qsort(zps, (size_t)np, sizeof(ZPair), cmp_zpair);

    /* Identify unique-z groups and shuffle group order */
    int *g_start = (int *)malloc((size_t)(np + 1) * sizeof(int));
    int *g_order = (int *)malloc((size_t)(np + 1) * sizeof(int));
    if (!g_start || !g_order) {
        free(zps); free(g_start); free(g_order);
        return 0;
    }
    int ng = 0;
    for (int i = 0; i < np; ) {
        g_start[ng] = i;
        uint64_t zv = zps[i].z;
        while (i < np && zps[i].z == zv) i++;
        ng++;
    }
    g_start[ng] = np;
    for (int g = 0; g < ng; ++g) g_order[g] = g;
    for (int g = ng - 1; g > 0; --g) {
        int j = rng_int(rng, g + 1);
        int tmp = g_order[g]; g_order[g] = g_order[j]; g_order[j] = tmp;
    }

    int nw = row_words(r);
    Nullspace ns;
    int improved = 0;

    for (int gi = 0; gi < ng; ++gi) {
        if (r > 180 && gi >= 3000) break;
        if (deadline > 0.0 && (gi & 63) == 0 && wall_seconds() >= deadline) break;
        int g = g_order[gi];
        int s0 = g_start[g];
        int s1 = g_start[g + 1];
        uint64_t z = zps[s0].z;

        todd_nullspace(P_row, fs->n, r, z, &ns);
        if (ns.dim == 0) continue;

        if (active_z && n_active_z && *n_active_z < max_active_z) {
            active_z[(*n_active_z)++] = z;
        }

        int best_r = r;
        FactorSet best_fs;

        /* Check each pair (a, b) in this z-group */
        for (int pi = s0; pi < s1; ++pi) {
            int a = zps[pi].a;
            int b = zps[pi].b;

            int piv_idx = -1;
            for (int k = 0; k < ns.dim; ++k) {
                int ok = (b < 0) ? rb_get(&ns.basis[k], a) : (rb_get(&ns.basis[k], a) ^ rb_get(&ns.basis[k], b));
                if (ok) {
                    piv_idx = k;
                    break;
                }
            }
            if (piv_idx < 0) continue;

            RowBits v_piv = ns.basis[piv_idx];
            RowBits hom[MAX_R];
            int hdim = 0;
            for (int k = 0; k < ns.dim; ++k) {
                if (k == piv_idx) continue;
                RowBits v = ns.basis[k];
                int hit = (b < 0) ? rb_get(&v, a) : (rb_get(&v, a) ^ rb_get(&v, b));
                if (hit) {
                    rb_xor(&v, &v_piv, nw);
                }
                hom[hdim++] = v;
            }

            if (rb_popcount(&v_piv, nw) & 1) {
                for (int k = 0; k < hdim; ++k) {
                    if (rb_popcount(&hom[k], nw) & 1) {
                        rb_xor(&v_piv, &hom[k], nw);
                        break;
                    }
                }
            }

            int samples = (hdim == 0) ? 1 : (hdim <= 3 ? (1 << hdim) : 16);
            for (int s = 0; s < samples; ++s) {
                RowBits y = v_piv;
                if (s > 0) {
                    if (hdim <= 3) {
                        for (int k = 0; k < hdim; ++k) {
                            if ((s >> k) & 1) rb_xor(&y, &hom[k], nw);
                        }
                    } else {
                        for (int k = 0; k < hdim; ++k) {
                            if (rng_next(rng) & 1ULL) rb_xor(&y, &hom[k], nw);
                        }
                        if ((rb_popcount(&y, nw) & 1) && (s & 1)) {
                            for (int k = 0; k < hdim; ++k) {
                                if (rb_popcount(&hom[k], nw) & 1) {
                                    rb_xor(&y, &hom[k], nw);
                                    break;
                                }
                            }
                        }
                    }
                }
                FactorSet cand;
                int nr = apply_todd_move(fs, z, &y, &cand);
                if (nr < best_r) {
                    best_r = nr;
                    best_fs = cand;
                }
            }
        }
        if (best_r < r) {
            *fs = best_fs;
            improved = 1;
            break;
        }
    }

    free(zps);
    free(g_start);
    free(g_order);
    return improved;
}

/* --- Bounded heuristic 4-flat (weight-16) and Kasami-Tokura weight-24 RM(n-4, n) search ------ */

typedef struct {
    uint64_t diff;
    uint16_t i;
    uint16_t j;
} PairDiff;

static int cmp_pairdiff(const void *a, const void *b) {
    uint64_t da = ((const PairDiff *)a)->diff;
    uint64_t db = ((const PairDiff *)b)->diff;
    return (da > db) - (da < db);
}

typedef struct {
    uint64_t rep;
    uint8_t cnt;
} CosetBucket;

static int cmp_bucket_desc(const void *a, const void *b) {
    const CosetBucket *x = (const CosetBucket *)a;
    const CosetBucket *y = (const CosetBucket *)b;
    /* Effective weight: zero coset gets +0.5 bonus (break ties for zero) */
    int wx = (int)x->cnt * 2 + (x->rep == 0ULL ? 1 : 0);
    int wy = (int)y->cnt * 2 + (y->rep == 0ULL ? 1 : 0);
    if (wx != wy) return (wy > wx) - (wy < wx);
    return (x->rep > y->rep) - (x->rep < y->rep);
}

typedef struct {
    uint64_t base;
    uint64_t d1, d2, d3, d4;
    int delta;
} Flat4Move;

typedef struct {
    uint64_t e1, e2;
    uint64_t r[6];
    int delta;
} W24Move;

typedef struct {
    uint64_t key;
    uint8_t a, b, c;
    uint8_t eff_wt; /* 2*(cnt_a+cnt_b+cnt_c) + has_zero */
} TripleKey;

static int cmp_triplekey(const void *a, const void *b) {
    const TripleKey *x = (const TripleKey *)a;
    const TripleKey *y = (const TripleKey *)b;
    if (x->key != y->key) return (x->key > y->key) - (x->key < y->key);
    return (y->eff_wt > x->eff_wt) - (y->eff_wt < x->eff_wt);
}

static void apply_flat4(FactorSet *fs, uint64_t base, uint64_t d1, uint64_t d2, uint64_t d3, uint64_t d4) {
    uint64_t pts[16];
    pts[0] = base;
    pts[1] = base ^ d1;
    for (int i = 0; i < 2; ++i) pts[2 + i] = pts[i] ^ d2;
    for (int i = 0; i < 4; ++i) pts[4 + i] = pts[i] ^ d3;
    for (int i = 0; i < 8; ++i) pts[8 + i] = pts[i] ^ d4;

    if (fs->r + 16 > MAX_R) return;
    for (int i = 0; i < 16; ++i) {
        if (pts[i] != 0ULL) {
            fs->col[fs->r++] = pts[i];
        }
    }
    canonicalize(fs);
}

static void apply_w24(FactorSet *fs, const W24Move *m) {
    if (fs->r + 24 > MAX_R) return;
    uint64_t p[4] = {0ULL, m->e1, m->e2, m->e1 ^ m->e2};
    for (int k = 0; k < 6; ++k) {
        uint64_t base = m->r[k];
        for (int j = 0; j < 4; ++j) {
            uint64_t pt = base ^ p[j];
            if (pt != 0ULL) {
                fs->col[fs->r++] = pt;
            }
        }
    }
    canonicalize(fs);
}

static int lin_indep_4(uint64_t d1, uint64_t d2, uint64_t d3, uint64_t d4) {
    uint64_t v[4] = {d1, d2, d3, d4};
    uint64_t b[4] = {0, 0, 0, 0};
    int nb = 0;
    for (int i = 0; i < 4; ++i) {
        uint64_t x = v[i];
        for (int j = 0; j < nb; ++j) {
            int p = __builtin_ctzll(b[j]);
            if ((x >> p) & 1ULL) x ^= b[j];
        }
        if (x == 0ULL) return 0;
        b[nb++] = x;
    }
    return 1;
}

/*
 * Bounded heuristic search for 4-flats (weight 16) and Kasami-Tokura weight-24 moves over
 * 2-planes generated by repeated pair differences (capped at 36 pairs per difference group and
 * top 20 coset buckets for weight-24; skips weight-24 after a weight-16 improvement is found).
 * Checks wall-clock deadline inside the search loops when deadline > 0.0.
 * Returns 1 if a strict reduction (4-flat or weight-24) was applied to fs.
 */
static int search_rm_flats(
    FactorSet *fs,
    int do_w24,
    Flat4Move *near4,
    int max_near4,
    int *n_near4,
    W24Move *near24,
    int max_near24,
    int *n_near24,
    double deadline
) {
    if (n_near4) *n_near4 = 0;
    if (n_near24) *n_near24 = 0;
    int r = fs->r;
    if (r < 6 || fs->n < 4) return 0;

    int max_pairs = r * (r - 1) / 2;
    PairDiff *pairs = (PairDiff *)malloc((size_t)max_pairs * sizeof(PairDiff));
    if (!pairs) return 0;
    int np = 0;
    for (int i = 0; i < r; ++i) {
        for (int j = i + 1; j < r; ++j) {
            pairs[np].diff = fs->col[i] ^ fs->col[j];
            pairs[np].i = (uint16_t)i;
            pairs[np].j = (uint16_t)j;
            np++;
        }
    }
    qsort(pairs, (size_t)np, sizeof(PairDiff), cmp_pairdiff);

    /* Deduplicate canonicalized 2-planes (e1, e2) via small open-addressed hash table */
    enum { PLANE_HT = 8192 };
    uint64_t ht_e1[PLANE_HT];
    uint64_t ht_e2[PLANE_HT];
    memset(ht_e1, 0, sizeof(ht_e1));

    int found_reduce4 = 0;
    int best_delta4 = 0;
    Flat4Move best_red4 = {0, 0, 0, 0, 0, 0};

    int found_reduce24 = 0;
    int best_delta24 = 0;
    W24Move best_red24;
    memset(&best_red24, 0, sizeof(best_red24));

    uint64_t reps[MAX_R];
    CosetBucket buckets[MAX_R + 1];
    TripleKey tkeys[1540]; /* C(22, 3) = 1540 */

    int p_start = 0;
    int deadline_hit = 0;
    while (p_start < np && !deadline_hit) {
        if (deadline > 0.0 && wall_seconds() >= deadline) {
            deadline_hit = 1;
            break;
        }
        int p_end = p_start + 1;
        while (p_end < np && pairs[p_end].diff == pairs[p_start].diff) {
            p_end++;
        }
        int grp = p_end - p_start;
        if (grp >= 2) {
            uint64_t d1 = pairs[p_start].diff;
            int b1 = __builtin_ctzll(d1);
            int limit_g = (grp > 36) ? 36 : grp;
            for (int x = 0; x < limit_g && !deadline_hit; ++x) {
                if (deadline > 0.0 && (x & 3) == 0 && wall_seconds() >= deadline) {
                    deadline_hit = 1;
                    break;
                }
                uint64_t a = fs->col[pairs[p_start + x].i];
                for (int y = x + 1; y < limit_g; ++y) {
                    uint64_t b = fs->col[pairs[p_start + y].i];
                    uint64_t d2 = a ^ b;
                    if (d2 == 0ULL || d2 == d1) continue;
                    uint64_t e1 = d1;
                    uint64_t e2 = ((d2 >> b1) & 1ULL) ? (d2 ^ e1) : d2;
                    if (e2 == 0ULL) continue;
                    int b2 = __builtin_ctzll(e2);
                    if ((e1 >> b2) & 1ULL) {
                        e1 ^= e2;
                    }
                    if (b2 < b1) {
                        uint64_t te = e1; e1 = e2; e2 = te;
                        int tb = b1; b1 = b2; b2 = tb;
                    }

                    /* Plane dedup */
                    uint64_t h = (e1 * 0x9e3779b97f4a7c15ULL) ^ (e2 * 0xbf58476d1ce4e5b9ULL);
                    uint32_t slot = (uint32_t)((h ^ (h >> 32)) & (PLANE_HT - 1));
                    int seen = 0;
                    for (int probe = 0; probe < 8; ++probe) {
                        uint32_t s = (slot + (uint32_t)probe) & (PLANE_HT - 1);
                        if (ht_e1[s] == 0ULL) {
                            ht_e1[s] = e1;
                            ht_e2[s] = e2;
                            break;
                        }
                        if (ht_e1[s] == e1 && ht_e2[s] == e2) {
                            seen = 1;
                            break;
                        }
                    }
                    /* Restore b1 for next loop iteration */
                    b1 = __builtin_ctzll(d1);
                    if (seen) continue;

                    int pb1 = __builtin_ctzll(e1);
                    int pb2 = __builtin_ctzll(e2);
                    for (int t = 0; t < r; ++t) {
                        uint64_t v = fs->col[t];
                        if ((v >> pb1) & 1ULL) v ^= e1;
                        if ((v >> pb2) & 1ULL) v ^= e2;
                        reps[t] = v;
                    }
                    qsort(reps, (size_t)r, sizeof(uint64_t), cmp_u64);

                    int nb = 0;
                    int has_zero_bucket = 0;
                    for (int t = 0; t < r; ) {
                        uint64_t rv = reps[t];
                        int t2 = t + 1;
                        while (t2 < r && reps[t2] == rv) t2++;
                        if (rv == 0ULL) has_zero_bucket = 1;
                        buckets[nb].rep = rv;
                        buckets[nb].cnt = (uint8_t)(t2 - t);
                        nb++;
                        t = t2;
                    }
                    if (!has_zero_bucket) {
                        buckets[nb].rep = 0ULL;
                        buckets[nb].cnt = 0;
                        nb++;
                    }

                    /* Sort buckets by effective weight descending for fast exact branch-and-bound! */
                    qsort(buckets, (size_t)nb, sizeof(CosetBucket), cmp_bucket_desc);

                    /* Build tiny 512-slot hash table mapping rep -> index in sorted buckets[] */
                    enum { BKT_HT = 512 };
                    uint64_t bht_key[BKT_HT];
                    int16_t bht_val[BKT_HT];
                    for (int s = 0; s < BKT_HT; ++s) bht_val[s] = -1;
                    for (int i = 0; i < nb; ++i) {
                        uint64_t rv = buckets[i].rep;
                        uint32_t sl = (uint32_t)(((rv * 0x9e3779b97f4a7c15ULL) >> 55) & (BKT_HT - 1));
                        while (bht_val[sl] != -1) sl = (sl + 1U) & (BKT_HT - 1);
                        bht_key[sl] = rv;
                        bht_val[sl] = (int16_t)i;
                    }

                    int bwt[MAX_R + 1];
                    for (int i = 0; i < nb; ++i) {
                        bwt[i] = (int)buckets[i].cnt * 2 + (buckets[i].rep == 0ULL ? 1 : 0);
                    }

                    /* --- 1. Exact 4-flats containing P = <e1, e2> (weight-pruned!) --- */
                    /* Strict reduction needs tot >= 17; near-move collection needs tot >= 14 */
                    int thresh4 = (near4 != NULL) ? 14 : 17;
                    if (nb >= 3 && 4 * bwt[0] >= thresh4) {
                        for (int i = 0; i < nb; ++i) {
                            int wi = bwt[i];
                            if (4 * wi < thresh4) break;
                            for (int j = i + 1; j < nb; ++j) {
                                int wj = bwt[j];
                                if (wi + 3 * wj < thresh4) break;
                                int wij = wi + wj;
                                uint64_t dij = buckets[i].rep ^ buckets[j].rep;
                                for (int k = j + 1; k < nb; ++k) {
                                    int wk = bwt[k];
                                    /* Fourth bucket l > k has bwt[l] <= wk (or 0 if absent) */
                                    if (wij + 2 * wk < thresh4) break;
                                    uint64_t target = dij ^ buckets[k].rep;
                                    uint32_t sl = (uint32_t)(((target * 0x9e3779b97f4a7c15ULL) >> 55) & (BKT_HT - 1));
                                    int found_idx = -1;
                                    while (bht_val[sl] != -1) {
                                        if (bht_key[sl] == target) {
                                            found_idx = bht_val[sl];
                                            break;
                                        }
                                        sl = (sl + 1U) & (BKT_HT - 1);
                                    }
                                    int w4 = 0;
                                    if (found_idx >= 0) {
                                        if (found_idx < k) continue;
                                        w4 = bwt[found_idx];
                                    }
                                    int tot_eff = wij + wk + w4;
                                    if (tot_eff < thresh4) continue;
                                    int delta = 16 - tot_eff;
                                    if (delta < best_delta4) {
                                        best_delta4 = delta;
                                        found_reduce4 = 1;
                                        best_red4.base = buckets[i].rep;
                                        best_red4.d1 = e1;
                                        best_red4.d2 = e2;
                                        best_red4.d3 = buckets[i].rep ^ buckets[j].rep;
                                        best_red4.d4 = buckets[i].rep ^ buckets[k].rep;
                                        best_red4.delta = delta;
                                    } else if (delta >= 0 && delta <= 2 && near4 && n_near4 && *n_near4 < max_near4) {
                                        near4[*n_near4].base = buckets[i].rep;
                                        near4[*n_near4].d1 = e1;
                                        near4[*n_near4].d2 = e2;
                                        near4[*n_near4].d3 = buckets[i].rep ^ buckets[j].rep;
                                        near4[*n_near4].d4 = buckets[i].rep ^ buckets[k].rep;
                                        near4[*n_near4].delta = delta;
                                        (*n_near4)++;
                                    }
                                }
                            }
                        }
                    }

                    /* --- 2. Kasami-Tokura weight-24 RM(n-4, n) search in this 2-plane --- */
                    int thresh24 = (near24 != NULL) ? 22 : 25;
                    if (do_w24 && !found_reduce4 && nb >= 6) {
                        int top6 = bwt[0] + bwt[1] + bwt[2] + bwt[3] + bwt[4] + bwt[5];
                        if (top6 >= thresh24) {
                            int M = (nb > 20) ? 20 : nb;
                            int min_t = thresh24 - (bwt[0] + bwt[1] + bwt[2]);
                            if (min_t < 6) min_t = 6;
                            int ntk = 0;
                            for (int a0 = 0; a0 < M; ++a0) {
                                int wa = bwt[a0];
                                if (3 * wa < min_t) break;
                                for (int b0 = a0 + 1; b0 < M; ++b0) {
                                    int wb = bwt[b0];
                                    if (wa + 2 * wb < min_t) break;
                                    int wab = wa + wb;
                                    uint64_t xab = buckets[a0].rep ^ buckets[b0].rep;
                                    for (int c0 = b0 + 1; c0 < M; ++c0) {
                                        int wabc = wab + bwt[c0];
                                        if (wabc < min_t) break;
                                        tkeys[ntk].key = xab ^ buckets[c0].rep;
                                        tkeys[ntk].a = (uint8_t)a0;
                                        tkeys[ntk].b = (uint8_t)b0;
                                        tkeys[ntk].c = (uint8_t)c0;
                                        tkeys[ntk].eff_wt = (uint8_t)wabc;
                                        ntk++;
                                    }
                                }
                            }
                            if (ntk >= 2) {
                                qsort(tkeys, (size_t)ntk, sizeof(TripleKey), cmp_triplekey);
                                int ts = 0;
                                while (ts < ntk) {
                                    int te = ts + 1;
                                    while (te < ntk && tkeys[te].key == tkeys[ts].key) te++;
                                    if (te - ts >= 2) {
                                        for (int u = ts; u < te; ++u) {
                                            for (int v = u + 1; v < te; ++v) {
                                                int tot = (int)tkeys[u].eff_wt + (int)tkeys[v].eff_wt;
                                                if (tot < thresh24) break;
                                                if (tkeys[u].a == tkeys[v].a || tkeys[u].a == tkeys[v].b || tkeys[u].a == tkeys[v].c ||
                                                    tkeys[u].b == tkeys[v].a || tkeys[u].b == tkeys[v].b || tkeys[u].b == tkeys[v].c ||
                                                    tkeys[u].c == tkeys[v].a || tkeys[u].c == tkeys[v].b || tkeys[u].c == tkeys[v].c) {
                                                    continue;
                                                }
                                                int delta = 24 - tot;
                                                if (delta < best_delta24) {
                                                    best_delta24 = delta;
                                                    found_reduce24 = 1;
                                                    best_red24.e1 = e1;
                                                    best_red24.e2 = e2;
                                                    best_red24.r[0] = buckets[tkeys[u].a].rep;
                                                    best_red24.r[1] = buckets[tkeys[u].b].rep;
                                                    best_red24.r[2] = buckets[tkeys[u].c].rep;
                                                    best_red24.r[3] = buckets[tkeys[v].a].rep;
                                                    best_red24.r[4] = buckets[tkeys[v].b].rep;
                                                    best_red24.r[5] = buckets[tkeys[v].c].rep;
                                                    best_red24.delta = delta;
                                                } else if (delta >= 0 && delta <= 2 && near24 && n_near24 && *n_near24 < max_near24) {
                                                    W24Move *dst = &near24[*n_near24];
                                                    dst->e1 = e1;
                                                    dst->e2 = e2;
                                                    dst->r[0] = buckets[tkeys[u].a].rep;
                                                    dst->r[1] = buckets[tkeys[u].b].rep;
                                                    dst->r[2] = buckets[tkeys[u].c].rep;
                                                    dst->r[3] = buckets[tkeys[v].a].rep;
                                                    dst->r[4] = buckets[tkeys[v].b].rep;
                                                    dst->r[5] = buckets[tkeys[v].c].rep;
                                                    dst->delta = delta;
                                                    (*n_near24)++;
                                                }
                                            }
                                        }
                                    }
                                    ts = te;
                                }
                            }
                        }
                    }
                }
            }
        }
        p_start = p_end;
    }

    free(pairs);

    if (found_reduce4) {
        apply_flat4(fs, best_red4.base, best_red4.d1, best_red4.d2, best_red4.d3, best_red4.d4);
        return 1;
    }
    if (found_reduce24) {
        apply_w24(fs, &best_red24);
        return 1;
    }
    return 0;
}

/* --- Pure-cubic shift & full descent --------------------------------------------------------- */

static void apply_pure_cubic_shift(FactorSet *fs, uint64_t z) {
    if (z == 0ULL || fs->r <= 1 || fs->r + 1 > MAX_R) return;
    int odd = fs->r & 1;
    for (int i = 0; i < fs->r; ++i) {
        fs->col[i] ^= z;
    }
    if (odd) {
        fs->col[fs->r++] = z;
    }
    canonicalize(fs);
}

static void full_descent_ex(
    FactorSet *fs,
    Rng *rng,
    int pure,
    int use_w24,
    uint64_t *active_z,
    int max_active_z,
    int *n_active_z,
    double deadline
) {
    if (n_active_z) *n_active_z = 0;
    while (1) {
        if (deadline > 0.0 && wall_seconds() >= deadline) break;
        if (search_rm_flats(fs, use_w24, NULL, 0, NULL, NULL, 0, NULL, deadline)) continue;
        if (todd_step_once_ex(fs, rng, active_z, max_active_z, n_active_z, deadline)) continue;
        if (pure && (fs->r & 1) == 0 && fs->r > 0) {
            apply_pure_cubic_shift(fs, fs->col[0]);
            continue;
        }
        break;
    }
}

/* --- Perturbation moves: neutral/+k TODD (active-z + scan), 4-flats, weight-24, ruin-recreate */

static int fs_equal(const FactorSet *a, const FactorSet *b) {
    if (a->r != b->r) return 0;
    for (int i = 0; i < a->r; ++i) {
        if (a->col[i] != b->col[i]) return 0;
    }
    return 1;
}

static int apply_random_nullspace_step(
    FactorSet *fs,
    const RowBits P_row[MAX_N],
    uint64_t z,
    int max_up,
    Rng *rng
) {
    int r = fs->r;
    int nw = row_words(r);
    Nullspace ns;
    todd_nullspace(P_row, fs->n, r, z, &ns);
    if (ns.dim == 0) return 0;

    for (int attempt = 0; attempt < 6; ++attempt) {
        RowBits y;
        rb_zero(&y, nw);
        int picked = 0;
        for (int k = 0; k < ns.dim; ++k) {
            if (rng_next(rng) & 1ULL) {
                rb_xor(&y, &ns.basis[k], nw);
                picked = 1;
            }
        }
        if (!picked) y = ns.basis[rng_int(rng, ns.dim)];
        if ((rb_popcount(&y, nw) & 1) && ns.dim > 1 && (attempt < 4)) {
            for (int k = 0; k < ns.dim; ++k) {
                if (rb_popcount(&ns.basis[k], nw) & 1) {
                    rb_xor(&y, &ns.basis[k], nw);
                    break;
                }
            }
        }
        if (rb_first_bit(&y, nw) < 0) continue;
        FactorSet cand;
        int nr = apply_todd_move(fs, z, &y, &cand);
        if (nr <= r + max_up && nr <= MAX_R - 24 && !fs_equal(&cand, fs)) {
            *fs = cand;
            return 1;
        }
    }
    return 0;
}

static int perturb_todd_ex(
    FactorSet *fs,
    Rng *rng,
    int max_up,
    int allow_triple_z,
    const uint64_t *active_z,
    int n_active_z
) {
    int r = fs->r;
    if (r < 4) return 0;
    RowBits P_row[MAX_N];
    build_rows(fs, P_row);

    /* First try known active non-zero nullspace z vectors! */
    if (active_z && n_active_z > 0) {
        int tries = (n_active_z < 12) ? n_active_z : 12;
        for (int t = 0; t < tries; ++t) {
            uint64_t z = active_z[rng_int(rng, n_active_z)];
            if (z != 0ULL && apply_random_nullspace_step(fs, P_row, z, max_up, rng)) {
                return 1;
            }
        }
    }

    /* Fall back to scanning random single/pair/triple z (up to 48 tries) */
    for (int tries = 0; tries < 48; ++tries) {
        uint64_t z = 0ULL;
        int mode = rng_int(rng, allow_triple_z ? 4 : 3);
        if (mode == 0) {
            z = fs->col[rng_int(rng, r)];
        } else if (mode < 3) {
            int a = rng_int(rng, r);
            int b = rng_int(rng, r);
            z = fs->col[a] ^ fs->col[b];
        } else {
            int a = rng_int(rng, r);
            int b = rng_int(rng, r);
            int c = rng_int(rng, r);
            z = fs->col[a] ^ fs->col[b] ^ fs->col[c];
        }
        if (z == 0ULL) continue;
        if (apply_random_nullspace_step(fs, P_row, z, max_up, rng)) {
            return 1;
        }
    }
    return 0;
}

static int perturb_todd(FactorSet *fs, Rng *rng, int max_up, int allow_triple_z) {
    return perturb_todd_ex(fs, rng, max_up, allow_triple_z, NULL, 0);
}

static int perturb_anchored_4flat(FactorSet *fs, Rng *rng, int use_5col) {
    int r = fs->r;
    if (r < 5 || fs->n < 4 || r + 16 > MAX_R) return 0;
    for (int tries = 0; tries < 32; ++tries) {
        int idx[5];
        int need = use_5col ? 5 : 4;
        for (int k = 0; k < need; ++k) {
            int c, dup;
            do {
                c = rng_int(rng, r);
                dup = 0;
                for (int j = 0; j < k; ++j) if (idx[j] == c) dup = 1;
            } while (dup);
            idx[k] = c;
        }
        uint64_t base = fs->col[idx[0]];
        uint64_t d1 = fs->col[idx[1]] ^ base;
        uint64_t d2 = fs->col[idx[2]] ^ base;
        uint64_t d3 = fs->col[idx[3]] ^ base;
        uint64_t d4;
        if (use_5col) {
            d4 = fs->col[idx[4]] ^ base;
        } else {
            int b1 = rng_int(rng, fs->n);
            d4 = 1ULL << b1;
            if (rng_next(rng) & 1ULL) {
                d4 ^= (1ULL << rng_int(rng, fs->n));
            }
        }
        if (lin_indep_4(d1, d2, d3, d4)) {
            apply_flat4(fs, base, d1, d2, d3, d4);
            return 1;
        }
    }
    return 0;
}

/*
 * Destructive Large Neighborhood Search: sub-tensor ruin-and-recreate on a subset A of size 12..26.
 * Perturbs & optimizes A independently (in its own smaller tensor space), then re-merges A' ^ B.
 */
static int perturb_subtensor_lns(FactorSet *fs, Rng *rng, double deadline) {
    int r = fs->r;
    if (r < 24 || r + 24 > MAX_R) return 0;
    if (deadline > 0.0 && wall_seconds() >= deadline) return 0;

    int sub_size = 12 + rng_int(rng, (r > 40) ? 15 : (r / 2 - 11));
    if (sub_size < 12) sub_size = 12;
    if (sub_size > 26) sub_size = 26;
    if (sub_size >= r - 4) sub_size = r - 4;

    uint8_t in_sub[MAX_R];
    memset(in_sub, 0, (size_t)r);
    int picked = 0;

    int strat = rng_int(rng, 3);
    if (strat == 0) {
        /* Coordinate-slice cluster */
        int coord = rng_int(rng, fs->n);
        int idxs[MAX_R];
        int cnt = 0;
        for (int i = 0; i < r; ++i) {
            if ((fs->col[i] >> coord) & 1ULL) idxs[cnt++] = i;
        }
        for (int i = cnt - 1; i > 0; --i) {
            int j = rng_int(rng, i + 1);
            int tmp = idxs[i]; idxs[i] = idxs[j]; idxs[j] = tmp;
        }
        for (int i = 0; i < cnt && picked < sub_size; ++i) {
            in_sub[idxs[i]] = 1;
            picked++;
        }
    } else if (strat == 1) {
        /* Hamming-close cluster around a random seed factor */
        uint64_t seed_u = fs->col[rng_int(rng, r)];
        int idxs[MAX_R];
        int dists[MAX_R];
        for (int i = 0; i < r; ++i) {
            idxs[i] = i;
            dists[i] = __builtin_popcountll(fs->col[i] ^ seed_u);
        }
        /* Partial selection of closest sub_size factors */
        for (int k = 0; k < sub_size; ++k) {
            int best = k;
            for (int j = k + 1; j < r; ++j) {
                if (dists[j] < dists[best] || (dists[j] == dists[best] && (rng_next(rng) & 1ULL))) {
                    best = j;
                }
            }
            int ti = idxs[k]; idxs[k] = idxs[best]; idxs[best] = ti;
            int td = dists[k]; dists[k] = dists[best]; dists[best] = td;
            in_sub[idxs[k]] = 1;
            picked++;
        }
    }

    /* Fill remainder randomly */
    while (picked < sub_size) {
        int idx = rng_int(rng, r);
        if (!in_sub[idx]) {
            in_sub[idx] = 1;
            picked++;
        }
    }

    FactorSet subA, subB;
    subA.n = fs->n; subA.r = 0;
    subB.n = fs->n; subB.r = 0;
    for (int i = 0; i < r; ++i) {
        if (in_sub[i]) subA.col[subA.r++] = fs->col[i];
        else subB.col[subB.r++] = fs->col[i];
    }

    /* Check if subA is pure cubic -> enables exact pure-cubic shift inside subA! */
    RefTensor refA;
    compute_tensor(&subA, &refA);

    FactorSet origA = subA;
    int steps = 2 + rng_int(rng, 4);
    for (int s = 0; s < steps; ++s) {
        if (deadline > 0.0 && wall_seconds() >= deadline) break;
        int rtype = rng_int(rng, refA.is_pure_cubic ? 4 : 3);
        if (rtype == 0) {
            perturb_todd(&subA, rng, 4, 1);
        } else if (rtype == 1) {
            /* Try shifting by a difference between subA and subB to trigger collisions! */
            int ia = rng_int(rng, subA.r);
            int ib = rng_int(rng, subB.r);
            uint64_t z = subA.col[ia] ^ subB.col[ib];
            if (z != 0ULL) {
                RowBits Pa[MAX_N];
                build_rows(&subA, Pa);
                Nullspace ns;
                todd_nullspace(Pa, subA.n, subA.r, z, &ns);
                if (ns.dim > 0) {
                    int nw = row_words(subA.r);
                    RowBits y = ns.basis[rng_int(rng, ns.dim)];
                    for (int k = 0; k < ns.dim; ++k) {
                        if (rng_next(rng) & 1ULL) rb_xor(&y, &ns.basis[k], nw);
                    }
                    if (rb_first_bit(&y, nw) >= 0) {
                        FactorSet candA;
                        int nrA = apply_todd_move(&subA, z, &y, &candA);
                        if (nrA <= origA.r + 4 && nrA <= 48) {
                            subA = candA;
                        }
                    }
                }
            }
        } else if (rtype == 2) {
            if (subA.r <= 32) {
                perturb_anchored_4flat(&subA, rng, 1);
            }
        } else {
            uint64_t z = subA.col[rng_int(rng, subA.r)] ^ subB.col[rng_int(rng, subB.r)];
            if (z != 0ULL && subA.r + 1 <= 48) {
                apply_pure_cubic_shift(&subA, z);
            }
        }
    }

    full_descent_ex(&subA, rng, refA.is_pure_cubic, 0, NULL, 0, NULL, deadline);

    if (fs_equal(&subA, &origA)) return 0;
    if (subA.r + subB.r > MAX_R) return 0;

    FactorSet merged;
    merged.n = fs->n;
    merged.r = 0;
    for (int i = 0; i < subB.r; ++i) merged.col[merged.r++] = subB.col[i];
    for (int i = 0; i < subA.r; ++i) merged.col[merged.r++] = subA.col[i];
    canonicalize(&merged);

    if (merged.r <= r + 4 && !fs_equal(&merged, fs)) {
        *fs = merged;
        return 1;
    }
    return 0;
}

/* --- Multi-threaded elite-pool LNS + SA coordinator ------------------------------------------ */

typedef struct {
    FactorSet fs;
    uint64_t hash;
} PoolEntry;

typedef struct {
    FactorSet init_sets[MAX_INIT_SETS];
    int n_init;
    RefTensor ref;
    double deadline;
    uint64_t base_seed;
    int mode;
    int n_threads;
    pthread_mutex_t mu;
    FactorSet best_fs;
    PoolEntry pool[POOL_CAP];
    int pool_n;
    atomic_int best_r;
    atomic_uint_fast64_t total_iters;
    atomic_uint_fast64_t w24_hits;
} SharedState;

static void pool_try_add_locked(SharedState *sh, const FactorSet *fs) {
    uint64_t h = hash_factorset(fs);
    for (int i = 0; i < sh->pool_n; ++i) {
        if (sh->pool[i].hash == h && fs_equal(&sh->pool[i].fs, fs)) {
            return;
        }
    }
    if (sh->pool_n < POOL_CAP) {
        sh->pool[sh->pool_n].fs = *fs;
        sh->pool[sh->pool_n].hash = h;
        sh->pool_n++;
        return;
    }
    /* Replace worst entry in pool if fs is <= worst */
    int worst = 0;
    for (int i = 1; i < sh->pool_n; ++i) {
        if (sh->pool[i].fs.r > sh->pool[worst].fs.r) worst = i;
    }
    if (fs->r <= sh->pool[worst].fs.r) {
        sh->pool[worst].fs = *fs;
        sh->pool[worst].hash = h;
    }
}

typedef struct {
    SharedState *sh;
    int tid;
} WorkerArg;

static void *worker_fn(void *arg) {
    WorkerArg *wa = (WorkerArg *)arg;
    SharedState *sh = wa->sh;
    Rng rng;
    rng_seed(&rng, sh->base_seed ^ (uint64_t)(wa->tid + 1) * 0x9e3779b97f4a7c15ULL);

    int pure = sh->ref.is_pure_cubic;

    /* Descend all initial sets distributed across actual worker count */
    int stride = (sh->n_threads > 0) ? sh->n_threads : 1;
    for (int idx = wa->tid; idx < sh->n_init && wall_seconds() < sh->deadline; idx += stride) {
        FactorSet cur = sh->init_sets[idx];
        full_descent_ex(&cur, &rng, pure, 1, NULL, 0, NULL, sh->deadline);
        if (verify_exact(&cur, &sh->ref)) {
            pthread_mutex_lock(&sh->mu);
            pool_try_add_locked(sh, &cur);
            if (cur.r < sh->best_fs.r) {
                sh->best_fs = cur;
                atomic_store(&sh->best_r, cur.r);
            }
            pthread_mutex_unlock(&sh->mu);
        }
    }

    pthread_mutex_lock(&sh->mu);
    FactorSet cur = sh->best_fs;
    pthread_mutex_unlock(&sh->mu);

    Flat4Move near4[128];
    W24Move near24[64];
    uint64_t active_z[1024];
    uint64_t tabu[256];
    memset(tabu, 0, sizeof(tabu));
    int tabu_pos = 0;
    int n_near4 = 0, n_near24 = 0, n_active_z = 0;
    int stagnant = 0;

    full_descent_ex(&cur, &rng, pure, 1, active_z, 1024, &n_active_z, sh->deadline);

    while (wall_seconds() < sh->deadline) {
        atomic_fetch_add(&sh->total_iters, 1);

        /* Periodically pick a diverse elite starting point from the pool */
        if (stagnant > 14 || rng_int(&rng, 6) == 0) {
            pthread_mutex_lock(&sh->mu);
            if (sh->pool_n > 0 && rng_int(&rng, 3) != 0) {
                cur = sh->pool[rng_int(&rng, sh->pool_n)].fs;
            } else {
                cur = sh->best_fs;
            }
            pthread_mutex_unlock(&sh->mu);
            n_active_z = 0;
            stagnant = 0;
        }

        /* Thread 1 specialization: Ultra-fast RM-flat + Weight-24 + Active-TODD neutral chain
         * (explores 20x-50x more states by checking fast RM reductions mid-chain and calling
         * full TODD only at chain end or on strict improvement!) */
        if (wa->tid == 1) {
            FactorSet cand = cur;
            int chain_len = 8 + rng_int(&rng, 18);
            int gbest = atomic_load(&sh->best_r);
            int improved_fast = 0;

            for (int step = 0; step < chain_len && wall_seconds() < sh->deadline; ++step) {
                int roll = rng_int(&rng, 100);
                int moved = 0;
                if (roll < 42) {
                    if (search_rm_flats(&cand, 1, near4, 128, &n_near4, near24, 64, &n_near24, sh->deadline)) {
                        moved = 1;
                    } else if (n_near24 > 0 && (n_near4 == 0 || rng_int(&rng, 2) == 0)) {
                        W24Move m = near24[rng_int(&rng, n_near24)];
                        apply_w24(&cand, &m);
                        moved = 1;
                    } else if (n_near4 > 0) {
                        Flat4Move m = near4[rng_int(&rng, n_near4)];
                        apply_flat4(&cand, m.base, m.d1, m.d2, m.d3, m.d4);
                        moved = 1;
                    }
                } else if (roll < 78) {
                    int up = (roll < 64) ? 0 : 2;
                    moved = perturb_todd_ex(&cand, &rng, up, 1, (step == 0) ? active_z : NULL, (step == 0) ? n_active_z : 0);
                } else if (roll < 92) {
                    moved = perturb_subtensor_lns(&cand, &rng, sh->deadline);
                } else if (pure) {
                    uint64_t z = cand.col[rng_int(&rng, cand.r)] ^ cand.col[rng_int(&rng, cand.r)];
                    if (z != 0ULL) { apply_pure_cubic_shift(&cand, z); moved = 1; }
                } else {
                    moved = perturb_anchored_4flat(&cand, &rng, 1);
                }
                if (!moved) continue;

                /* Fast RM-only descent (< 0.5 ms), bounded by deadline */
                while (wall_seconds() < sh->deadline &&
                       search_rm_flats(&cand, 1, NULL, 0, NULL, NULL, 0, NULL, sh->deadline)) {}
                if (pure && (cand.r & 1) == 0 && cand.r > 0) {
                    apply_pure_cubic_shift(&cand, cand.col[0]);
                }

                /* Tabu check */
                uint64_t ch = hash_factorset(&cand);
                int is_tabu = 0;
                for (int ti = 0; ti < 256; ++ti) {
                    if (tabu[ti] == ch) { is_tabu = 1; break; }
                }
                if (!is_tabu) {
                    tabu[tabu_pos] = ch;
                    tabu_pos = (tabu_pos + 1) & 255;
                }

                if (cand.r < gbest) {
                    improved_fast = 1;
                    break;
                }
                if (cand.r > gbest + 6) {
                    cand = cur;
                }
            }

            if (improved_fast || cand.r <= gbest + 2) {
                uint64_t cand_az[1024];
                int cand_naz = 0;
                full_descent_ex(&cand, &rng, pure, 1, cand_az, 1024, &cand_naz, sh->deadline);
                gbest = atomic_load(&sh->best_r);
                if (cand.r < gbest && verify_exact(&cand, &sh->ref)) {
                    pthread_mutex_lock(&sh->mu);
                    pool_try_add_locked(sh, &cand);
                    if (cand.r < sh->best_fs.r) {
                        sh->best_fs = cand;
                        atomic_store(&sh->best_r, cand.r);
                    }
                    pthread_mutex_unlock(&sh->mu);
                    cur = cand;
                    if (cand_naz > 0) memcpy(active_z, cand_az, (size_t)cand_naz * sizeof(uint64_t));
                    n_active_z = cand_naz;
                    stagnant = 0;
                } else if (cand.r <= cur.r + (sh->mode == 2 ? 4 : 2) && cand.r <= gbest + (sh->mode == 2 ? 8 : 4)) {
                    if (cand.r <= gbest + 1 && verify_exact(&cand, &sh->ref)) {
                        pthread_mutex_lock(&sh->mu);
                        pool_try_add_locked(sh, &cand);
                        pthread_mutex_unlock(&sh->mu);
                    }
                    cur = cand;
                    if (cand_naz > 0) memcpy(active_z, cand_az, (size_t)cand_naz * sizeof(uint64_t));
                    n_active_z = cand_naz;
                    stagnant++;
                } else {
                    stagnant++;
                }
            } else {
                stagnant++;
            }
            continue;
        }

        /* Thread 0 (deep anchored-4flat + TODD) & Thread 2 (sub-tensor LNS / explosion-collapse) */
        FactorSet cand = cur;
        int walk_len;
        if (sh->mode == 2) {
            /* Explosion-and-collapse mode: big multi-4-flat jumps (+12..+24) to escape deep basins */
            walk_len = (wa->tid == 2) ? (3 + rng_int(&rng, 4)) : (2 + rng_int(&rng, 4));
        } else {
            walk_len = 1 + rng_int(&rng, (stagnant > 10) ? 4 : 3);
        }
        int did_move = 0;

        for (int step = 0; step < walk_len && wall_seconds() < sh->deadline; ++step) {
            int roll = rng_int(&rng, 100);
            if (sh->mode == 2 && roll < 45) {
                /* Mixed anchored / random-direction 4-flat injection */
                if (perturb_anchored_4flat(&cand, &rng, (roll < 25) ? 1 : 0)) {
                    did_move = 1;
                    continue;
                }
            }
            if (wa->tid == 2 && roll < 55) {
                /* Thread 2 prioritizes sub-tensor ruin-and-recreate LNS */
                if (perturb_subtensor_lns(&cand, &rng, sh->deadline)) {
                    did_move = 1;
                    continue;
                }
            }
            if (roll < 22) {
                if (search_rm_flats(&cand, 1, near4, 128, &n_near4, near24, 64, &n_near24, sh->deadline)) {
                    did_move = 1;
                    continue;
                }
                if (n_near24 > 0 && (n_near4 == 0 || rng_int(&rng, 3) == 0)) {
                    W24Move m = near24[rng_int(&rng, n_near24)];
                    apply_w24(&cand, &m);
                    did_move = 1;
                } else if (n_near4 > 0) {
                    Flat4Move m = near4[rng_int(&rng, n_near4)];
                    apply_flat4(&cand, m.base, m.d1, m.d2, m.d3, m.d4);
                    did_move = 1;
                } else if (perturb_anchored_4flat(&cand, &rng, 1)) {
                    did_move = 1;
                }
            } else if (roll < 44) {
                int up = (roll < 35) ? 0 : 2;
                if (perturb_todd_ex(&cand, &rng, up, 1, (step == 0) ? active_z : NULL, (step == 0) ? n_active_z : 0)) {
                    did_move = 1;
                    search_rm_flats(&cand, 1, NULL, 0, NULL, NULL, 0, NULL, sh->deadline);
                } else if (perturb_anchored_4flat(&cand, &rng, 1)) {
                    did_move = 1;
                }
            } else if (roll < 78) {
                int use5 = (roll < 68) ? 1 : 0;
                if (perturb_anchored_4flat(&cand, &rng, use5)) {
                    did_move = 1;
                }
            } else if (roll < 92) {
                if (perturb_subtensor_lns(&cand, &rng, sh->deadline)) {
                    did_move = 1;
                } else if (perturb_anchored_4flat(&cand, &rng, 1)) {
                    did_move = 1;
                }
            } else {
                if (pure) {
                    uint64_t z;
                    if (rng_next(&rng) & 1ULL) {
                        z = cand.col[rng_int(&rng, cand.r)] ^ cand.col[rng_int(&rng, cand.r)];
                    } else {
                        z = cand.col[rng_int(&rng, cand.r)];
                    }
                    if (z != 0ULL) {
                        apply_pure_cubic_shift(&cand, z);
                        did_move = 1;
                    }
                } else if (perturb_anchored_4flat(&cand, &rng, 1)) {
                    did_move = 1;
                }
            }
        }

        if (!did_move) {
            stagnant++;
            continue;
        }

        /* Full descent with weight-24 + active-z capture */
        uint64_t cand_az[1024];
        int cand_naz = 0;
        full_descent_ex(&cand, &rng, pure, 1, cand_az, 1024, &cand_naz, sh->deadline);

        int gbest = atomic_load(&sh->best_r);
        if (cand.r < gbest) {
            if (verify_exact(&cand, &sh->ref)) {
                pthread_mutex_lock(&sh->mu);
                pool_try_add_locked(sh, &cand);
                if (cand.r < sh->best_fs.r) {
                    sh->best_fs = cand;
                    atomic_store(&sh->best_r, cand.r);
                }
                pthread_mutex_unlock(&sh->mu);
                cur = cand;
                if (cand_naz > 0) {
                    memcpy(active_z, cand_az, (size_t)cand_naz * sizeof(uint64_t));
                }
                n_active_z = cand_naz;
                stagnant = 0;
            }
        } else if (cand.r <= cur.r + (sh->mode == 2 ? 4 : 2) && cand.r <= gbest + (sh->mode == 2 ? 8 : 4)) {
            if (cand.r <= gbest + 1 && verify_exact(&cand, &sh->ref)) {
                pthread_mutex_lock(&sh->mu);
                pool_try_add_locked(sh, &cand);
                pthread_mutex_unlock(&sh->mu);
            }
            cur = cand;
            if (cand_naz > 0) {
                memcpy(active_z, cand_az, (size_t)cand_naz * sizeof(uint64_t));
            }
            n_active_z = cand_naz;
            stagnant++;
        } else {
            stagnant++;
        }
    }

    return NULL;
}

/* --- File I/O & main ------------------------------------------------------------------------- */

static int load_all_sets(const char *path, FactorSet sets[MAX_INIT_SETS], int *n_sets) {
    FILE *fp = fopen(path, "r");
    if (!fp) return 0;
    int count = 0;
    while (count < MAX_INIT_SETS) {
        int n = 0, r = 0;
        if (fscanf(fp, "%d %d", &n, &r) != 2) break;
        if (n < 1 || n > MAX_N || r < 0 || r > MAX_R) {
            fclose(fp);
            return 0;
        }
        sets[count].n = n;
        sets[count].r = r;
        for (int i = 0; i < r; ++i) {
            unsigned long long v = 0;
            if (fscanf(fp, "%llu", &v) != 1) {
                fclose(fp);
                return 0;
            }
            sets[count].col[i] = (uint64_t)v;
        }
        canonicalize(&sets[count]);
        count++;
    }
    fclose(fp);
    *n_sets = count;
    return count > 0;
}

static int save_factors(const char *path, const FactorSet *fs) {
    FILE *fp = fopen(path, "w");
    if (!fp) return 0;
    fprintf(fp, "%d %d\n", fs->n, fs->r);
    for (int i = 0; i < fs->r; ++i) {
        fprintf(fp, "%" PRIu64 "\n", fs->col[i]);
    }
    fclose(fp);
    return 1;
}

int main(int argc, char **argv) {
    if (argc < 6) {
        fprintf(stderr, "Usage: %s <in> <out> <seconds> <threads> <seed> [mode]\n", argv[0]);
        return 2;
    }
    const char *in_path = argv[1];
    const char *out_path = argv[2];
    double seconds = atof(argv[3]);
    int threads = atoi(argv[4]);
    uint64_t seed = strtoull(argv[5], NULL, 10);
    int mode = (argc >= 7) ? atoi(argv[6]) : 0;
    if (threads < 1) threads = 1;
    if (threads > 3) threads = 3;

    SharedState sh;
    memset(&sh, 0, sizeof(sh));
    if (!load_all_sets(in_path, sh.init_sets, &sh.n_init)) {
        fprintf(stderr, "ERROR: failed to load %s\n", in_path);
        return 1;
    }

    compute_tensor(&sh.init_sets[0], &sh.ref);
    for (int i = 0; i < sh.n_init; ++i) {
        if (!verify_exact(&sh.init_sets[i], &sh.ref)) {
            fprintf(stderr, "ERROR: initial set %d tensor mismatch\n", i);
            return 1;
        }
    }

    /* Pick smallest initial set as starting best */
    int best_idx = 0;
    for (int i = 1; i < sh.n_init; ++i) {
        if (sh.init_sets[i].r < sh.init_sets[best_idx].r) best_idx = i;
    }
    sh.best_fs = sh.init_sets[best_idx];
    atomic_init(&sh.best_r, sh.best_fs.r);
    atomic_init(&sh.total_iters, 0);
    atomic_init(&sh.w24_hits, 0);
    sh.base_seed = seed;
    sh.mode = mode;
    sh.n_threads = threads;
    sh.deadline = wall_seconds() + seconds;
    pthread_mutex_init(&sh.mu, NULL);
    for (int i = 0; i < sh.n_init; ++i) {
        pool_try_add_locked(&sh, &sh.init_sets[i]);
    }

    pthread_t tids[3];
    WorkerArg args[3];
    for (int t = 0; t < threads; ++t) {
        args[t].sh = &sh;
        args[t].tid = t;
        pthread_create(&tids[t], NULL, worker_fn, &args[t]);
    }
    for (int t = 0; t < threads; ++t) {
        pthread_join(tids[t], NULL);
    }

    if (!verify_exact(&sh.best_fs, &sh.ref)) {
        fprintf(stderr, "FATAL: final best failed exact verification!\n");
        return 1;
    }
    if (!save_factors(out_path, &sh.best_fs)) {
        fprintf(stderr, "ERROR: failed to write %s\n", out_path);
        return 1;
    }

    printf("OK n=%d init_r=%d best_r=%d sets=%d pure=%d pool=%d iters=%" PRIu64 "\n",
           sh.best_fs.n, sh.init_sets[best_idx].r, sh.best_fs.r, sh.n_init,
           sh.ref.is_pure_cubic, sh.pool_n, (uint64_t)atomic_load(&sh.total_iters));
    pthread_mutex_destroy(&sh.mu);
    return 0;
}
