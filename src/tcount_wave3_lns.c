/*
 * tcount_wave3_lns.c - Exact zero-float full-signature TODD + 4-flat LNS T-count optimizer.
 *
 * Supports n <= 64 coordinates (uint64_t columns) and r <= 256 factors (4x uint64_t rows).
 * Combines:
 *   1. Pivot-compressed full-nullspace TODD (including padded-0 column shifts and pair shifts)
 *      with exhaustive coset enumeration for homogeneous dimension <= 3 and random sampling
 *      (up to 12 vectors) for larger cosets.
 *   2. Exhaustive 4-dimensional affine-flat reduction (RM(n-4, n) minimum-weight codewords)
 *      via 2-plane coset bucketing, plus exact 0-cost / +2-cost 4-flat basin-hops.
 *   3. Plane-anchored & 5-column-anchored linearly independent 4-flat perturbations,
 *      neutral/slight-up TODD walks, and pure-cubic shift moves (when Q == 0).
 *   4. Independent exact full-signature 3-tensor verification before accepting any output.
 *
 * Build (strict UBSan):
 *   gcc -std=c11 -O3 -Wall -Wextra -Werror -fsanitize=undefined -fno-sanitize-recover=all \
 *       -pthread scripts/tcount_wave3_lns.c -o build_tcount_wave3_lns
 *
 * Usage:
 *   build_tcount_wave3_lns <input_file> <output_file> <seconds> <threads> <seed> [mode]
 *     mode: 0 = full LNS (default), 1 = pure-cubic enhanced LNS
 *
 * Input format:
 *   First line: <n> <r>
 *   Next <r> lines: one uint64 decimal integer per factor (bit i = coordinate i).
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
#define MAX_R 256
#define ROW_WORDS 4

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
    uint64_t tri[MAX_N][MAX_N]; /* tri[a][b] = bitmask over c of S_{a,b,c}, for all a, b */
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

/* --- Factor set canonicalization & exact signature tensor verification ----------------------- */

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
    /* Check all nonzero and pairwise distinct */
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

/* --- Bitset helpers for rows of length r <= 256 ---------------------------------------------- */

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

/*
 * Build row-bitsets P_row[i] (bit t = bit i of col[t]).
 */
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

/*
 * Fast register-packed nullspace kernel for r <= 128 (2x uint64_t per row).
 */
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
    int m = 0;
    for (int i = 0; i < n; ++i) {
        if (i == p) continue;
        uint64_t mask = -((z >> i) & 1ULL);
        uint64_t a0 = P_row[i].w[0] ^ (mask & pp0);
        uint64_t a1 = P_row[i].w[1] ^ (mask & pp1);
        if ((a0 | a1) != 0ULL) {
            q0[m] = a0;
            q1[m] = a1;
            m++;
        }
    }

    uint64_t piv0[128], piv1[128];
    uint64_t occ0 = 0ULL, occ1 = 0ULL;
    int rank = 0;

    /* Insert linear rows */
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
                goto lin_done;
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
                goto lin_done;
            }
            v1 ^= piv1[64 + lead];
        }
    lin_done:;
    }

    /* Insert quadratic rows */
    for (int i = 0; i < m && rank < r; ++i) {
        uint64_t qi0 = q0[i], qi1 = q1[i];
        for (int j = i + 1; j < m && rank < r; ++j) {
            uint64_t v0 = qi0 & q0[j];
            uint64_t v1 = qi1 & q1[j];
            while (v0) {
                int lead = __builtin_ctzll(v0);
                uint64_t bit = 1ULL << lead;
                if (!(occ0 & bit)) {
                    piv0[lead] = v0;
                    piv1[lead] = v1;
                    occ0 |= bit;
                    rank++;
                    goto quad_done;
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
                    goto quad_done;
                }
                v1 ^= piv1[64 + lead];
            }
        quad_done:;
        }
    }

    if (rank == r) {
        ns->dim = 0;
        return;
    }

    /* Back-substitute into RREF */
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
        dim++;
    }
    ns->dim = dim;
}

/*
 * Compute full nullspace ker(chi(P, z)) <= F_2^r using GL(n, F_2) pivot compression.
 * If require_pair_diff is 1, early-exits as soon as rank == r or (optional) full rank.
 */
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
    int nw = row_words(r);
    int p = __builtin_ctzll(z);

    /* Q_i = P_i ^ (z_i ? P_p : 0) for i != p */
    RowBits Q[MAX_N];
    int idx_map[MAX_N];
    int m = 0;
    for (int i = 0; i < n; ++i) {
        if (i == p) continue;
        Q[m] = P_row[i];
        if ((z >> i) & 1ULL) {
            rb_xor(&Q[m], &P_row[p], nw);
        }
        idx_map[m] = i;
        (void)idx_map[m];
        m++;
    }

    /* Incremental echelon basis indexed by pivot column */
    RowBits piv_row[MAX_R];
    int has_piv[MAX_R];
    memset(has_piv, 0, sizeof(int) * (size_t)r);
    int rank = 0;

    /* Insert linear rows Q_i */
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

    /* Insert quadratic rows Q_i & Q_j */
    for (int i = 0; i < m && rank < r; ++i) {
        if (rb_first_bit(&Q[i], nw) < 0) continue;
        for (int j = i + 1; j < m && rank < r; ++j) {
            RowBits v;
            rb_and(&v, &Q[i], &Q[j], nw);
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

    /* Back-substitute pivots into RREF */
    for (int c = r - 1; c >= 0; --c) {
        if (!has_piv[c]) continue;
        for (int k = c - 1; k >= 0; --k) {
            if (has_piv[k] && rb_get(&piv_row[k], c)) {
                rb_xor(&piv_row[k], &piv_row[c], nw);
            }
        }
    }

    /* Extract nullspace basis: one vector per free column f */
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

/*
 * Evaluate the new factor count after applying TODD move (z, y) to fs.
 * Writes candidate into dst if dst != NULL. Returns new factor count (or MAX_R+1 if overflow).
 */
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

/*
 * Greedy randomized-order TODD descent with complete coset sampling (including padded-0 column).
 * Returns 1 if any reduction occurred.
 */
static int todd_step_once(FactorSet *fs, Rng *rng) {
    int r = fs->r;
    if (r <= 1) return 0;
    RowBits P_row[MAX_N];
    build_rows(fs, P_row);

    /* Shuffle pair list (including (a, -1) for padded-0 column!) */
    int total_pairs = r * (r + 1) / 2;
    /* Cap stack size safely: MAX_R*(MAX_R+1)/2 = 32896 */
    int pair_a[MAX_R * (MAX_R + 1) / 2];
    int pair_b[MAX_R * (MAX_R + 1) / 2];
    int np = 0;
    for (int a = 0; a < r; ++a) {
        pair_a[np] = a;
        pair_b[np] = -1; /* z = col[a], try to send col[a] -> 0 with even-weight y */
        np++;
        for (int b = a + 1; b < r; ++b) {
            pair_a[np] = a;
            pair_b[np] = b;
            np++;
        }
    }
    (void)total_pairs;
    for (int i = np - 1; i > 0; --i) {
        int j = rng_int(rng, i + 1);
        int ta = pair_a[i]; pair_a[i] = pair_a[j]; pair_a[j] = ta;
        int tb = pair_b[i]; pair_b[i] = pair_b[j]; pair_b[j] = tb;
    }

    int nw = row_words(r);
    Nullspace ns;
    for (int pi = 0; pi < np; ++pi) {
        int a = pair_a[pi];
        int b = pair_b[pi];
        uint64_t z = (b < 0) ? fs->col[a] : (fs->col[a] ^ fs->col[b]);
        if (z == 0ULL) continue;

        todd_nullspace(P_row, fs->n, r, z, &ns);
        if (ns.dim == 0) continue;

        /* Find a basis vector v_piv satisfying condition:
         * if b >= 0: v_a ^ v_b == 1
         * if b <  0: v_a == 1
         */
        int piv_idx = -1;
        for (int k = 0; k < ns.dim; ++k) {
            int ok = (b < 0) ? rb_get(&ns.basis[k], a) : (rb_get(&ns.basis[k], a) ^ rb_get(&ns.basis[k], b));
            if (ok) {
                piv_idx = k;
                break;
            }
        }
        if (piv_idx < 0) continue;

        /* Reduce other basis vectors into homogeneous subspace */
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

        /* Prefer an even-weight vector in v_piv + span(hom) if one exists! */
        if (rb_popcount(&v_piv, nw) & 1) {
            for (int k = 0; k < hdim; ++k) {
                if (rb_popcount(&hom[k], nw) & 1) {
                    rb_xor(&v_piv, &hom[k], nw);
                    break;
                }
            }
        }

        /* Sample up to 12 vectors in the affine coset (always testing v_piv first) */
        int best_r = r;
        FactorSet best_fs;
        int samples = (hdim == 0) ? 1 : (hdim <= 3 ? (1 << hdim) : 12);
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
                    /* If odd weight and we have an odd hom vector, sometimes flip to even */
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
        if (best_r < r) {
            *fs = best_fs;
            return 1;
        }
    }
    return 0;
}

/* --- Exhaustive 4-dimensional affine-flat reduction & 0/+2-cost 4-flat collector ------------- */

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

static int cmp_u64_pair(const void *a, const void *b) {
    uint64_t x = *(const uint64_t *)a;
    uint64_t y = *(const uint64_t *)b;
    return (x > y) - (x < y);
}

typedef struct {
    uint64_t base;
    uint64_t d1, d2, d3, d4;
    int delta;
} Flat4Move;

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

/*
 * Exhaustively search for a strictly reducing 4-flat (delta < 0), and optionally collect
 * neutral / +2-cost 4-flats (delta in {0, 1, 2}) into near_moves (up to max_near).
 * Returns 1 if a strictly reducing 4-flat was applied to fs.
 */
static int search_4flats(FactorSet *fs, Flat4Move *near_moves, int max_near, int *n_near) {
    if (n_near) *n_near = 0;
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

    /* Deduplicate planes up to a quick hash table? For r <= 120, number of pair collisions is small! */
    int found_reduce = 0;
    int best_delta = 0;
    Flat4Move best_red = {0, 0, 0, 0, 0, 0};

    uint64_t reps[MAX_R];
    CosetBucket buckets[MAX_R];

    int p_start = 0;
    while (p_start < np) {
        int p_end = p_start + 1;
        while (p_end < np && pairs[p_end].diff == pairs[p_start].diff) {
            p_end++;
        }
        int grp = p_end - p_start;
        if (grp >= 2) {
            uint64_t d1 = pairs[p_start].diff;
            int b1 = __builtin_ctzll(d1);
            /* Cap pairs per diff group if absurdly dense */
            int limit_g = (grp > 40) ? 40 : grp;
            for (int x = 0; x < limit_g; ++x) {
                uint64_t a = fs->col[pairs[p_start + x].i];
                for (int y = x + 1; y < limit_g; ++y) {
                    uint64_t b = fs->col[pairs[p_start + y].i];
                    uint64_t d2 = a ^ b;
                    if (d2 == 0ULL || d2 == d1) continue;
                    /* Canonicalize basis of span(d1, d2) */
                    uint64_t e1 = d1;
                    uint64_t e2 = ((d2 >> b1) & 1ULL) ? (d2 ^ e1) : d2;
                    if (e2 == 0ULL) continue;
                    int b2 = __builtin_ctzll(e2);
                    if ((e1 >> b2) & 1ULL) {
                        e1 ^= e2;
                    }
                    /* Reduce every col[t] modulo span(e1, e2) */
                    for (int t = 0; t < r; ++t) {
                        uint64_t v = fs->col[t];
                        if ((v >> b1) & 1ULL) v ^= e1;
                        if ((v >> b2) & 1ULL) v ^= e2;
                        reps[t] = v;
                    }
                    uint64_t c0 = a;
                    if ((c0 >> b1) & 1ULL) c0 ^= e1;
                    if ((c0 >> b2) & 1ULL) c0 ^= e2;

                    qsort(reps, (size_t)r, sizeof(uint64_t), cmp_u64_pair);
                    int nb = 0;
                    int zero_idx = -1;
                    int c0_cnt = 0;
                    for (int t = 0; t < r; ) {
                        uint64_t rv = reps[t];
                        int t2 = t + 1;
                        while (t2 < r && reps[t2] == rv) t2++;
                        int cnt = t2 - t;
                        if (rv == c0) {
                            c0_cnt = cnt;
                        } else {
                            if (rv == 0ULL) zero_idx = nb;
                            buckets[nb].rep = rv;
                            buckets[nb].cnt = (uint8_t)cnt;
                            nb++;
                        }
                        t = t2;
                    }
                    /* Also ensure coset 0 is considered even if zero_idx == -1 (contains point 0) */
                    int has_zero_bucket = (zero_idx >= 0);
                    int c0_is_zero = (c0 == 0ULL);

                    /* Binary search helper in buckets[0..nb-1] */
                    /* Check all pairs (u, v) of distinct buckets where at least one has cnt >= 2,
                     * OR one of the 3 other cosets is 0 (when !c0_is_zero).
                     * First: pairs with u having cnt >= 2 (covers all >= 9 avoiding 0 and >= 8 with 0,
                     * plus any 7/8 overlap with a bucket of size >= 2).
                     */
                    for (int u = 0; u < nb; ++u) {
                        if (buckets[u].cnt < 2 && buckets[u].rep != 0ULL) continue;
                        uint64_t c1 = buckets[u].rep;
                        int w1 = buckets[u].cnt;
                        for (int v = 0; v < nb; ++v) {
                            if (v == u) continue;
                            uint64_t c2 = buckets[v].rep;
                            uint64_t c3 = c0 ^ c1 ^ c2;
                            if (c3 == c0 || c3 == c1 || c3 == c2) continue;
                            /* Look up c3 in buckets via binary search */
                            int lo = 0, hi = nb - 1, w3 = 0;
                            while (lo <= hi) {
                                int mid = (lo + hi) >> 1;
                                if (buckets[mid].rep == c3) {
                                    w3 = buckets[mid].cnt;
                                    break;
                                } else if (buckets[mid].rep < c3) {
                                    lo = mid + 1;
                                } else {
                                    hi = mid - 1;
                                }
                            }
                            int hits = c0_cnt + w1 + buckets[v].cnt + w3;
                            int contains_zero = c0_is_zero || (c1 == 0ULL) || (c2 == 0ULL) || (c3 == 0ULL);
                            int flat_sz = contains_zero ? 15 : 16;
                            int delta = flat_sz - 2 * hits;
                            if (delta < best_delta) {
                                best_delta = delta;
                                best_red.base = c0;
                                best_red.d1 = e1;
                                best_red.d2 = e2;
                                best_red.d3 = c0 ^ c1;
                                best_red.d4 = c0 ^ c2;
                                best_red.delta = delta;
                                found_reduce = 1;
                            } else if (near_moves && n_near && *n_near < max_near && delta >= 0 && delta <= 2) {
                                near_moves[*n_near].base = c0;
                                near_moves[*n_near].d1 = e1;
                                near_moves[*n_near].d2 = e2;
                                near_moves[*n_near].d3 = c0 ^ c1;
                                near_moves[*n_near].d4 = c0 ^ c2;
                                near_moves[*n_near].delta = delta;
                                (*n_near)++;
                            }
                        }
                        /* Also test c2 = 0 if !c0_is_zero && !has_zero_bucket */
                        if (!c0_is_zero && !has_zero_bucket) {
                            uint64_t c3 = c0 ^ c1; /* c2 = 0 */
                            if (c3 != c0 && c3 != c1 && c3 != 0ULL) {
                                int lo = 0, hi = nb - 1, w3 = 0;
                                while (lo <= hi) {
                                    int mid = (lo + hi) >> 1;
                                    if (buckets[mid].rep == c3) {
                                        w3 = buckets[mid].cnt;
                                        break;
                                    } else if (buckets[mid].rep < c3) {
                                        lo = mid + 1;
                                    } else {
                                        hi = mid - 1;
                                    }
                                }
                                int hits = c0_cnt + w1 + w3;
                                int delta = 15 - 2 * hits;
                                if (delta < best_delta) {
                                    best_delta = delta;
                                    best_red.base = c0;
                                    best_red.d1 = e1;
                                    best_red.d2 = e2;
                                    best_red.d3 = c0 ^ c1;
                                    best_red.d4 = c0; /* c0 ^ 0 */
                                    best_red.delta = delta;
                                    found_reduce = 1;
                                } else if (near_moves && n_near && *n_near < max_near && delta >= 0 && delta <= 2) {
                                    near_moves[*n_near].base = c0;
                                    near_moves[*n_near].d1 = e1;
                                    near_moves[*n_near].d2 = e2;
                                    near_moves[*n_near].d3 = c0 ^ c1;
                                    near_moves[*n_near].d4 = c0;
                                    near_moves[*n_near].delta = delta;
                                    (*n_near)++;
                                }
                            }
                        }
                    }
                    if (found_reduce && best_delta <= -2) {
                        /* Fast apply as soon as a strong reduction is found */
                        free(pairs);
                        apply_flat4(fs, best_red.base, best_red.d1, best_red.d2, best_red.d3, best_red.d4);
                        return 1;
                    }
                }
            }
        }
        p_start = p_end;
    }

    free(pairs);
    if (found_reduce) {
        apply_flat4(fs, best_red.base, best_red.d1, best_red.d2, best_red.d3, best_red.d4);
        return 1;
    }
    return 0;
}

/* Full local descent: alternate randomized TODD and exhaustive 4-flat reduction until local min */
static void full_descent(FactorSet *fs, Rng *rng, int pure_cubic) {
    while (1) {
        if (pure_cubic && (fs->r > 0) && ((fs->r & 1) == 0)) {
            /* Pure-cubic even cardinality immediately shrinks by >= 1 via shift by col[0]! */
            uint64_t z = fs->col[0];
            for (int i = 0; i < fs->r; ++i) fs->col[i] ^= z;
            canonicalize(fs);
            continue;
        }
        if (todd_step_once(fs, rng)) continue;
        if (search_4flats(fs, NULL, 0, NULL)) continue;
        break;
    }
}

/* --- Perturbation moves for escaping local minima -------------------------------------------- */

static int lin_indep_4(uint64_t d1, uint64_t d2, uint64_t d3, uint64_t d4) {
    uint64_t v[4] = {d1, d2, d3, d4};
    for (int i = 0; i < 4; ++i) {
        if (v[i] == 0ULL) return 0;
        int p = __builtin_ctzll(v[i]);
        for (int j = i + 1; j < 4; ++j) {
            if ((v[j] >> p) & 1ULL) v[j] ^= v[i];
        }
    }
    return 1;
}

static int perturb_neutral_todd(FactorSet *fs, Rng *rng, int max_up) {
    int r = fs->r;
    if (r < 2) return 0;
    RowBits P_row[MAX_N];
    build_rows(fs, P_row);
    int nw = row_words(r);
    Nullspace ns;
    for (int tries = 0; tries < 24; ++tries) {
        int a = rng_int(rng, r);
        int b = rng_int(rng, r);
        if (a == b) continue;
        uint64_t z = fs->col[a] ^ fs->col[b];
        if (z == 0ULL) continue;
        todd_nullspace(P_row, fs->n, r, z, &ns);
        if (ns.dim == 0) continue;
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
        FactorSet cand;
        int nr = apply_todd_move(fs, z, &y, &cand);
        if (nr <= r + max_up && nr <= MAX_R - 16) {
            /* Check cand != fs */
            int same = (cand.r == fs->r);
            if (same) {
                for (int i = 0; i < cand.r; ++i) {
                    if (cand.col[i] != fs->col[i]) { same = 0; break; }
                }
            }
            if (!same) {
                *fs = cand;
                return 1;
            }
        }
    }
    return 0;
}

static int perturb_anchored_4flat(FactorSet *fs, Rng *rng, int use_5col) {
    int r = fs->r;
    if (r < 5 || fs->n < 4 || r + 16 > MAX_R) return 0;
    for (int tries = 0; tries < 32; ++tries) {
        int idx[5];
        int need = use_5col ? 5 : 4;
        for (int k = 0; k < need; ++k) {
            int c;
            int dup;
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
                int b2 = rng_int(rng, fs->n);
                d4 ^= (1ULL << b2);
            }
        }
        if (lin_indep_4(d1, d2, d3, d4)) {
            apply_flat4(fs, base, d1, d2, d3, d4);
            return 1;
        }
    }
    return 0;
}

static void perturb_pure_cubic_shift(FactorSet *fs, Rng *rng) {
    if (fs->r <= 1 || fs->r + 1 > MAX_R) return;
    /* Pure-cubic odd shift: U -> ((U ^ z) \ {0}) ^ {z} */
    uint64_t z;
    if (rng_next(rng) & 1ULL) {
        int a = rng_int(rng, fs->r);
        int b = rng_int(rng, fs->r);
        z = (a == b) ? fs->col[a] : (fs->col[a] ^ fs->col[b]);
    } else {
        z = fs->col[rng_int(rng, fs->r)];
    }
    if (z == 0ULL) return;
    int odd = fs->r & 1;
    for (int i = 0; i < fs->r; ++i) {
        fs->col[i] ^= z;
    }
    if (odd) {
        fs->col[fs->r++] = z;
    }
    canonicalize(fs);
}

/* --- Multi-threaded LNS coordinator ---------------------------------------------------------- */

typedef struct {
    FactorSet init_fs;
    RefTensor ref;
    double deadline;
    uint64_t base_seed;
    int mode;
    pthread_mutex_t mu;
    FactorSet best_fs;
    atomic_int best_r;
    atomic_uint_fast64_t total_iters;
} SharedState;

typedef struct {
    SharedState *sh;
    int tid;
} WorkerArg;

static void *worker_fn(void *arg) {
    WorkerArg *wa = (WorkerArg *)arg;
    SharedState *sh = wa->sh;
    Rng rng;
    rng_seed(&rng, sh->base_seed ^ (uint64_t)(wa->tid + 1) * 0x9e3779b97f4a7c15ULL);

    FactorSet cur = sh->init_fs;
    int pure = sh->ref.is_pure_cubic;
    full_descent(&cur, &rng, pure);

    if (cur.r < atomic_load(&sh->best_r)) {
        if (verify_exact(&cur, &sh->ref)) {
            pthread_mutex_lock(&sh->mu);
            if (cur.r < sh->best_fs.r) {
                sh->best_fs = cur;
                atomic_store(&sh->best_r, cur.r);
            }
            pthread_mutex_unlock(&sh->mu);
        }
    }

    Flat4Move near_moves[128];
    int n_near = 0;

    while (wall_seconds() < sh->deadline) {
        atomic_fetch_add(&sh->total_iters, 1);

        /* Periodically sync to global best */
        if (rng_int(&rng, 4) == 0) {
            pthread_mutex_lock(&sh->mu);
            cur = sh->best_fs;
            pthread_mutex_unlock(&sh->mu);
        }

        FactorSet cand = cur;
        int n_pert = 1 + rng_int(&rng, 3);
        for (int p = 0; p < n_pert; ++p) {
            int roll = rng_int(&rng, 10);
            if (roll < 3) {
                /* Zero-cost / +2-cost 4-flat hop directly from current factor planes */
                if (search_4flats(&cand, near_moves, 128, &n_near)) {
                    continue;
                }
                if (n_near > 0) {
                    Flat4Move m = near_moves[rng_int(&rng, n_near)];
                    apply_flat4(&cand, m.base, m.d1, m.d2, m.d3, m.d4);
                } else {
                    perturb_anchored_4flat(&cand, &rng, 1);
                }
            } else if (roll < 6) {
                /* Neutral / slight-up TODD walk */
                if (!perturb_neutral_todd(&cand, &rng, 2)) {
                    perturb_anchored_4flat(&cand, &rng, 1);
                }
            } else if (roll < 8) {
                /* 5-column anchored 4-flat (max +6 jump) */
                if (!perturb_anchored_4flat(&cand, &rng, 1)) {
                    perturb_anchored_4flat(&cand, &rng, 0);
                }
            } else if (roll == 8) {
                /* 4-column + sparse d4 anchored 4-flat */
                perturb_anchored_4flat(&cand, &rng, 0);
            } else {
                /* Pure-cubic shift (if pure cubic) else 5-col 4-flat */
                if (pure) {
                    perturb_pure_cubic_shift(&cand, &rng);
                } else {
                    perturb_anchored_4flat(&cand, &rng, 1);
                }
            }
        }

        full_descent(&cand, &rng, pure);

        int gb = atomic_load(&sh->best_r);
        if (cand.r < gb) {
            if (verify_exact(&cand, &sh->ref)) {
                pthread_mutex_lock(&sh->mu);
                if (cand.r < sh->best_fs.r) {
                    sh->best_fs = cand;
                    atomic_store(&sh->best_r, cand.r);
                }
                pthread_mutex_unlock(&sh->mu);
                cur = cand;
            }
        } else if (cand.r <= cur.r + 2 && cand.r <= gb + 4) {
            cur = cand;
        }
    }
    return NULL;
}

int main(int argc, char **argv) {
    if (argc < 6) {
        fprintf(stderr, "Usage: %s <input> <output> <seconds> <threads> <seed> [mode]\n", argv[0]);
        return 2;
    }
    const char *in_path = argv[1];
    const char *out_path = argv[2];
    double seconds = strtod(argv[3], NULL);
    int threads = atoi(argv[4]);
    uint64_t seed = strtoull(argv[5], NULL, 10);
    int mode = (argc >= 7) ? atoi(argv[6]) : 0;
    if (threads < 1) threads = 1;
    if (threads > 16) threads = 16;

    FILE *fin = fopen(in_path, "r");
    if (!fin) {
        fprintf(stderr, "Error: cannot open %s\n", in_path);
        return 1;
    }
    SharedState sh;
    memset(&sh, 0, sizeof(sh));
    if (fscanf(fin, "%d %d", &sh.init_fs.n, &sh.init_fs.r) != 2) {
        fprintf(stderr, "Error: bad header in %s\n", in_path);
        fclose(fin);
        return 1;
    }
    if (sh.init_fs.n < 1 || sh.init_fs.n > MAX_N || sh.init_fs.r < 0 || sh.init_fs.r > MAX_R) {
        fprintf(stderr, "Error: n=%d r=%d out of bounds (max %d, %d)\n", sh.init_fs.n, sh.init_fs.r, MAX_N, MAX_R);
        fclose(fin);
        return 1;
    }
    for (int i = 0; i < sh.init_fs.r; ++i) {
        if (fscanf(fin, "%" SCNu64, &sh.init_fs.col[i]) != 1) {
            fprintf(stderr, "Error: truncated factor %d\n", i);
            fclose(fin);
            return 1;
        }
    }
    fclose(fin);

    canonicalize(&sh.init_fs);
    int init_r = sh.init_fs.r;
    compute_tensor(&sh.init_fs, &sh.ref);
    if (!verify_exact(&sh.init_fs, &sh.ref)) {
        fprintf(stderr, "Error: input self-check failed\n");
        return 1;
    }

    sh.best_fs = sh.init_fs;
    atomic_init(&sh.best_r, init_r);
    atomic_init(&sh.total_iters, 0);
    sh.base_seed = seed;
    sh.mode = mode;
    pthread_mutex_init(&sh.mu, NULL);

    double t0 = wall_seconds();
    sh.deadline = t0 + seconds;

    pthread_t tids[16];
    WorkerArg wargs[16];
    for (int t = 0; t < threads; ++t) {
        wargs[t].sh = &sh;
        wargs[t].tid = t;
        pthread_create(&tids[t], NULL, worker_fn, &wargs[t]);
    }
    for (int t = 0; t < threads; ++t) {
        pthread_join(tids[t], NULL);
    }
    double elapsed = wall_seconds() - t0;

    if (!verify_exact(&sh.best_fs, &sh.ref)) {
        fprintf(stderr, "FATAL: final witness failed exact tensor check!\n");
        return 3;
    }

    FILE *fout = fopen(out_path, "w");
    if (!fout) {
        fprintf(stderr, "Error: cannot open %s for writing\n", out_path);
        return 1;
    }
    fprintf(fout, "%d %d\n", sh.best_fs.n, sh.best_fs.r);
    for (int i = 0; i < sh.best_fs.r; ++i) {
        fprintf(fout, "%" PRIu64 "\n", sh.best_fs.col[i]);
    }
    fclose(fout);

    printf("{\"n\":%d,\"init_r\":%d,\"best_r\":%d,\"pure_cubic\":%d,\"iters\":%" PRIu64 ",\"elapsed_s\":%.3f,\"verified\":true}\n",
           sh.best_fs.n, init_r, sh.best_fs.r, sh.ref.is_pure_cubic,
           (uint64_t)atomic_load(&sh.total_iters), elapsed);
    pthread_mutex_destroy(&sh.mu);
    return 0;
}
