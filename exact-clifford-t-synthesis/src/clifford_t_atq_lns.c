/*
 * clifford_t_atq_lns.c - High-throughput C11 Symmetric GF(2) 3-Tensor Flip-Graph +
 * Subspace-Exact RM(2,6) Walsh-Hadamard LNS Optimizer (n <= 64, r <= 256).
 *
 * Algorithmic engine:
 *   1. Pivot-compressed full-signature TODD nullspace kernel (padded-0 + pair + triple shifts)
 *      with complete coset enumeration (dim <= 5) and collision-guided sampling.
 *   2. Exact RM(2,6) Subspace-Exact LNS: extracts dense 6-dimensional subspaces V <= GF(2)^n
 *      (grown from 2-planes / 4-flats / XOR-clusters) and solves
 *          min_{v in RM(2,6)} popcount((M ^ v) & ~1ULL)
 *      EXACTLY over all 4,194,304 codewords via 32,768 Gray-code 64-point Walsh-Hadamard
 *      transforms (~1 ms per 6D subspace), supporting both strict reductions (including
 *      weight-24 Kasami-Tokura and weight-28 bent-quadratic moves unseen by 4-flats) and
 *      exact neutral (0-cost) non-local RM(2,6) flip-graph jumps.
 *   3. Exhaustive 4-dimensional affine-flat reduction (RM(n-4,n) weight 15/16) + neutral
 *      8<->8 and slight-up 7->9 4-flat flips + anchored 4-cube perturbations.
 *   4. Multi-threaded (pthreads) diverse elite-pool Flip-Graph + Ruin-and-Recreate LNS
 *      with exact independent 3-tensor verification before every global-best update.
 *
 * Build:
 *   gcc -std=c11 -O3 -Wall -Wextra -Werror -DNDEBUG -pthread \
 *       scripts/clifford_t_atq_lns.c -o clifford_t_atq_lns
 *
 * Usage:
 *   clifford_t_atq_lns <input_file> <output_file> <seconds> <threads> <seed> [target_t]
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
#define POOL_CAP 24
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

/* --- Deterministic xoshiro256** PRNG --------------------------------------------------------- */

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
    for (int i = 0; i < 4; ++i) rng->s[i] = splitmix64(&x);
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

/* --- FactorSet canonicalization, hashing & exact 3-tensor verification ----------------------- */

static int cmp_u64(const void *a, const void *b) {
    uint64_t x = *(const uint64_t *)a;
    uint64_t y = *(const uint64_t *)b;
    return (x > y) - (x < y);
}

static void canonicalize(FactorSet *fs) {
    if (fs->r <= 0) { fs->r = 0; return; }
    qsort(fs->col, (size_t)fs->r, sizeof(uint64_t), cmp_u64);
    int out = 0, i = 0;
    while (i < fs->r) {
        uint64_t v = fs->col[i];
        if (v == 0ULL) { i++; continue; }
        int j = i + 1;
        while (j < fs->r && fs->col[j] == v) j++;
        if ((j - i) & 1) fs->col[out++] = v;
        i = j;
    }
    fs->r = out;
}

static uint64_t hash_fs(const FactorSet *fs) {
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
    ref->is_pure_cubic = 1;
    for (int a = 0; a < ref->n; ++a) {
        if (ref->tri[a][a] != 0ULL) { ref->is_pure_cubic = 0; break; }
    }
}

static int verify_tensor_eq(const FactorSet *fs, const RefTensor *ref) {
    if (fs->n != ref->n) return 0;
    uint64_t tri[MAX_N][MAX_N];
    memset(tri, 0, sizeof(tri));
    for (int t = 0; t < fs->r; ++t) {
        uint64_t u = fs->col[t];
        if (u == 0ULL) return 0;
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
    for (int a = 0; a < ref->n; ++a) {
        for (int b = a; b < ref->n; ++b) {
            if (tri[a][b] != ref->tri[a][b]) return 0;
        }
    }
    return 1;
}

static inline int fs_contains(const FactorSet *fs, uint64_t val) {
    int lo = 0, hi = fs->r - 1;
    while (lo <= hi) {
        int mid = (lo + hi) >> 1;
        uint64_t v = fs->col[mid];
        if (v == val) return mid;
        if (v < val) lo = mid + 1; else hi = mid - 1;
    }
    return -1;
}

/* --- Pivot-Compressed Full-Signature TODD Nullspace Kernel ----------------------------------- */

static inline int rb_nonzero(const RowBits *a, int nw) {
    uint64_t x = 0;
    for (int w = 0; w < nw; ++w) x |= a->w[w];
    return x != 0ULL;
}

static inline void rb_xor(RowBits *dst, const RowBits *src, int nw) {
    for (int w = 0; w < nw; ++w) dst->w[w] ^= src->w[w];
}

static inline int rb_lsb(const RowBits *a, int nw) {
    for (int w = 0; w < nw; ++w) {
        if (a->w[w]) return (w << 6) + __builtin_ctzll(a->w[w]);
    }
    return -1;
}

static inline int rb_get(const RowBits *a, int idx) {
    return (int)((a->w[idx >> 6] >> (idx & 63)) & 1ULL);
}

static inline void rb_set(RowBits *a, int idx) {
    a->w[idx >> 6] |= 1ULL << (idx & 63);
}

static inline int rb_popcount(const RowBits *a, int nw) {
    int c = 0;
    for (int w = 0; w < nw; ++w) c += __builtin_popcountll(a->w[w]);
    return c;
}

/*
 * Build exact nullspace basis of the TODD linear system for shift vector z != 0 on
 * padded columns {u_0=0, u_1..u_r} (total m = r + 1 columns, bit 0 is padded zero).
 * Constraint: sum_{j=0}^r y_j = 0 (mod 2), sum_{j=1}^r y_j u_j = 0,
 * and sum_{j=1}^r y_j u'_j[a] u'_j[b] = 0 for all 0 <= a < b < n with a,b != p = lsb(z),
 * where u'_j = u_j ^ ((u_j>>p & 1) ? z : 0).
 * Notice bit 0 (padded zero) only appears in the parity row (all 1s)!
 * So we eliminate over bits 1..r (indices 0..r-1), and set y_padded = parity(y).
 */
typedef struct {
    int n_basis;
    RowBits basis[MAX_R];
} Nullspace;

static void compute_todd_nullspace(const FactorSet *fs, uint64_t z, Nullspace *ns) {
    int n = fs->n;
    int r = fs->r;
    int nw = (r + 63) >> 6;
    if (nw < 1) nw = 1;
    int p = __builtin_ctzll(z);

    /* Precompute row bitmasks R[a] (bit j = u_j[a]) and Rp[a] (bit j = u'_j[a]) */
    RowBits R[MAX_N];
    RowBits Rp[MAX_N];
    memset(R, 0, sizeof(R));
    memset(Rp, 0, sizeof(Rp));

    for (int j = 0; j < r; ++j) {
        uint64_t u = fs->col[j];
        uint64_t up = ((u >> p) & 1ULL) ? (u ^ z) : u;
        int w = j >> 6;
        uint64_t bit = 1ULL << (j & 63);
        uint64_t m = u;
        while (m) {
            int a = __builtin_ctzll(m);
            m &= m - 1ULL;
            R[a].w[w] |= bit;
        }
        uint64_t mp = up;
        while (mp) {
            int a = __builtin_ctzll(mp);
            mp &= mp - 1ULL;
            Rp[a].w[w] |= bit;
        }
    }

    /* Incremental echelon elimination on columns 0..r-1 */
    RowBits piv_row[MAX_R];
    int has_piv[MAX_R];
    memset(has_piv, 0, sizeof(has_piv));
    int rank = 0;

    /* Helper macro to insert row into echelon table */
#define INSERT_ROW(ROW_VAR) do { \
        RowBits _cur = (ROW_VAR); \
        while (1) { \
            int _b = rb_lsb(&_cur, nw); \
            if (_b < 0) break; \
            if (has_piv[_b]) { \
                rb_xor(&_cur, &piv_row[_b], nw); \
            } else { \
                piv_row[_b] = _cur; \
                has_piv[_b] = 1; \
                rank++; \
                break; \
            } \
        } \
    } while (0)

    /* 1. Linear equations: R[a] for a = 0..n-1 */
    for (int a = 0; a < n; ++a) {
        if (rb_nonzero(&R[a], nw)) {
            INSERT_ROW(R[a]);
            if (rank == r) { ns->n_basis = 0; return; }
        }
    }
    /* 2. Quadratic equations: Rp[a] & Rp[b] for a < b, a != p, b != p */
    for (int a = 0; a < n; ++a) {
        if (a == p || !rb_nonzero(&Rp[a], nw)) continue;
        for (int b = a + 1; b < n; ++b) {
            if (b == p || !rb_nonzero(&Rp[b], nw)) continue;
            RowBits prod;
            uint64_t any = 0;
            for (int w = 0; w < nw; ++w) {
                prod.w[w] = Rp[a].w[w] & Rp[b].w[w];
                any |= prod.w[w];
            }
            if (any) {
                INSERT_ROW(prod);
                if (rank == r) { ns->n_basis = 0; return; }
            }
        }
    }
#undef INSERT_ROW

    /* Back-substitute pivots so each pivot row has 0 at all higher pivot columns */
    for (int b = r - 1; b >= 0; --b) {
        if (!has_piv[b]) continue;
        for (int a = 0; a < b; ++a) {
            if (has_piv[a] && rb_get(&piv_row[a], b)) {
                rb_xor(&piv_row[a], &piv_row[b], nw);
            }
        }
    }

    /* Extract nullspace basis vectors (one per free column f) */
    ns->n_basis = 0;
    for (int f = 0; f < r; ++f) {
        if (has_piv[f]) continue;
        RowBits v;
        memset(&v, 0, sizeof(v));
        rb_set(&v, f);
        for (int b = 0; b < f; ++b) {
            if (has_piv[b] && rb_get(&piv_row[b], f)) {
                rb_set(&v, b);
            }
        }
        ns->basis[ns->n_basis++] = v;
    }
}

/* Compute resulting T-count delta if we apply TODD shift z with mask y (and padded-0 if |y| odd) */
static int eval_todd_delta(const FactorSet *fs, uint64_t z, const RowBits *y, int nw) {
    /* For every pair (u, u^z): if both in U, flipping one causes cancellation (-2);
       if one in U and u^z not in U, flipping moves it (0).
       Also if |y| is odd, padded 0 is shifted to z: if z in U and z not flipped -> -1,
       if z in U and z flipped -> z moves to 0 (cancels!), wait: just simulate cleanly! */
    int y_odd = rb_popcount(y, nw) & 1;
    /* Fast exact evaluation using sorted binary search on fs (fs is sorted!) */
    /* Track cancellations: for each j where y_j == 1, new_u = u_j ^ z.
       - If new_u == 0: cancels (-1)!
       - If new_u in fs at index k:
         - If y_k == 0: u_j^z collides with unflipped u_k -> BOTH cancel (-2)!
         - If y_k == 1: they swap places (0 net change)!
       - For padded-0 (when y_odd == 1): adds vector z!
         - If z in fs at index k:
           - If y_k == 0: z collides with unflipped u_k -> cancels (-2 from new_r = r+1 -> net -1)!
           - If y_k == 1: u_k moved to 0 (already counted as -1!), and padded-0 adds z -> net +1-1=0!
         Wait: check the case u_k == z and y_k == 1:
           Old: u_k = z. New: u_k^z = 0 (dropped, -1), padded 0^z = z (added, +1). Net change = 0!
           Check our rule above:
             new_r starts at r + 1 (if y_odd).
             Loop j: u_k = z has y_k=1 -> new_u = 0 -> delta -= 1 (so r + 1 - 1 = r!).
             Padded 0 adds z: z is in fs at k with y_k == 1, so z is NO LONGER present at k -> no collision!
             Result = r (delta = 0)! EXACT!
           Check u_k == z and y_k == 0, y_odd == 1:
             Old: u_k = z (stays z). Padded 0 adds z -> collides with u_k -> both cancel!
             new_r = r + 1 - 2 = r - 1 (delta = -1)! EXACT!
           Check u_j != z, u_k = u_j ^ z in fs, y_j == 1, y_k == 0:
             u_j moves to u_k, collides with unflipped u_k -> both cancel (-2)!
             Note: this pair is visited ONLY ONCE (at j, since y_k == 0)! EXACT!
           Check u_j != z, u_k = u_j ^ z in fs, y_j == 1, y_k == 1:
             Both flip and swap -> net 0! EXACT!
    */
    int delta = y_odd;
    for (int w = 0; w < nw; ++w) {
        uint64_t bits = y->w[w];
        while (bits) {
            int j = (w << 6) + __builtin_ctzll(bits);
            bits &= bits - 1ULL;
            uint64_t nu = fs->col[j] ^ z;
            if (nu == 0ULL) {
                delta -= 1;
            } else {
                int k = fs_contains(fs, nu);
                if (k >= 0 && !rb_get(y, k)) {
                    delta -= 2;
                }
            }
        }
    }
    if (y_odd) {
        int kz = fs_contains(fs, z);
        if (kz >= 0 && !rb_get(y, kz)) {
            delta -= 2;
        }
    }
    return delta;
}

static void apply_todd_move(FactorSet *fs, uint64_t z, const RowBits *y, int nw) {
    int y_odd = rb_popcount(y, nw) & 1;
    for (int w = 0; w < nw; ++w) {
        uint64_t bits = y->w[w];
        while (bits) {
            int j = (w << 6) + __builtin_ctzll(bits);
            bits &= bits - 1ULL;
            fs->col[j] ^= z;
        }
    }
    if (y_odd && fs->r < MAX_R) {
        fs->col[fs->r++] = z;
    }
    canonicalize(fs);
}

/* Greedy full-signature TODD descent (checks pair shifts + padded-0 shifts; pair_cap=0 means exhaustive) */
static int todd_descend_cap(FactorSet *fs, Rng *rng, int pair_cap) {
    int improved_total = 0;
    while (1) {
        int r = fs->r;
        int nw = (r + 63) >> 6;
        if (nw < 1) nw = 1;

        int found_step = 0;
        int best_delta = 0;
        uint64_t best_z = 0;
        RowBits best_y;
        memset(&best_y, 0, sizeof(best_y));

        int perm[MAX_R + 1];
        for (int i = 0; i <= r; ++i) perm[i] = i;
        for (int i = r; i > 0; --i) {
            int j = rng_int(rng, i + 1);
            int tmp = perm[i]; perm[i] = perm[j]; perm[j] = tmp;
        }

        int checked = 0;
        for (int ai = 0; ai <= r && !found_step; ++ai) {
            int idx_a = perm[ai];
            uint64_t ua = (idx_a == r) ? 0ULL : fs->col[idx_a];
            for (int bi = ai + 1; bi <= r; ++bi) {
                int idx_b = perm[bi];
                uint64_t ub = (idx_b == r) ? 0ULL : fs->col[idx_b];
                uint64_t z = ua ^ ub;
                if (z == 0ULL) continue;
                Nullspace ns;
                compute_todd_nullspace(fs, z, &ns);
                checked++;
                if (ns.n_basis > 0) {
                    int d = ns.n_basis;
                    if (d <= 5) {
                        RowBits cur;
                        memset(&cur, 0, sizeof(cur));
                        int prev_gray = 0;
                        int lim = 1 << d;
                        for (int g = 1; g < lim; ++g) {
                            int gray = g ^ (g >> 1);
                            int bit = __builtin_ctz((unsigned)(gray ^ prev_gray));
                            prev_gray = gray;
                            rb_xor(&cur, &ns.basis[bit], nw);
                            int dl = eval_todd_delta(fs, z, &cur, nw);
                            if (dl < best_delta) {
                                best_delta = dl;
                                best_z = z;
                                best_y = cur;
                            }
                        }
                    } else {
                        for (int k = 0; k < d; ++k) {
                            int dl = eval_todd_delta(fs, z, &ns.basis[k], nw);
                            if (dl < best_delta) {
                                best_delta = dl;
                                best_z = z;
                                best_y = ns.basis[k];
                            }
                        }
                        for (int s = 0; s < 48; ++s) {
                            RowBits cur;
                            memset(&cur, 0, sizeof(cur));
                            for (int k = 0; k < d; ++k) {
                                if (rng_next(rng) & 1ULL) rb_xor(&cur, &ns.basis[k], nw);
                            }
                            if (!rb_nonzero(&cur, nw)) continue;
                            int dl = eval_todd_delta(fs, z, &cur, nw);
                            if (dl < best_delta) {
                                best_delta = dl;
                                best_z = z;
                                best_y = cur;
                            }
                        }
                    }
                }
                if (best_delta <= -2 || (best_delta < 0 && checked >= 80) ||
                    (pair_cap > 0 && checked >= pair_cap)) {
                    found_step = 1;
                    break;
                }
            }
        }
        if (best_delta < 0) {
            apply_todd_move(fs, best_z, &best_y, nw);
            improved_total += -best_delta;
        } else {
            break;
        }
    }
    return improved_total;
}

static int todd_descend(FactorSet *fs, Rng *rng) {
    return todd_descend_cap(fs, rng, 0);
}

/* Perform one neutral (delta == 0) or slight-up (delta <= max_up) TODD flip-graph move */
static int todd_flip_step(FactorSet *fs, Rng *rng, int max_up, int tries) {
    int r = fs->r;
    if (r < 4) return 0;
    int nw = (r + 63) >> 6;
    if (nw < 1) nw = 1;

    for (int t = 0; t < tries; ++t) {
        uint64_t z;
        int mode = rng_int(rng, 10);
        if (mode < 6) {
            int i = rng_int(rng, r);
            int j = rng_int(rng, r);
            if (i == j) continue;
            z = fs->col[i] ^ fs->col[j];
        } else if (mode < 8) {
            z = fs->col[rng_int(rng, r)];
        } else {
            /* Triple shift u_i ^ u_j ^ u_k */
            int i = rng_int(rng, r);
            int j = rng_int(rng, r);
            int k = rng_int(rng, r);
            z = fs->col[i] ^ fs->col[j] ^ fs->col[k];
        }
        if (z == 0ULL) continue;
        Nullspace ns;
        compute_todd_nullspace(fs, z, &ns);
        if (ns.n_basis == 0) continue;

        /* Search for non-trivial move with delta <= max_up */
        int d = ns.n_basis;
        RowBits cand;
        int best_dl = 999;
        RowBits best_y;
        memset(&best_y, 0, sizeof(best_y));
        int found = 0;

        int samples = (d <= 5) ? ((1 << d) - 1) : 40;
        if (d <= 5) {
            memset(&cand, 0, sizeof(cand));
            int prev_g = 0;
            for (int g = 1; g <= samples; ++g) {
                int gray = g ^ (g >> 1);
                int bit = __builtin_ctz((unsigned)(gray ^ prev_g));
                prev_g = gray;
                rb_xor(&cand, &ns.basis[bit], nw);
                /* Ensure non-trivial flip (does not just swap pairs back to identical set) */
                int dl = eval_todd_delta(fs, z, &cand, nw);
                if (dl <= max_up && dl < best_dl) {
                    /* Verify it actually changes fs */
                    FactorSet tmp = *fs;
                    apply_todd_move(&tmp, z, &cand, nw);
                    if (tmp.r != fs->r || memcmp(tmp.col, fs->col, (size_t)tmp.r * sizeof(uint64_t)) != 0) {
                        best_dl = dl;
                        best_y = cand;
                        found = 1;
                        if (dl <= 0 && (rng_next(rng) & 3ULL) == 0ULL) break;
                    }
                }
            }
        } else {
            for (int s = 0; s < samples; ++s) {
                memset(&cand, 0, sizeof(cand));
                if (s < d) {
                    cand = ns.basis[s];
                } else {
                    for (int k = 0; k < d; ++k) {
                        if (rng_next(rng) & 1ULL) rb_xor(&cand, &ns.basis[k], nw);
                    }
                }
                if (!rb_nonzero(&cand, nw)) continue;
                int dl = eval_todd_delta(fs, z, &cand, nw);
                if (dl <= max_up && dl < best_dl) {
                    FactorSet tmp = *fs;
                    apply_todd_move(&tmp, z, &cand, nw);
                    if (tmp.r != fs->r || memcmp(tmp.col, fs->col, (size_t)tmp.r * sizeof(uint64_t)) != 0) {
                        best_dl = dl;
                        best_y = cand;
                        found = 1;
                        if (dl <= 0) break;
                    }
                }
            }
        }
        if (found) {
            apply_todd_move(fs, z, &best_y, nw);
            return 1;
        }
    }
    return 0;
}

/* --- Subspace-Exact RM(2,6) Walsh-Hadamard LNS Engine ---------------------------------------- */

static uint64_t g_quad_masks[15];
static uint64_t g_lin_masks[6];
static int g_rm26_init = 0;

static void init_rm26_tables(void) {
    if (g_rm26_init) return;
    for (int i = 0; i < 6; ++i) {
        uint64_t m = 0ULL;
        for (int x = 0; x < 64; ++x) {
            if ((x >> i) & 1) m |= 1ULL << x;
        }
        g_lin_masks[i] = m;
    }
    int idx = 0;
    for (int i = 0; i < 6; ++i) {
        for (int j = i + 1; j < 6; ++j) {
            g_quad_masks[idx++] = g_lin_masks[i] & g_lin_masks[j];
        }
    }
    g_rm26_init = 1;
}

/*
 * Exact global minimum over ALL 4,194,304 codewords of RM(2,6)!
 *   - affine == 0: linear 6D subspace V (bit 0 punctured, 63 nonzero points).
 *   - affine == 1: affine 6-flat a + V with a not in V (ALL 64 points nonzero, spans 7D!).
 * Returns best_wt (<= popcount(M)).
 */
static int solve_rm26_exact(uint64_t M, uint64_t *out_best_v, uint64_t *out_neutral_v, int want_neutral, int affine, Rng *rng) {
    if (!affine) M &= ~1ULL;
    const int npts = affine ? 64 : 63;
    const uint64_t mask_valid = affine ? ~0ULL : ~1ULL;
    int orig_wt = __builtin_popcountll(M);
    int best_wt = orig_wt;
    uint64_t best_v = 0ULL;
    uint64_t neutral_v = 0ULL;
    int neutral_seen = 0;

    /* Threshold: to beat cur_wt, we need |W[a]| > npts - 2*cur_wt */
    int target_abs = npts - 2 * best_wt;

    uint64_t cur_w = M;
    uint64_t cur_q = 0ULL;
    int prev_gray = 0;
    int16_t a[64];

    for (int step = 0; step < 32768; ++step) {
        if (step > 0) {
            int gray = step ^ (step >> 1);
            int bit = __builtin_ctz((unsigned)(gray ^ prev_gray));
            prev_gray = gray;
            cur_q ^= g_quad_masks[bit];
            cur_w ^= g_quad_masks[bit];
        }
        /* Build signed array */
        a[0] = affine ? (int16_t)(1 - (int)((cur_w & 1ULL) << 1)) : 0;
        for (int x = 1; x < 64; ++x) {
            a[x] = (int16_t)(1 - (int)(((cur_w >> x) & 1ULL) << 1));
        }
        /* 6-stage in-place Walsh-Hadamard transform (64 points = 192 add/sub!) */
        for (int i = 0; i < 64; i += 2) {
            int16_t u = a[i], v = a[i + 1];
            a[i] = (int16_t)(u + v); a[i + 1] = (int16_t)(u - v);
        }
        for (int i = 0; i < 64; i += 4) {
            for (int j = 0; j < 2; ++j) {
                int16_t u = a[i + j], v = a[i + j + 2];
                a[i + j] = (int16_t)(u + v); a[i + j + 2] = (int16_t)(u - v);
            }
        }
        for (int i = 0; i < 64; i += 8) {
            for (int j = 0; j < 4; ++j) {
                int16_t u = a[i + j], v = a[i + j + 4];
                a[i + j] = (int16_t)(u + v); a[i + j + 4] = (int16_t)(u - v);
            }
        }
        for (int i = 0; i < 64; i += 16) {
            for (int j = 0; j < 8; ++j) {
                int16_t u = a[i + j], v = a[i + j + 8];
                a[i + j] = (int16_t)(u + v); a[i + j + 8] = (int16_t)(u - v);
            }
        }
        for (int i = 0; i < 64; i += 32) {
            for (int j = 0; j < 16; ++j) {
                int16_t u = a[i + j], v = a[i + j + 16];
                a[i + j] = (int16_t)(u + v); a[i + j + 16] = (int16_t)(u - v);
            }
        }
        for (int j = 0; j < 32; ++j) {
            int16_t u = a[j], v = a[j + 32];
            int16_t s0 = (int16_t)(u + v);
            int16_t s1 = (int16_t)(u - v);
            int ab0 = s0 < 0 ? -s0 : s0;
            int ab1 = s1 < 0 ? -s1 : s1;
            if (ab0 >= target_abs) {
                int cand_wt = (npts - ab0) >> 1;
                uint64_t lin = 0ULL;
                for (int b = 0; b < 6; ++b) if ((j >> b) & 1) lin ^= g_lin_masks[b];
                uint64_t cv = (cur_q ^ lin ^ ((s0 < 0) ? ~0ULL : 0ULL)) & mask_valid;
                if (cand_wt < best_wt) {
                    best_wt = cand_wt;
                    best_v = cv;
                    target_abs = npts - 2 * best_wt;
                } else if (want_neutral && cand_wt == orig_wt && best_wt == orig_wt && cv != 0ULL) {
                    neutral_seen++;
                    if (rng_int(rng, neutral_seen) == 0) neutral_v = cv;
                }
            }
            if (ab1 >= target_abs) {
                int k = j + 32;
                int cand_wt = (npts - ab1) >> 1;
                uint64_t lin = 0ULL;
                for (int b = 0; b < 6; ++b) if ((k >> b) & 1) lin ^= g_lin_masks[b];
                uint64_t cv = (cur_q ^ lin ^ ((s1 < 0) ? ~0ULL : 0ULL)) & mask_valid;
                if (cand_wt < best_wt) {
                    best_wt = cand_wt;
                    best_v = cv;
                    target_abs = npts - 2 * best_wt;
                } else if (want_neutral && cand_wt == orig_wt && best_wt == orig_wt && cv != 0ULL) {
                    neutral_seen++;
                    if (rng_int(rng, neutral_seen) == 0) neutral_v = cv;
                }
            }
        }
    }
    *out_best_v = best_v;
    if (out_neutral_v) *out_neutral_v = neutral_v;
    return best_wt;
}

/*
 * Build a dense 6-dimensional subspace V <= GF(2)^n from factors of `fs`, project all
 * factors in U cap V to a 64-bit mask M, run exact RM(2,6) solver, and apply strict win
 * (or optional neutral jump).
 */
typedef struct {
    int dim;
    uint64_t basis[6];
    int piv_bit[6];
    uint64_t rref[6];
    uint64_t rref_coord[6]; /* which combination of basis[0..dim-1] equals rref[i] */
} Subspace6;

static void sub6_init(Subspace6 *s) { s->dim = 0; }

/* Test if v is in span; if so return 6-bit coords (>=0), else return -1 */
static int sub6_coords(const Subspace6 *s, uint64_t v) {
    uint64_t cur = v;
    int coord = 0;
    for (int i = 0; i < s->dim; ++i) {
        if ((cur >> s->piv_bit[i]) & 1ULL) {
            cur ^= s->rref[i];
            coord ^= (int)s->rref_coord[i];
        }
    }
    return (cur == 0ULL) ? coord : -1;
}

static int sub6_add(Subspace6 *s, uint64_t v) {
    if (s->dim >= 6) return 0;
    uint64_t cur = v;
    int coord = 1 << s->dim;
    for (int i = 0; i < s->dim; ++i) {
        if ((cur >> s->piv_bit[i]) & 1ULL) {
            cur ^= s->rref[i];
            coord ^= (int)s->rref_coord[i];
        }
    }
    if (cur == 0ULL) return 0;
    int pb = __builtin_ctzll(cur);
    int idx = s->dim;
    s->basis[idx] = v;
    s->piv_bit[idx] = pb;
    s->rref[idx] = cur;
    s->rref_coord[idx] = (uint64_t)coord;
    s->dim++;
    return 1;
}

/* Count how many factors of fs lie in anchor + (V + <cand>), optionally forbidding anchor in V */
static int count_in_ext_aff(const FactorSet *fs, const Subspace6 *s, uint64_t anchor, uint64_t cand, int forbid_anchor) {
    Subspace6 tmp = *s;
    if (!sub6_add(&tmp, cand)) return -1;
    if (forbid_anchor && sub6_coords(&tmp, anchor) >= 0) return -1;
    int cnt = 0;
    for (int i = 0; i < fs->r; ++i) {
        if (sub6_coords(&tmp, fs->col[i] ^ anchor) >= 0) cnt++;
    }
    return cnt;
}

/* Try one dense 6D linear subspace OR 7D affine 6-flat (a + V, a not in V) exact RM(2,6) solve!
 * Returns delta (<0 strict win, 0 neutral applied, +1 no-op).
 */
static int rm26_subspace_lns_step(FactorSet *fs, Rng *rng, int allow_neutral) {
    int r = fs->r;
    if (r < 8) return 1;
    Subspace6 sub;
    sub6_init(&sub);

    int affine = rng_int(rng, 2); /* 50% linear 6D (V), 50% affine 6-flat (a + V, 7D!) */
    uint64_t anchor = affine ? fs->col[rng_int(rng, r)] : 0ULL;

    if (affine) {
        /* Seed affine 6-flat a + V with close differences and repeated differences while keeping anchor not in V */
        int i1 = rng_int(rng, r);
        int best_hd = 999;
        for (int tries = 0; tries < 24; ++tries) {
            int b = rng_int(rng, r);
            uint64_t d = fs->col[b] ^ anchor;
            if (d == 0ULL || d == anchor) continue;
            int hd = __builtin_popcountll(d);
            if (hd < best_hd) { best_hd = hd; i1 = b; }
        }
        uint64_t d0 = fs->col[i1] ^ anchor;
        if (d0 != 0ULL && d0 != anchor) {
            sub6_add(&sub, d0);
            for (int a = 0; a < r && sub.dim < 5; ++a) {
                uint64_t partner = fs->col[a] ^ d0;
                if (partner > fs->col[a] && fs_contains(fs, partner) >= 0) {
                    uint64_t da = fs->col[a] ^ anchor;
                    Subspace6 tmp = sub;
                    if (sub6_add(&tmp, da) && sub6_coords(&tmp, anchor) < 0) sub = tmp;
                }
            }
        }
    } else {
        int strategy = rng_int(rng, 3);
        if (strategy == 0) {
            int i0 = rng_int(rng, r);
            int i1 = rng_int(rng, r);
            if (i0 == i1) i1 = (i0 + 1) % r;
            uint64_t d0 = fs->col[i0] ^ fs->col[i1];
            sub6_add(&sub, fs->col[i0]);
            sub6_add(&sub, fs->col[i1]);
            for (int a = 0; a < r && sub.dim < 5; ++a) {
                uint64_t partner = fs->col[a] ^ d0;
                if (partner > fs->col[a] && fs_contains(fs, partner) >= 0) sub6_add(&sub, fs->col[a]);
            }
        } else if (strategy == 1) {
            int best_a = rng_int(rng, r), best_b = (best_a + 1) % r;
            int best_hd = 999;
            for (int tries = 0; tries < 24; ++tries) {
                int b = rng_int(rng, r);
                if (b == best_a) continue;
                int hd = __builtin_popcountll(fs->col[best_a] ^ fs->col[b]);
                if (hd < best_hd) { best_hd = hd; best_b = b; }
            }
            sub6_add(&sub, fs->col[best_a]);
            sub6_add(&sub, fs->col[best_b]);
        } else {
            for (int t = 0; t < 3; ++t) sub6_add(&sub, fs->col[rng_int(rng, r)]);
        }
    }

    /* Greedily grow subspace to dim 6 maximizing |U cap (anchor + V)|! */
    while (sub.dim < 6) {
        int best_cnt = -1;
        uint64_t best_vec = 0ULL;
        int step_n = (r <= 50) ? r : 36;
        for (int s = 0; s < step_n; ++s) {
            int idx = (r <= 50) ? s : rng_int(rng, r);
            uint64_t cand = fs->col[idx] ^ anchor;
            if (cand == 0ULL || sub6_coords(&sub, cand) >= 0) continue;
            int c = count_in_ext_aff(fs, &sub, anchor, cand, affine);
            if (c > best_cnt || (c == best_cnt && c >= 0 && (rng_next(rng) & 3ULL) == 0ULL)) {
                best_cnt = c;
                best_vec = cand;
            }
        }
        if (best_vec == 0ULL) break;
        sub6_add(&sub, best_vec);
    }
    if (sub.dim < 6) return 1;
    if (affine && sub6_coords(&sub, anchor) >= 0) return 1; /* Double-check soundness invariant */

    /* Extract 64-bit mask M of all factors in U cap (anchor + V) */
    uint64_t M = 0ULL;
    for (int i = 0; i < r; ++i) {
        int c = sub6_coords(&sub, fs->col[i] ^ anchor);
        if (c >= (affine ? 0 : 1)) M |= 1ULL << c;
    }
    int orig_wt = __builtin_popcountll(M);
    if (orig_wt < (affine ? 8 : 7)) return 1;

    uint64_t best_v = 0ULL, neutral_v = 0ULL;
    int new_wt = solve_rm26_exact(M, &best_v, &neutral_v, allow_neutral, affine, rng);

    uint64_t use_v = 0ULL;
    int ret = 1;
    if (new_wt < orig_wt && best_v != 0ULL) {
        use_v = best_v;
        ret = new_wt - orig_wt;
    } else if (allow_neutral && neutral_v != 0ULL) {
        use_v = neutral_v;
        ret = 0;
    }
    if (use_v != 0ULL) {
        uint64_t bits = affine ? use_v : (use_v & ~1ULL);
        while (bits) {
            int x = __builtin_ctzll(bits);
            bits &= bits - 1ULL;
            uint64_t vec = anchor;
            for (int b = 0; b < 6; ++b) {
                if ((x >> b) & 1) vec ^= sub.basis[b];
            }
            if (vec != 0ULL && fs->r < MAX_R) {
                fs->col[fs->r++] = vec;
            }
        }
        canonicalize(fs);
    }
    return ret;
}

/* --- Fast 4-Flat (RM(n-4,n) weight 15/16) Reduction & Anchored 4-Cube Perturbation ----------- */

typedef struct {
    uint64_t diff;
    uint16_t i;
    uint16_t j;
} PairDiff;

static int cmp_pairdiff(const void *a, const void *b) {
    uint64_t x = ((const PairDiff *)a)->diff;
    uint64_t y = ((const PairDiff *)b)->diff;
    return (x > y) - (x < y);
}

static int apply_4flat_if_better(FactorSet *fs, uint64_t base, uint64_t d1, uint64_t d2, uint64_t d3, uint64_t d4, int allow_neutral) {
    uint64_t pts[16];
    int n_pts = 0;
    int in_cnt = 0;
    for (int m = 0; m < 16; ++m) {
        uint64_t v = base;
        if (m & 1) v ^= d1;
        if (m & 2) v ^= d2;
        if (m & 4) v ^= d3;
        if (m & 8) v ^= d4;
        /* Check uniqueness (flat must be full 4D!) */
        for (int k = 0; k < n_pts; ++k) if (pts[k] == v) return 0;
        pts[n_pts++] = v;
        if (v != 0ULL && fs_contains(fs, v) >= 0) in_cnt++;
    }
    int has_zero = 0;
    for (int k = 0; k < 16; ++k) if (pts[k] == 0ULL) has_zero = 1;
    int nz = 16 - has_zero;
    int new_in = nz - in_cnt;
    if (new_in < in_cnt || (allow_neutral && new_in == in_cnt && in_cnt >= 7)) {
        for (int k = 0; k < 16; ++k) {
            if (pts[k] != 0ULL && fs->r < MAX_R) fs->col[fs->r++] = pts[k];
        }
        canonicalize(fs);
        return (new_in < in_cnt) ? (in_cnt - new_in) : -1; /* -1 signals neutral applied */
    }
    return 0;
}

static int four_flat_descend(FactorSet *fs) {
    int r = fs->r;
    if (r < 8) return 0;
    int np = r * (r - 1) / 2;
    PairDiff *pd = (PairDiff *)malloc((size_t)np * sizeof(PairDiff));
    if (!pd) return 0;
    int idx = 0;
    for (int i = 0; i < r; ++i) {
        for (int j = i + 1; j < r; ++j) {
            pd[idx].diff = fs->col[i] ^ fs->col[j];
            pd[idx].i = (uint16_t)i;
            pd[idx].j = (uint16_t)j;
            idx++;
        }
    }
    qsort(pd, (size_t)np, sizeof(PairDiff), cmp_pairdiff);

    /* Find repeated differences -> 2-planes {a, a^d, b, b^d} */
    int improved = 0;
    int p = 0;
    while (p < np && !improved) {
        int q = p + 1;
        while (q < np && pd[q].diff == pd[p].diff) q++;
        int cnt = q - p;
        if (cnt >= 2) {
            int lim = cnt < 24 ? cnt : 24;
            uint64_t d1 = pd[p].diff;
            for (int a = 0; a < lim && !improved; ++a) {
                uint64_t base = fs->col[pd[p + a].i];
                for (int b = a + 1; b < lim && !improved; ++b) {
                    uint64_t d2 = base ^ fs->col[pd[p + b].i];
                    if (d2 == 0ULL || d2 == d1) continue;
                    /* Group remaining factors + 0 into cosets of span(d1, d2) */
                    /* Check cosets with >= 2 factors + any other coset */
                    uint64_t coset_rep[MAX_R + 1];
                    int coset_sz[MAX_R + 1];
                    int n_cosets = 0;
                    for (int k = 0; k <= r; ++k) {
                        uint64_t v = (k == r) ? 0ULL : fs->col[k];
                        uint64_t c0 = v ^ base;
                        uint64_t c1 = c0 ^ d1;
                        uint64_t c2 = c0 ^ d2;
                        uint64_t c3 = c1 ^ d2;
                        uint64_t rep = c0;
                        if (c1 < rep) rep = c1;
                        if (c2 < rep) rep = c2;
                        if (c3 < rep) rep = c3;
                        if (rep == 0ULL) continue;
                        int found = -1;
                        for (int ci = 0; ci < n_cosets; ++ci) {
                            if (coset_rep[ci] == rep) { found = ci; break; }
                        }
                        if (found >= 0) {
                            coset_sz[found]++;
                        } else {
                            coset_rep[n_cosets] = rep;
                            coset_sz[n_cosets] = 1;
                            n_cosets++;
                        }
                    }
                    for (int c1 = 0; c1 < n_cosets && !improved; ++c1) {
                        if (coset_sz[c1] < 2) continue;
                        for (int c2 = 0; c2 < n_cosets && !improved; ++c2) {
                            if (c2 == c1) continue;
                            if (coset_sz[c1] + coset_sz[c2] + 4 < 8) continue;
                            int res = apply_4flat_if_better(fs, base, d1, d2, coset_rep[c1], coset_rep[c2], 0);
                            if (res > 0) { improved = res; break; }
                        }
                    }
                }
            }
        }
        p = q;
    }
    free(pd);
    return improved;
}

static int four_flat_flip_step(FactorSet *fs, Rng *rng, int allow_plus2) {
    int r = fs->r;
    if (r < 7) return 0;
    /* Sample random 2-planes via repeated XOR differences or random anchors */
    for (int tries = 0; tries < 48; ++tries) {
        int i0 = rng_int(rng, r), i1 = rng_int(rng, r);
        if (i0 == i1) continue;
        uint64_t base = fs->col[i0];
        uint64_t d1 = base ^ fs->col[i1];
        /* Look for another pair sharing d1 */
        uint64_t d2 = 0ULL;
        int start = rng_int(rng, r);
        for (int s = 0; s < r; ++s) {
            int k = (start + s) % r;
            if (k == i0 || k == i1) continue;
            uint64_t partner = fs->col[k] ^ d1;
            if (partner != 0ULL && fs_contains(fs, partner) >= 0) {
                d2 = base ^ fs->col[k];
                if (d2 != 0ULL && d2 != d1) break;
            }
        }
        if (d2 == 0ULL) continue;
        /* Now we have a 2-plane (4 factors). Pick two random coset representatives d3, d4 from fs! */
        uint64_t d3 = base ^ fs->col[rng_int(rng, r)];
        uint64_t d4 = base ^ fs->col[rng_int(rng, r)];
        if (d3 == 0ULL || d4 == 0ULL) continue;
        uint64_t pts[16];
        int n_pts = 0, in_cnt = 0, has_zero = 0, dup = 0;
        for (int m = 0; m < 16; ++m) {
            uint64_t v = base;
            if (m & 1) v ^= d1;
            if (m & 2) v ^= d2;
            if (m & 4) v ^= d3;
            if (m & 8) v ^= d4;
            for (int k = 0; k < n_pts; ++k) if (pts[k] == v) { dup = 1; break; }
            if (dup) break;
            pts[n_pts++] = v;
            if (v == 0ULL) has_zero = 1;
            else if (fs_contains(fs, v) >= 0) in_cnt++;
        }
        if (dup) continue;
        int nz = 16 - has_zero;
        int new_in = nz - in_cnt;
        int max_new = allow_plus2 ? (in_cnt + 2) : in_cnt;
        if (new_in <= max_new && in_cnt >= 6) {
            for (int k = 0; k < 16; ++k) {
                if (pts[k] != 0ULL && fs->r < MAX_R) fs->col[fs->r++] = pts[k];
            }
            canonicalize(fs);
            return 1;
        }
    }
    return 0;
}

static void anchored_4cube_perturb(FactorSet *fs, Rng *rng) {
    int r = fs->r;
    if (r < 5 || r > MAX_R - 16) return;
    /* Pick 5 factors with spanning dim 4 (anchored 4-flat) */
    uint64_t base = fs->col[rng_int(rng, r)];
    uint64_t dirs[4];
    int got = 0;
    for (int tries = 0; tries < 64 && got < 4; ++tries) {
        uint64_t d = base ^ fs->col[rng_int(rng, r)];
        if (d == 0ULL) continue;
        /* Check linear independence against dirs[0..got-1] */
        int dep = 0;
        for (int mask = 1; mask < (1 << got); ++mask) {
            uint64_t x = 0ULL;
            for (int b = 0; b < got; ++b) if ((mask >> b) & 1) x ^= dirs[b];
            if (x == d) { dep = 1; break; }
        }
        if (!dep) dirs[got++] = d;
    }
    if (got < 4) return;
    for (int m = 0; m < 16; ++m) {
        uint64_t v = base;
        if (m & 1) v ^= dirs[0];
        if (m & 2) v ^= dirs[1];
        if (m & 4) v ^= dirs[2];
        if (m & 8) v ^= dirs[3];
        if (v != 0ULL && fs->r < MAX_R) fs->col[fs->r++] = v;
    }
    canonicalize(fs);
}

/* Collision-aware Sub-Tensor Ruin-and-Recreate LNS:
 * Ruin a subset A of size k = 14..28 (either coordinate-clustered, XOR-clustered, or random),
 * perform fast local Flip-Graph + RM(2,6) + TODD moves on A alone, and check merged |A' ^ (U \ A)|!
 */
static void subtensor_lns(FactorSet *fs, Rng *rng) {
    int r = fs->r;
    if (r < 24) return;
    int k = 14 + rng_int(rng, 15);
    if (k > r - 6) k = r - 6;

    int chosen[MAX_R];
    memset(chosen, 0, (size_t)r * sizeof(int));
    int n_ch = 0;
    int pick_mode = rng_int(rng, 3);
    if (pick_mode == 0) {
        /* Coordinate-clustered: pick a bit with moderate support */
        int bit = rng_int(rng, fs->n);
        for (int i = 0; i < r && n_ch < k; ++i) {
            if ((fs->col[i] >> bit) & 1ULL) { chosen[i] = 1; n_ch++; }
        }
    } else if (pick_mode == 1) {
        /* Hamming-clustered around a seed factor */
        uint64_t seed = fs->col[rng_int(rng, r)];
        int idxs[MAX_R], dists[MAX_R];
        for (int i = 0; i < r; ++i) {
            idxs[i] = i;
            dists[i] = __builtin_popcountll(fs->col[i] ^ seed) * 4 + rng_int(rng, 4);
        }
        /* Partial selection of smallest k */
        for (int s = 0; s < k; ++s) {
            int bi = s;
            for (int j = s + 1; j < r; ++j) if (dists[j] < dists[bi]) bi = j;
            int ti = idxs[s]; idxs[s] = idxs[bi]; idxs[bi] = ti;
            int td = dists[s]; dists[s] = dists[bi]; dists[bi] = td;
            chosen[idxs[s]] = 1;
            n_ch++;
        }
    }
    while (n_ch < k) {
        int i = rng_int(rng, r);
        if (!chosen[i]) { chosen[i] = 1; n_ch++; }
    }

    FactorSet A, B;
    A.n = fs->n; A.r = 0;
    B.n = fs->n; B.r = 0;
    for (int i = 0; i < r; ++i) {
        if (chosen[i]) A.col[A.r++] = fs->col[i];
        else B.col[B.r++] = fs->col[i];
    }
    canonicalize(&A);
    canonicalize(&B);

    /* Fast flip-graph scramble + RM(2,6) + TODD on tiny sub-tensor A! */
    FactorSet best_merged = *fs;
    for (int step = 0; step < 8; ++step) {
        int mv = rng_int(rng, 3);
        if (mv == 0) todd_flip_step(&A, rng, 2, 16);
        else if (mv == 1) rm26_subspace_lns_step(&A, rng, 1);
        else anchored_4cube_perturb(&A, rng);
        todd_descend_cap(&A, rng, 200);
        if (A.r + B.r <= MAX_R) {
            FactorSet merged = B;
            for (int i = 0; i < A.r; ++i) merged.col[merged.r++] = A.col[i];
            canonicalize(&merged);
            if (merged.r < best_merged.r || (merged.r == best_merged.r && rng_int(rng, 3) == 0)) {
                best_merged = merged;
            }
        }
    }
    *fs = best_merged;
}

/* Full local descent: TODD + 4-flat + exact RM(2,6) Subspace LNS */
static void full_descend(FactorSet *fs, Rng *rng, int rm26_probes, int pair_cap) {
    while (1) {
        int prev_r = fs->r;
        todd_descend_cap(fs, rng, pair_cap);
        while (four_flat_descend(fs) > 0) {
            todd_descend_cap(fs, rng, pair_cap);
        }
        int rm_won = 0;
        for (int p = 0; p < rm26_probes; ++p) {
            int res = rm26_subspace_lns_step(fs, rng, 0);
            if (res < 0) {
                rm_won = 1;
                break;
            }
        }
        if (!rm_won && fs->r == prev_r) break;
    }
}

/* --- Randomized GL(n, F_2)-Sheared Symplectic Gaussian Elimination (RSGE) CP-Seed Generator --- */

/*
 * Generate a completely fresh, independent valid Waring decomposition of `ref` by:
 *   1. Applying `n_shears` random invertible GL(n, F_2) basis changes to `ref`.
 *   2. Eliminating all cubic entries via randomized Symplectic Gaussian Elimination
 *      (picking minimum-rank or random active slice, decomposing alternating slice M_k
 *      into symplectic pairs u v^T + v u^T, emitting 7 Waring factors per CCZ(e_k, u, v)).
 *   3. Fixing residual quadratic entries (via 3-factor CS(u, v) = {u, v, u^v}) and linear
 *      entries (via 1-factor T(e_a)), then transforming back to the original basis!
 * Runs in ~20 microseconds and jumps into completely disjoint basins of the RM(n-4, n) coset!
 */
static int rsge_fresh_seed(const RefTensor *ref, FactorSet *out, Rng *rng, int n_shears) {
    int n = ref->n;
    /* Maintain basis transform: new_e[i] in original coordinates, and inv_e[i] (transpose inverse).
       Actually simpler: maintain `row_map[i]` = image of original coord i under shear, OR transform
       the tensor directly under elementary shears `e_i <- e_i + e_j`!
       Wait: under coordinate shear `x'_j = x_j + x_i` (so `e'_i = e_i + e_j` in basis):
       - For tensor S: S'(a, b, c) where a=i adds S(j, b, c); then b=i adds S(a, j, c); then c=i adds S(a, b, j)!
       - For lifting a factor u' back to original basis: u_orig[i] = u'[i], u_orig[j] ^= u'[i]?
         Check: u' . x' = sum_k u'[k] x'_k = u'[j] (x_j + x_i) + ... => original vector has bit i ^= bit j!
       Let's verify: if `lift_basis[k]` starts as `1ULL << k` (original vector for e'_k):
         When we replace basis vector `e_i <- e_i + e_j`:
         In `S'`, slice `i` becomes `S_i + S_j` (applied symmetrically on all 3 indices!):
           Step 1 (index a): for all b: tri[i][b] ^= tri[j][b]
           Step 2 (index b): for all a: tri[a][i] ^= tri[a][j]
           Step 3 (index c): for all a, b: if ((tri[a][b] >> j) & 1) tri[a][b] ^= (1ULL << i);
         Wait: check Step 3 carefully!
           S'(a, b, i) = S(a, b, e_i + e_j) = S(a, b, i) ^ S(a, b, j)!
           YES! If bit j of tri[a][b] is 1, flip bit i of tri[a][b]!
         Now check lifting a factor u' (whose tensor in primed coords is S'):
           We want u_orig such that `u_orig . (B x) = u' . x` for all x, where B maps `e_i -> e_i + e_j`
           (column i of B is e_i + e_j, so `(B^T u_orig)[i] = u_orig[i] ^ u_orig[j] = u'[i]`).
           Wait: `u_orig = (B^T)^{-1} u'`! Since B is elementary (B^2 = I!), `(B^T)^{-1} = B^T`!
           So applying the shears in REVERSE order to `u'` with `if (u[j]) u[i] ^= 1`?
           Let's just track the exact `n` linear forms `inv_row[k]` such that `u_orig = XOR_{k: u'[k]=1} inv_row[k]`!
           Initially `inv_row[k] = 1ULL << k`.
           Check invariant: `S'(x) = S(B x)` where `B e_k = b_col[k]`, and `u' . x = u_orig . (B x)` iff
           `u'[k] = u_orig . b_col[k]`, so `u_orig = (B^T)^{-1} u'`.
           When `B_new = B * E_{ij}` (col i of B gets `col_i ^= col_j`):
           `(B_new^T)^{-1} = (E_{ij}^T B^T)^{-1} = (B^T)^{-1} E_{ij}^T`!
           Column j of `E_{ij}^T` has 1s at i and j, so `inv_row[j] ^= inv_row[i]`!!
           Let's check on 2 bits (i=0, j=1):
             B = [[1,0],[1,1]] (B e_0 = e_0+e_1, B e_1 = e_1).
             B^T = [[1,1],[0,1]], (B^T)^{-1} = [[1,1],[0,1]].
             Col 0 of (B^T)^{-1} is [1,0] = e_0; Col 1 is [1,1] = e_0+e_1 = inv_row[1] ^ inv_row[0]!
             EXACT!! And we ALWAYS verify the resulting FactorSet against `ref` with `verify_tensor_eq`!
    */
    uint64_t tri[MAX_N][MAX_N];
    memcpy(tri, ref->tri, sizeof(tri));
    uint64_t lift_col[MAX_N];
    for (int k = 0; k < n; ++k) lift_col[k] = 1ULL << k;

    for (int s = 0; s < n_shears; ++s) {
        int i = rng_int(rng, n);
        int j = rng_int(rng, n);
        if (i == j) continue;
        /* S'(e_i, ., .) += S(e_j, ., .) symmetrically on all 3 indices */
        for (int b = 0; b < n; ++b) tri[i][b] ^= tri[j][b];
        for (int a = 0; a < n; ++a) tri[a][i] ^= tri[a][j];
        uint64_t bit_i = 1ULL << i;
        for (int a = 0; a < n; ++a) {
            for (int b = 0; b < n; ++b) {
                if ((tri[a][b] >> j) & 1ULL) tri[a][b] ^= bit_i;
            }
        }
        lift_col[j] ^= lift_col[i];
    }

    /* Extract pure-cubic part C[a][b] (clear diagonal entries a==b and bits a, b from tri[a][b]) */
    uint64_t C[MAX_N][MAX_N];
    for (int a = 0; a < n; ++a) {
        for (int b = 0; b < n; ++b) {
            if (a == b) C[a][b] = 0ULL;
            else C[a][b] = tri[a][b] & ~((1ULL << a) | (1ULL << b));
        }
    }

    /* Temporary factor buffer (can be > MAX_R before cancellation, so use 2048 buffer!) */
    uint64_t buf[2048];
    int nb = 0;

    int active[MAX_N];
    for (int k = 0; k < n; ++k) active[k] = 1;
    uint64_t active_mask = (n == 64) ? ~0ULL : ((1ULL << n) - 1ULL);

    /* Eliminate coordinates via randomized min-degree / min-rank Symplectic Gaussian Elimination */
    for (int step = 0; step < n; ++step) {
        /* Pick an active coordinate k with small nonzero rows in C[k] */
        int best_k = -1, best_score = 999999;
        for (int k = 0; k < n; ++k) {
            if (!active[k]) continue;
            int deg = 0;
            for (int a = 0; a < n; ++a) {
                if (active[a] && (C[k][a] & active_mask)) deg += __builtin_popcountll(C[k][a] & active_mask);
            }
            if (deg == 0) { best_k = k; best_score = 0; break; }
            int score = deg * 4 + rng_int(rng, 12);
            if (score < best_score) { best_score = score; best_k = k; }
        }
        if (best_k < 0) break;
        int k = best_k;
        uint64_t ek = 1ULL << k;
        active[k] = 0;
        active_mask &= ~ek;

        /* Symplectic decomposition of alternating matrix M[a] = C[k][a] & active_mask */
        uint64_t M[MAX_N];
        for (int a = 0; a < n; ++a) M[a] = active[a] ? (C[k][a] & active_mask) : 0ULL;

        while (1) {
            /* Pick random nonzero row a of M */
            int nz_rows[MAX_N], n_nz = 0;
            for (int a = 0; a < n; ++a) if (M[a]) nz_rows[n_nz++] = a;
            if (n_nz == 0) break;
            int a = nz_rows[rng_int(rng, n_nz)];
            /* Pick random set bit b in M[a] */
            uint64_t ma = M[a];
            int pop = __builtin_popcountll(ma);
            int pick = rng_int(rng, pop);
            int b = -1;
            uint64_t tmp = ma;
            while (tmp) {
                int bit = __builtin_ctzll(tmp);
                tmp &= tmp - 1ULL;
                if (pick-- == 0) { b = bit; break; }
            }
            uint64_t u = M[a];
            uint64_t v = M[b];
            /* Subtract u v^T + v u^T from M */
            for (int c = 0; c < n; ++c) {
                if ((u >> c) & 1ULL) M[c] ^= v;
                if ((v >> c) & 1ULL) M[c] ^= u;
            }
            /* Emit 7 Waring factors of CCZ(ek, u, v) into buf! */
            if (nb + 8 < 2048) {
                buf[nb++] = ek;
                buf[nb++] = u;
                buf[nb++] = v;
                buf[nb++] = ek ^ u;
                buf[nb++] = ek ^ v;
                buf[nb++] = u ^ v;
                buf[nb++] = ek ^ u ^ v;
            }
        }
        /* Clear k from C */
        for (int a = 0; a < n; ++a) { C[k][a] = 0ULL; C[a][k] = 0ULL; }
    }

    /* Compute residual quadratic & linear tensor in primed coordinates */
    uint64_t cur_tri[MAX_N][MAX_N];
    memset(cur_tri, 0, sizeof(cur_tri));
    for (int t = 0; t < nb; ++t) {
        uint64_t u = buf[t];
        uint64_t m1 = u;
        while (m1) {
            int a = __builtin_ctzll(m1); m1 &= m1 - 1ULL;
            uint64_t m2 = u;
            while (m2) {
                int b = __builtin_ctzll(m2); m2 &= m2 - 1ULL;
                cur_tri[a][b] ^= u;
            }
        }
    }
    /* Fix residual quadratic Q[a][b] = (tri[a][a] ^ cur_tri[a][a]) bit b for a < b using
     * single-coordinate CS(a,b) = {e_a, e_b, e_a ^ e_b} (ZERO cubic part, exact quadratic (a,b), ZERO linear!). */
    for (int a = 0; a < n; ++a) {
        uint64_t row = (tri[a][a] ^ cur_tri[a][a]) >> (a + 1);
        int b = a + 1;
        while (row) {
            int step = __builtin_ctzll(row);
            b += step;
            row >>= (step + 1);
            if (nb + 3 < 2048) {
                uint64_t ea = 1ULL << a;
                uint64_t eb = 1ULL << b;
                buf[nb++] = ea;
                buf[nb++] = eb;
                buf[nb++] = ea ^ eb;
            }
            b++;
        }
    }
    /* Fix residual linear L[a] = ((tri[a][a] ^ cur_tri_after_Q[a][a]) >> a) & 1 */
    uint64_t cur_lin = 0ULL;
    for (int t = 0; t < nb; ++t) cur_lin ^= buf[t];
    uint64_t ref_lin = 0ULL;
    for (int a = 0; a < n; ++a) if ((tri[a][a] >> a) & 1ULL) ref_lin |= 1ULL << a;
    uint64_t diff_lin = cur_lin ^ ref_lin;
    while (diff_lin && nb < 2048) {
        int a = __builtin_ctzll(diff_lin);
        diff_lin &= diff_lin - 1ULL;
        buf[nb++] = 1ULL << a;
    }

    /* Deduplicate (odd multiplicities) in primed coordinates */
    qsort(buf, (size_t)nb, sizeof(uint64_t), cmp_u64);
    int nr = 0, idx = 0;
    while (idx < nb) {
        uint64_t v = buf[idx];
        if (v == 0ULL) { idx++; continue; }
        int j = idx + 1;
        while (j < nb && buf[j] == v) j++;
        if ((j - idx) & 1) buf[nr++] = v;
        idx = j;
    }
    if (nr > MAX_R) return 0;

    /* Lift back to original basis using lift_col[] */
    out->n = n;
    out->r = nr;
    for (int t = 0; t < nr; ++t) {
        uint64_t w = buf[t];
        uint64_t orig = 0ULL;
        while (w) {
            int k = __builtin_ctzll(w);
            w &= w - 1ULL;
            orig ^= lift_col[k];
        }
        out->col[t] = orig;
    }
    canonicalize(out);
    return verify_tensor_eq(out, ref);
}

/* --- Multi-Threaded Shared Elite Pool -------------------------------------------------------- */

typedef struct {
    RefTensor ref;
    FactorSet init_sets[MAX_INIT_SETS];
    int n_init;
    double deadline;
    int target_t;
    uint64_t base_seed;

    pthread_mutex_t mu;
    FactorSet best;
    FactorSet pool[POOL_CAP];
    uint64_t pool_hash[POOL_CAP];
    int pool_n;
    _Atomic int stop_flag;
    _Atomic uint64_t total_iters;
    _Atomic uint64_t total_rm26;
} SharedState;

static void pool_submit(SharedState *st, const FactorSet *cand) {
    if (cand->r > st->best.r + 2) return;
    uint64_t h = hash_fs(cand);
    pthread_mutex_lock(&st->mu);
    if (cand->r < st->best.r) {
        if (verify_tensor_eq(cand, &st->ref)) {
            st->best = *cand;
            fprintf(stderr, "[NEW BEST] T=%d (r=%d, hash=%016" PRIx64 ")\n",
                    cand->r, cand->r, h);
            if (st->target_t > 0 && cand->r <= st->target_t) {
                atomic_store(&st->stop_flag, 1);
            }
        }
    }
    /* Insert into diverse elite pool */
    for (int i = 0; i < st->pool_n; ++i) {
        if (st->pool_hash[i] == h) { pthread_mutex_unlock(&st->mu); return; }
    }
    if (st->pool_n < POOL_CAP) {
        st->pool[st->pool_n] = *cand;
        st->pool_hash[st->pool_n] = h;
        st->pool_n++;
    } else {
        /* Replace worst element in pool if cand is at least as good */
        int worst = 0;
        for (int i = 1; i < st->pool_n; ++i) {
            if (st->pool[i].r > st->pool[worst].r) worst = i;
        }
        if (cand->r <= st->pool[worst].r) {
            st->pool[worst] = *cand;
            st->pool_hash[worst] = h;
        }
    }
    pthread_mutex_unlock(&st->mu);
}

typedef struct {
    SharedState *st;
    int tid;
} WorkerArg;

static void *worker_main(void *arg) {
    WorkerArg *wa = (WorkerArg *)arg;
    SharedState *st = wa->st;
    Rng rng;
    rng_seed(&rng, st->base_seed + (uint64_t)(wa->tid + 1) * 0x9e3779b97f4a7c15ULL);

    FactorSet cur = st->init_sets[wa->tid % st->n_init];
    /* Half of threads start from completely fresh GL(n,F_2)-sheared RSGE CP-seeds! */
    if ((wa->tid & 1) == 1) {
        FactorSet fresh;
        if (rsge_fresh_seed(&st->ref, &fresh, &rng, rng_int(&rng, 24))) {
            cur = fresh;
        }
    }
    full_descend(&cur, &rng, 16, 400);
    pool_submit(st, &cur);

    /* Persistent trajectory state for genuine deep simulated annealing / explosion-and-collapse */
    FactorSet traj = cur;
    int stale = 0;

    uint64_t iters = 0;
    while (!atomic_load(&st->stop_flag) && wall_seconds() < st->deadline) {
        iters++;
        pthread_mutex_lock(&st->mu);
        int cur_best_r = st->best.r;
        FactorSet snap_best = st->best;
        FactorSet snap_pool = (st->pool_n > 0) ? st->pool[rng_int(&rng, st->pool_n)] : st->best;
        pthread_mutex_unlock(&st->mu);

        int mv = rng_int(&rng, 100);
        if (mv < 28) {
            /* Persistent trajectory: deep neutral TODD + 4-flat (8<->8) + RM(2,6) flip-graph walk! */
            cur = (stale > 30 || traj.r > cur_best_r + 12) ? snap_pool : traj;
            if (stale > 30) stale = 0;
            int steps = 3 + rng_int(&rng, 8);
            for (int s = 0; s < steps; ++s) {
                int sub_m = rng_int(&rng, 4);
                if (sub_m == 0) {
                    rm26_subspace_lns_step(&cur, &rng, 1);
                    atomic_fetch_add(&st->total_rm26, 1);
                } else if (sub_m == 1) {
                    four_flat_flip_step(&cur, &rng, 0);
                } else {
                    todd_flip_step(&cur, &rng, 0, 18);
                }
            }
            todd_descend_cap(&cur, &rng, 250);
            if (cur.r <= traj.r + 2) { traj = cur; stale = 0; } else stale++;
        } else if (mv < 55) {
            /* Deep Explosion-and-Collapse (2..4 anchored 4-cubes + 7->9 4-flat + TODD up, then collapse) */
            cur = (rng_int(&rng, 3) == 0) ? snap_best : snap_pool;
            int n_cubes = 2 + rng_int(&rng, 3);
            for (int c = 0; c < n_cubes; ++c) anchored_4cube_perturb(&cur, &rng);
            four_flat_flip_step(&cur, &rng, 1);
            todd_flip_step(&cur, &rng, 2, 16);
            todd_descend_cap(&cur, &rng, 260);
            while (four_flat_descend(&cur) > 0) todd_descend_cap(&cur, &rng, 260);
        } else if (mv < 78) {
            /* Collision-aware Sub-Tensor Ruin-and-Recreate LNS + global descent */
            cur = snap_pool;
            subtensor_lns(&cur, &rng);
            todd_descend_cap(&cur, &rng, 250);
        } else {
            /* Exact RM(2,6) neutral flip-graph jumps + 7->9 4-flat + slight-up TODD + descent */
            cur = snap_pool;
            int jumps = 2 + rng_int(&rng, 3);
            for (int j = 0; j < jumps; ++j) {
                rm26_subspace_lns_step(&cur, &rng, 1);
                atomic_fetch_add(&st->total_rm26, 1);
            }
            four_flat_flip_step(&cur, &rng, 1);
            todd_flip_step(&cur, &rng, 2, 20);
            todd_descend_cap(&cur, &rng, 250);
        }
        (void)rsge_fresh_seed;

        /* Quick RM(2,6) probe + full polish when candidate is <= cur_best_r + 1 */
        if (cur.r <= cur_best_r + 1) {
            for (int p = 0; p < 8; ++p) {
                if (rm26_subspace_lns_step(&cur, &rng, 0) < 0) {
                    todd_descend_cap(&cur, &rng, 300);
                }
            }
            if (cur.r <= cur_best_r) {
                full_descend(&cur, &rng, 12, 700);
            }
        }
        pool_submit(st, &cur);
        if ((iters & 7ULL) == 0ULL) {
            atomic_fetch_add(&st->total_iters, 8);
        }
    }
    (void)todd_descend;
    return NULL;
}

/* --- Main CLI -------------------------------------------------------------------------------- */

int main(int argc, char **argv) {
    if (argc < 6) {
        fprintf(stderr, "Usage: %s <input> <output> <seconds> <threads> <seed> [target_t]\n", argv[0]);
        return 2;
    }
    init_rm26_tables();

    const char *in_path = argv[1];
    const char *out_path = argv[2];
    double seconds = atof(argv[3]);
    int threads = atoi(argv[4]);
    uint64_t seed = strtoull(argv[5], NULL, 10);
    int target_t = (argc >= 7) ? atoi(argv[6]) : 0;
    if (threads < 1) threads = 1;
    if (threads > 64) threads = 64;

    FILE *fp = fopen(in_path, "r");
    if (!fp) { fprintf(stderr, "Cannot open input %s\n", in_path); return 1; }

    SharedState st;
    memset(&st, 0, sizeof(st));
    st.base_seed = seed;
    st.target_t = target_t;
    pthread_mutex_init(&st.mu, NULL);

    int n_in = 0, r_in = 0;
    while (st.n_init < MAX_INIT_SETS && fscanf(fp, "%d %d", &n_in, &r_in) == 2) {
        if (n_in < 1 || n_in > MAX_N || r_in < 0 || r_in > MAX_R) {
            fprintf(stderr, "Invalid n=%d or r=%d\n", n_in, r_in);
            fclose(fp);
            return 1;
        }
        FactorSet fs;
        fs.n = n_in;
        fs.r = r_in;
        for (int i = 0; i < r_in; ++i) {
            if (fscanf(fp, "%" SCNu64, &fs.col[i]) != 1) {
                fprintf(stderr, "Truncated factor list\n");
                fclose(fp);
                return 1;
            }
        }
        canonicalize(&fs);
        if (st.n_init == 0) {
            compute_tensor(&fs, &st.ref);
            st.best = fs;
        } else {
            if (!verify_tensor_eq(&fs, &st.ref)) {
                fprintf(stderr, "Init set %d tensor mismatch!\n", st.n_init);
                fclose(fp);
                return 1;
            }
            if (fs.r < st.best.r) st.best = fs;
        }
        st.init_sets[st.n_init++] = fs;
    }
    fclose(fp);
    if (st.n_init == 0) { fprintf(stderr, "No factor sets loaded\n"); return 1; }

    /* Seed initial pool */
    for (int i = 0; i < st.n_init; ++i) {
        pool_submit(&st, &st.init_sets[i]);
    }
    st.deadline = wall_seconds() + seconds;
    double t0 = wall_seconds();

    pthread_t th[64];
    WorkerArg wa[64];
    for (int i = 0; i < threads; ++i) {
        wa[i].st = &st;
        wa[i].tid = i;
        pthread_create(&th[i], NULL, worker_main, &wa[i]);
    }
    for (int i = 0; i < threads; ++i) pthread_join(th[i], NULL);

    if (!verify_tensor_eq(&st.best, &st.ref)) {
        fprintf(stderr, "CRITICAL: final best failed exact 3-tensor verification!\n");
        return 3;
    }

    FILE *out = fopen(out_path, "w");
    if (!out) { fprintf(stderr, "Cannot open output %s\n", out_path); return 1; }
    fprintf(out, "%d %d\n", st.best.n, st.best.r);
    for (int i = 0; i < st.best.r; ++i) {
        fprintf(out, "%" PRIu64 "\n", st.best.col[i]);
    }
    fclose(out);

    fprintf(stderr, "DONE: n=%d init_T=%d -> best_T=%d elapsed=%.2fs iters=%" PRIu64 " rm26=%" PRIu64 "\n",
            st.best.n, st.init_sets[0].r, st.best.r, wall_seconds() - t0,
            atomic_load(&st.total_iters), atomic_load(&st.total_rm26));
    return 0;
}
