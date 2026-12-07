/*
 * clifford_t_atq_cp_fg.c - Exterior-Algebra Lambda^3(GF(2)^n) Grassmannian CP Flip-Graph
 * Seeder & Waring-Aware Optimizer (n <= 64).
 *
 * Represents the pure-cubic part C in Lambda^3(GF(2)^n) of any symmetric 3-tensor S as a sum
 * of 3-dimensional subspaces W_k = <a_k, b_k, c_k>:
 *   - 2-subspace merge: dim(W_i cap W_j) >= 2 -> r_cp decreases by 1 (or 2 if identical).
 *   - Grassmannian flip: dim(W_i cap W_j) == 1 (<u,b,c> + <u,d,e> -> <u,b^d,c> + <u,d,c^e>).
 *   - Directed split + merge: splits a subspace along a shared vector to bridge distant basins.
 *   - Converts top diverse low-CP and low-Waring-size decompositions into exact full-signature
 *     Waring factor sets (adding symplectic CS(u,v) + T(e_a) for exact quadratic/linear slices)
 *     ready for clifford_t_atq_lns (TODD + 4-flat + Subspace-Exact RM(2,6) LNS).
 *
 * Build:
 *   gcc -std=c11 -O3 -Wall -Wextra -Werror -DNDEBUG -pthread \
 *       scripts/clifford_t_atq_cp_fg.c -o clifford_t_atq_cp_fg
 *
 * Usage:
 *   clifford_t_atq_cp_fg <input_factors> <output_seeds> <seconds> <threads> <seed>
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
#define MAX_CP 256
#define OUT_SEEDS 12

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

static inline uint64_t rotl64(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }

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

static inline int rng_int(Rng *rng, int bound) { return (int)(rng_next(rng) % (uint64_t)bound); }

static double wall_seconds(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

static int cmp_u64(const void *a, const void *b) {
    uint64_t x = *(const uint64_t *)a, y = *(const uint64_t *)b;
    return (x > y) - (x < y);
}

typedef struct {
    int n;
    uint64_t tri[MAX_N][MAX_N];
    uint64_t Q[MAX_N]; /* quadratic matrix (zero diag) */
    uint64_t L;        /* linear bitmask */
} RefTensor;

/* A 3D subspace W = <b[0], b[1], b[2]> stored in canonical RREF (strictly increasing pivot bits) */
typedef struct {
    uint64_t b[3];
    uint64_t pts[7]; /* the 7 nonzero vectors of W */
} Sub3;

static inline void sub3_fill_pts(Sub3 *w) {
    uint64_t a = w->b[0], b = w->b[1], c = w->b[2];
    w->pts[0] = a;
    w->pts[1] = b;
    w->pts[2] = a ^ b;
    w->pts[3] = c;
    w->pts[4] = a ^ c;
    w->pts[5] = b ^ c;
    w->pts[6] = a ^ b ^ c;
}

/* Normalize <a,b,c> to canonical RREF; returns 1 iff dim == 3 */
static int sub3_make(Sub3 *w, uint64_t a, uint64_t b, uint64_t c) {
    uint64_t v[3] = { a, b, c };
    int p[3];
    for (int i = 0; i < 3; ++i) {
        if (v[i] == 0ULL) return 0;
        /* Pick smallest lsb among v[i..2] */
        int best = i, bp = __builtin_ctzll(v[i]);
        for (int j = i + 1; j < 3; ++j) {
            if (v[j] == 0ULL) return 0;
            int pj = __builtin_ctzll(v[j]);
            if (pj < bp) { bp = pj; best = j; }
        }
        uint64_t tmp = v[i]; v[i] = v[best]; v[best] = tmp;
        p[i] = bp;
        for (int j = 0; j < 3; ++j) {
            if (j != i && ((v[j] >> bp) & 1ULL)) v[j] ^= v[i];
        }
        if (v[i] == 0ULL) return 0;
    }
    if (v[0] == 0ULL || v[1] == 0ULL || v[2] == 0ULL) return 0;
    w->b[0] = v[0]; w->b[1] = v[1]; w->b[2] = v[2];
    (void)p;
    sub3_fill_pts(w);
    return 1;
}

/* Check if x != 0 lies in W (using its 7 pts) */
static inline int sub3_contains(const Sub3 *w, uint64_t x) {
    for (int i = 0; i < 7; ++i) if (w->pts[i] == x) return 1;
    return 0;
}

/* Compute intersection basis of W1 and W2: returns dim (0, 1, 2, or 3) and fills inter[0..dim-1] */
static int sub3_intersect(const Sub3 *w1, const Sub3 *w2, uint64_t inter[3]) {
    int cnt = 0;
    uint64_t found[7];
    for (int i = 0; i < 7; ++i) {
        if (sub3_contains(w2, w1->pts[i])) found[cnt++] = w1->pts[i];
    }
    if (cnt == 0) return 0;
    if (cnt == 1) { inter[0] = found[0]; return 1; }
    if (cnt == 3) { inter[0] = found[0]; inter[1] = found[1]; return 2; }
    if (cnt == 7) { inter[0] = w1->b[0]; inter[1] = w1->b[1]; inter[2] = w1->b[2]; return 3; }
    return 0;
}

/* Complete vector u in W to a basis (u, x, y) of W */
static void sub3_complete1(const Sub3 *w, uint64_t u, uint64_t *x, uint64_t *y) {
    uint64_t bx = 0ULL, by = 0ULL;
    for (int i = 0; i < 7; ++i) {
        uint64_t v = w->pts[i];
        if (v == u) continue;
        if (bx == 0ULL) { bx = v; }
        else if (v != bx && v != (u ^ bx)) { by = v; break; }
    }
    *x = bx; *y = by;
}

/* Complete 2D basis (u, v) in W to (u, v, x) */
static uint64_t sub3_complete2(const Sub3 *w, uint64_t u, uint64_t v) {
    uint64_t uv = u ^ v;
    for (int i = 0; i < 7; ++i) {
        uint64_t x = w->pts[i];
        if (x != u && x != v && x != uv) return x;
    }
    return 0ULL;
}

typedef struct {
    int r;
    Sub3 t[MAX_CP];
} CPDecomp;

static void cp_remove(CPDecomp *cp, int idx) {
    cp->t[idx] = cp->t[cp->r - 1];
    cp->r--;
}

/* Exhaustively merge any pair with dim(W_i cap W_j) >= 2 */
static int cp_reduce_all(CPDecomp *cp) {
    int reduced = 0;
    int changed = 1;
    while (changed) {
        changed = 0;
        for (int i = 0; i < cp->r && !changed; ++i) {
            for (int j = i + 1; j < cp->r; ++j) {
                uint64_t inter[3];
                int d = sub3_intersect(&cp->t[i], &cp->t[j], inter);
                if (d == 3) {
                    /* Identical subspaces cancel! */
                    cp_remove(cp, j);
                    cp_remove(cp, i);
                    reduced += 2;
                    changed = 1;
                    break;
                } else if (d == 2) {
                    uint64_t x = sub3_complete2(&cp->t[i], inter[0], inter[1]);
                    uint64_t y = sub3_complete2(&cp->t[j], inter[0], inter[1]);
                    Sub3 merged;
                    if (sub3_make(&merged, inter[0], inter[1], x ^ y)) {
                        cp->t[i] = merged;
                        cp_remove(cp, j);
                        reduced += 1;
                    } else {
                        cp_remove(cp, j);
                        cp_remove(cp, i);
                        reduced += 2;
                    }
                    changed = 1;
                    break;
                }
            }
        }
    }
    return reduced;
}

/* Build initial CP decomposition from ref's pure-cubic part via BCO (Basis Change Optimization) + SGE */
static int cp_from_sge(const RefTensor *ref, CPDecomp *cp, Rng *rng, int n_random_kicks) {
    int n = ref->n;
    uint64_t C[MAX_N][MAX_N];
    for (int a = 0; a < n; ++a)
        for (int b = 0; b < n; ++b)
            C[a][b] = (a == b) ? 0ULL : (ref->tri[a][b] & ~((1ULL << a) | (1ULL << b)));

    uint64_t lift_col[MAX_N];
    for (int k = 0; k < n; ++k) lift_col[k] = 1ULL << k;

    /* Helper macro to apply shear e_i <- e_i + e_j to pure-cubic C and lift_col */
#define APPLY_CUBIC_SHEAR(I_, J_) do { \
        int _ii = (I_), _jj = (J_); \
        for (int _b = 0; _b < n; ++_b) { \
            if (_b != _ii && _b != _jj) C[_ii][_b] ^= C[_jj][_b]; \
        } \
        for (int _a = 0; _a < n; ++_a) { \
            if (_a != _ii && _a != _jj) C[_a][_ii] ^= C[_a][_jj]; \
        } \
        uint64_t _bi = 1ULL << _ii; \
        for (int _a = 0; _a < n; ++_a) { \
            if (_a == _ii || _a == _jj) continue; \
            for (int _b = _a + 1; _b < n; ++_b) { \
                if (_b == _ii || _b == _jj) continue; \
                if ((C[_a][_b] >> _jj) & 1ULL) { \
                    C[_a][_b] ^= _bi; \
                    C[_b][_a] ^= _bi; \
                } \
            } \
        } \
        /* Enforce zero self-bits */ \
        for (int _b = 0; _b < n; ++_b) { \
            C[_ii][_b] &= ~((1ULL << _ii) | (1ULL << _b)); \
            C[_b][_ii] &= ~((1ULL << _ii) | (1ULL << _b)); \
        } \
        lift_col[_jj] ^= lift_col[_ii]; \
    } while (0)

    /* Optional tiny random diversity kick before BCO */
    for (int k = 0; k < n_random_kicks; ++k) {
        int i = rng_int(rng, n), j = rng_int(rng, n);
        if (i != j) APPLY_CUBIC_SHEAR(i, j);
    }

    /* Stage 1: Exact Greedy Basis Change Optimization (BCO) — minimize nnz(C)!
     * Delta in 2*nnz(C) for shear e_i <- e_i + e_j is exact:
     *   sum_{a != i, j} (popcount((C[i][a] ^ C[j][a]) & mask_ij) - popcount(C[i][a] & mask_ij)).
     */
    for (int pass = 0; pass < 400; ++pass) {
        int best_delta = 0;
        int best_i = -1, best_j = -1;
        int ties = 0;
        for (int i = 0; i < n; ++i) {
            for (int j = 0; j < n; ++j) {
                if (i == j) continue;
                uint64_t mask_ij = ~((1ULL << i) | (1ULL << j));
                int delta = 0;
                for (int a = 0; a < n; ++a) {
                    if (a == i || a == j) continue;
                    uint64_t ci = C[i][a] & mask_ij;
                    uint64_t cj = C[j][a] & mask_ij;
                    if (cj) {
                        delta += __builtin_popcountll(ci ^ cj) - __builtin_popcountll(ci);
                    }
                }
                if (delta < best_delta) {
                    best_delta = delta;
                    best_i = i; best_j = j;
                    ties = 1;
                } else if (delta < 0 && delta == best_delta) {
                    ties++;
                    if (rng_int(rng, ties) == 0) { best_i = i; best_j = j; }
                }
            }
        }
        if (best_i < 0) break;
        APPLY_CUBIC_SHEAR(best_i, best_j);
    }
#undef APPLY_CUBIC_SHEAR

    cp->r = 0;
    int active[MAX_N];
    for (int k = 0; k < n; ++k) active[k] = 1;
    uint64_t active_mask = (n == 64) ? ~0ULL : ((1ULL << n) - 1ULL);

    for (int step = 0; step < n; ++step) {
        int best_k = -1, best_sc = 999999;
        for (int k = 0; k < n; ++k) {
            if (!active[k]) continue;
            int deg = 0;
            for (int a = 0; a < n; ++a)
                if (active[a] && (C[k][a] & active_mask)) deg += __builtin_popcountll(C[k][a] & active_mask);
            if (deg == 0) { best_k = k; break; }
            int sc = deg * 4 + rng_int(rng, 10);
            if (sc < best_sc) { best_sc = sc; best_k = k; }
        }
        if (best_k < 0) break;
        int k = best_k;
        uint64_t ek = 1ULL << k;
        active[k] = 0;
        active_mask &= ~ek;

        uint64_t M[MAX_N];
        for (int a = 0; a < n; ++a) M[a] = active[a] ? (C[k][a] & active_mask) : 0ULL;
        while (1) {
            int nz[MAX_N], nnz = 0;
            for (int a = 0; a < n; ++a) if (M[a]) nz[nnz++] = a;
            if (nnz == 0) break;
            int a = nz[rng_int(rng, nnz)];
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
            uint64_t u = M[a], v = M[b];
            for (int c = 0; c < n; ++c) {
                if ((u >> c) & 1ULL) M[c] ^= v;
                if ((v >> c) & 1ULL) M[c] ^= u;
            }
            /* Lift (ek, u, v) back to original coordinates */
            uint64_t la = lift_col[k], lb = 0ULL, lc = 0ULL;
            uint64_t mu = u; while (mu) { lb ^= lift_col[__builtin_ctzll(mu)]; mu &= mu - 1ULL; }
            uint64_t mv = v; while (mv) { lc ^= lift_col[__builtin_ctzll(mv)]; mv &= mv - 1ULL; }
            if (cp->r < MAX_CP && sub3_make(&cp->t[cp->r], la, lb, lc)) cp->r++;
        }
        for (int a = 0; a < n; ++a) { C[k][a] = 0ULL; C[a][k] = 0ULL; }
    }
    cp_reduce_all(cp);
    return cp->r > 0;
}

/* Convert CPDecomp + ref's Q/L into an exact full-signature Waring factor list (returns count, or -1 if > MAX_R) */
static int cp_to_waring(const CPDecomp *cp, const RefTensor *ref, uint64_t out_cols[MAX_R], Rng *rng) {
    uint64_t buf[2048];
    int nb = 0;
    for (int i = 0; i < cp->r; ++i) {
        for (int p = 0; p < 7; ++p) {
            if (nb < 2048) buf[nb++] = cp->t[i].pts[p];
        }
    }
    /* Add exact CS(a,b) = {e_a, e_b, e_a ^ e_b} for each residual quadratic entry Q[a][b] (a < b):
     * Single-coordinate CS(a,b) has ZERO cubic part, EXACT quadratic (a,b), and ZERO linear part! */
    int n = ref->n;
    for (int a = 0; a < n; ++a) {
        uint64_t row = ref->Q[a] >> (a + 1);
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
    (void)rng;
    /* Add linear terms for ref->L (pure-cubic W_k and CS(a,b) both contribute 0 to linear parity!) */
    uint64_t L = ref->L;
    while (L && nb < 2048) {
        int a = __builtin_ctzll(L);
        L &= L - 1ULL;
        buf[nb++] = 1ULL << a;
    }

    qsort(buf, (size_t)nb, sizeof(uint64_t), cmp_u64);
    int nr = 0, i = 0;
    while (i < nb) {
        uint64_t v = buf[i];
        if (v == 0ULL) { i++; continue; }
        int j = i + 1;
        while (j < nb && buf[j] == v) j++;
        if ((j - i) & 1) {
            if (nr >= MAX_R) return -1;
            out_cols[nr++] = v;
        }
        i = j;
    }
    return nr;
}

static int verify_waring_eq(int n, int r, const uint64_t *cols, const RefTensor *ref) {
    uint64_t tri[MAX_N][MAX_N];
    memset(tri, 0, sizeof(tri));
    for (int t = 0; t < r; ++t) {
        uint64_t u = cols[t];
        uint64_t m1 = u;
        while (m1) {
            int a = __builtin_ctzll(m1); m1 &= m1 - 1ULL;
            uint64_t m2 = u;
            while (m2) {
                int b = __builtin_ctzll(m2); m2 &= m2 - 1ULL;
                tri[a][b] ^= u;
            }
        }
    }
    for (int a = 0; a < n; ++a)
        for (int b = a; b < n; ++b)
            if (tri[a][b] != ref->tri[a][b]) return 0;
    return 1;
}

static uint64_t hash_cols(int r, const uint64_t *cols) {
    uint64_t h = (uint64_t)r * 0x9e3779b97f4a7c15ULL;
    for (int i = 0; i < r; ++i) {
        uint64_t x = cols[i] ^ (uint64_t)i;
        h ^= splitmix64(&x);
        h = rotl64(h, 13) * 0xbf58476d1ce4e5b9ULL;
    }
    return h;
}

typedef struct {
    int r;
    uint64_t col[MAX_R];
    uint64_t h;
} WaringSeed;

typedef struct {
    RefTensor ref;
    double deadline;
    uint64_t base_seed;
    pthread_mutex_t mu;
    int best_cp;
    int best_waring;
    WaringSeed seeds[OUT_SEEDS];
    int n_seeds;
    _Atomic uint64_t total_flips;
} SharedCP;

static void submit_cp_seed(SharedCP *st, const CPDecomp *cp, Rng *rng) {
    uint64_t cols[MAX_R];
    int wr = cp_to_waring(cp, &st->ref, cols, rng);
    pthread_mutex_lock(&st->mu);
    if (cp->r < st->best_cp) {
        st->best_cp = cp->r;
        fprintf(stderr, "[CP NEW BEST] r_cp=%d (direct Waring=%d)\n", cp->r, wr);
    }
    if (wr <= 0) {
        pthread_mutex_unlock(&st->mu);
        return;
    }
    uint64_t h = hash_cols(wr, cols);
    if (wr < st->best_waring) {
        if (verify_waring_eq(st->ref.n, wr, cols, &st->ref)) {
            st->best_waring = wr;
            fprintf(stderr, "[CP->WARING BEST] Waring=%d (r_cp=%d)\n", wr, cp->r);
        } else {
            pthread_mutex_unlock(&st->mu);
            return;
        }
    }
    for (int i = 0; i < st->n_seeds; ++i) {
        if (st->seeds[i].h == h) { pthread_mutex_unlock(&st->mu); return; }
    }
    if (st->n_seeds < OUT_SEEDS) {
        if (verify_waring_eq(st->ref.n, wr, cols, &st->ref)) {
            st->seeds[st->n_seeds].r = wr;
            memcpy(st->seeds[st->n_seeds].col, cols, (size_t)wr * sizeof(uint64_t));
            st->seeds[st->n_seeds].h = h;
            st->n_seeds++;
        }
    } else {
        int worst = 0;
        for (int i = 1; i < st->n_seeds; ++i) if (st->seeds[i].r > st->seeds[worst].r) worst = i;
        if (wr < st->seeds[worst].r && verify_waring_eq(st->ref.n, wr, cols, &st->ref)) {
            st->seeds[worst].r = wr;
            memcpy(st->seeds[worst].col, cols, (size_t)wr * sizeof(uint64_t));
            st->seeds[worst].h = h;
        }
    }
    pthread_mutex_unlock(&st->mu);
}

typedef struct { SharedCP *st; int tid; } WorkerCP;

static void *worker_cp_main(void *arg) {
    WorkerCP *wa = (WorkerCP *)arg;
    SharedCP *st = wa->st;
    Rng rng;
    rng_seed(&rng, st->base_seed + (uint64_t)(wa->tid + 1) * 0xbf58476d1ce4e5b9ULL);

    while (wall_seconds() < st->deadline) {
        CPDecomp cp;
        int kicks = (rng_int(&rng, 3) == 0) ? 0 : (1 + rng_int(&rng, 6));
        if (!cp_from_sge(&st->ref, &cp, &rng, kicks)) continue;
        submit_cp_seed(st, &cp, &rng);

        CPDecomp best_local = cp;
        int stale = 0;
        uint64_t flips = 0;
        for (int step = 0; step < 8000 && wall_seconds() < st->deadline; ++step) {
            if (cp.r < 2) break;
            /* Collect intersecting pairs or sample random pairs */
            int moved = 0;
            for (int tries = 0; tries < 40; ++tries) {
                int i = rng_int(&rng, cp.r);
                int j = rng_int(&rng, cp.r);
                if (i == j) continue;
                uint64_t inter[3];
                int d = sub3_intersect(&cp.t[i], &cp.t[j], inter);
                if (d == 1) {
                    uint64_t u = inter[0];
                    uint64_t b, c, dd, e;
                    sub3_complete1(&cp.t[i], u, &b, &c);
                    sub3_complete1(&cp.t[j], u, &dd, &e);
                    /* Randomize GL(2) choice inside <b,c> and <dd,e> */
                    if (rng_next(&rng) & 1ULL) b ^= c;
                    if (rng_next(&rng) & 1ULL) c ^= b;
                    if (rng_next(&rng) & 1ULL) dd ^= e;
                    if (rng_next(&rng) & 1ULL) e ^= dd;
                    /* Flip: <u, b, c> + <u, dd, e> -> <u, b^dd, c> + <u, dd, c^e> */
                    Sub3 nw1, nw2;
                    int ok1 = sub3_make(&nw1, u, b ^ dd, c);
                    int ok2 = sub3_make(&nw2, u, dd, c ^ e);
                    if (ok1 && ok2) {
                        cp.t[i] = nw1;
                        cp.t[j] = nw2;
                    } else if (ok1 && !ok2) {
                        cp.t[i] = nw1;
                        cp_remove(&cp, j);
                    } else if (!ok1 && ok2) {
                        cp.t[j] = nw2;
                        cp_remove(&cp, i);
                    } else {
                        if (i < j) { cp_remove(&cp, j); cp_remove(&cp, i); }
                        else { cp_remove(&cp, i); cp_remove(&cp, j); }
                    }
                    flips++;
                    moved = 1;
                    int red = cp_reduce_all(&cp);
                    if (red > 0 || cp.r <= best_local.r) {
                        if (cp.r < best_local.r) { best_local = cp; stale = 0; }
                        submit_cp_seed(st, &cp, &rng);
                    }
                    break;
                }
            }
            if (!moved || ++stale > 600) {
                /* Directed split move: split a random triple along a vector from another triple! */
                if (cp.r < MAX_CP - 2 && cp.r >= 2 && rng_int(&rng, 3) != 0) {
                    int i = rng_int(&rng, cp.r);
                    int j = rng_int(&rng, cp.r);
                    if (i != j) {
                        uint64_t w = cp.t[j].pts[rng_int(&rng, 7)];
                        Sub3 s1, s2;
                        if (sub3_make(&s1, cp.t[i].b[0], cp.t[i].b[1], cp.t[i].b[2] ^ w) &&
                            sub3_make(&s2, cp.t[i].b[0], cp.t[i].b[1], w)) {
                            cp.t[i] = s1;
                            cp.t[cp.r++] = s2;
                            cp_reduce_all(&cp);
                            stale = 0;
                        }
                    }
                } else {
                    cp = best_local;
                    stale = 0;
                }
            }
        }
        atomic_fetch_add(&st->total_flips, flips);
    }
    return NULL;
}

int main(int argc, char **argv) {
    if (argc < 6) {
        fprintf(stderr, "Usage: %s <input_factors> <output_seeds> <seconds> <threads> <seed>\n", argv[0]);
        return 2;
    }
    const char *in_path = argv[1];
    const char *out_path = argv[2];
    double seconds = atof(argv[3]);
    int threads = atoi(argv[4]);
    uint64_t seed = strtoull(argv[5], NULL, 10);
    if (threads < 1) threads = 1;
    if (threads > 64) threads = 64;

    FILE *fp = fopen(in_path, "r");
    if (!fp) { fprintf(stderr, "Cannot open %s\n", in_path); return 1; }
    int n = 0, r = 0;
    if (fscanf(fp, "%d %d", &n, &r) != 2 || n < 1 || n > MAX_N || r < 0 || r > MAX_R) {
        fclose(fp); return 1;
    }
    uint64_t init_cols[MAX_R];
    for (int i = 0; i < r; ++i) {
        if (fscanf(fp, "%" SCNu64, &init_cols[i]) != 1) { fclose(fp); return 1; }
    }
    fclose(fp);

    SharedCP st;
    memset(&st, 0, sizeof(st));
    st.ref.n = n;
    for (int t = 0; t < r; ++t) {
        uint64_t u = init_cols[t];
        uint64_t m1 = u;
        while (m1) {
            int a = __builtin_ctzll(m1); m1 &= m1 - 1ULL;
            uint64_t m2 = u;
            while (m2) {
                int b = __builtin_ctzll(m2); m2 &= m2 - 1ULL;
                st.ref.tri[a][b] ^= u;
            }
        }
    }
    for (int a = 0; a < n; ++a) {
        st.ref.Q[a] = st.ref.tri[a][a] & ~(1ULL << a);
        if ((st.ref.tri[a][a] >> a) & 1ULL) st.ref.L |= 1ULL << a;
    }
    st.best_cp = 999999;
    st.best_waring = 999999;
    st.base_seed = seed;
    st.deadline = wall_seconds() + seconds;
    pthread_mutex_init(&st.mu, NULL);

    pthread_t th[64];
    WorkerCP wa[64];
    for (int i = 0; i < threads; ++i) {
        wa[i].st = &st; wa[i].tid = i;
        pthread_create(&th[i], NULL, worker_cp_main, &wa[i]);
    }
    for (int i = 0; i < threads; ++i) pthread_join(th[i], NULL);

    FILE *out = fopen(out_path, "w");
    if (!out) return 1;
    /* Write original set + all discovered diverse CP-expanded seeds */
    fprintf(out, "%d %d\n", n, r);
    for (int i = 0; i < r; ++i) fprintf(out, "%" PRIu64 "\n", init_cols[i]);
    for (int s = 0; s < st.n_seeds; ++s) {
        fprintf(out, "%d %d\n", n, st.seeds[s].r);
        for (int i = 0; i < st.seeds[s].r; ++i) fprintf(out, "%" PRIu64 "\n", st.seeds[s].col[i]);
    }
    fclose(out);
    fprintf(stderr, "CP_FG DONE: n=%d best_cp=%d best_direct_waring=%d seeds=%d flips=%" PRIu64 "\n",
            n, st.best_cp, st.best_waring, st.n_seeds, atomic_load(&st.total_flips));
    return 0;
}
