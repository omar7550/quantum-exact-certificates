/*
 * clifford_t_atq_verify.c - Independent Strict-UBSan ISO C11 Exact Clifford+T Verifier (Oracle 2).
 *
 * Zero floats, zero assert(), strict ISO C11 + pedantic-errors + UBSan (zero external libraries):
 *   gcc -std=c11 -pedantic-errors -O3 -Wall -Wextra -Werror \
 *       -fsanitize=undefined -fno-sanitize-recover=all \
 *       scripts/clifford_t_atq_verify.c -o clifford_t_atq_verify
 *
 * Modes:
 *   1. qasm-eq <orig.qasm> <opt.qasm> <expected_opt_t> <n_data> <h_anc>
 *      - Strictly parses both OpenQASM 2.0 files (requiring LF-only bytes with no embedded NUL,
 *        exact header order `OPENQASM 2.0;`, `include "qelib1.inc";`, single `qreg q[<N>];`,
 *        Clifford+T gate set {h, s, sdg, t, tdg, x, z, cx}, exact qubit/T-count/0-internal-H).
 *      - Independently extracts phase polynomials and post-Clifford symplectic tableaux (n <= 1280).
 *      - Independently checks ALL n*(n+1)*(n+2)/6 symmetric GF(2) 3-tensor triples.
 *      - Independently verifies exact Z/8Z linear & quadratic phase moments + exact diagonal
 *        Clifford compatibility C_diff = C_opt^{-1} * C_orig (proving exact unitary equality
 *        U_opt = omega^k U_orig across ALL 2^n states).
 *      - For n <= 10: ALSO checks full exact 2^n x 2^n unitary matrix over Z[1/sqrt(2), i]
 *        using arbitrary-precision signed integer limbs (zero fixed-width overflow).
 *      - For n > 10 with 0 Hadamards in both circuits (e.g. Regime A): ALSO runs 2,048
 *        deterministic seeded computational-basis trials checking exact output bitstrings and
 *        exact Z/8Z & Z[1/sqrt(2), i] scalar phase equivalence. (Skipped when either circuit
 *        contains Hadamard gates, such as Regime B, where the full algebraic proof establishes
 *        exact unitary equality.)
 *
 *   2. gad-small <raw_orig.qasm> <gad_opt.qasm> <expected_opt_t> <n_data> <h_anc>
 *      - For n_data + h_anc <= 10: directly simulates BOTH circuits over exact arbitrary-precision
 *        Z[1/sqrt(2), i] and proves 2^{h/2} <0^h|_anc U_gad_opt |x, 0^h> == omega^k U_raw_orig |x>
 *        for ALL x in {0,1}^{n_data}.
 */

#include <ctype.h>
#include <inttypes.h>
#include <limits.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAX_N 1280
#define N_WORDS 20
#define MAX_GATES 4194304
#define MAX_FILE_BYTES (64L * 1024L * 1024L)

typedef enum {
    G_H = 0,
    G_S,
    G_SDG,
    G_T,
    G_TDG,
    G_X,
    G_Z,
    G_CX
} GateOp;

typedef struct {
    GateOp op;
    int q0;
    int q1;
} Gate;

typedef struct {
    int n;
    int nw;
    int n_gates;
    Gate *gates;
} CircuitC;

typedef struct {
    uint64_t w[N_WORDS];
} VecN;

/* --- Portable ISO C11 bit operations --------------------------------------------------------- */

static inline int popcnt64(uint64_t x) {
    x = x - ((x >> 1) & 0x5555555555555555ULL);
    x = (x & 0x3333333333333333ULL) + ((x >> 2) & 0x3333333333333333ULL);
    x = (x + (x >> 4)) & 0x0F0F0F0F0F0F0F0FULL;
    return (int)((x * 0x0101010101010101ULL) >> 56);
}

static inline int ctz64(uint64_t x) {
    int n = 0;
    if ((x & 0xFFFFFFFFULL) == 0ULL) { n += 32; x >>= 32; }
    if ((x & 0xFFFFULL) == 0ULL) { n += 16; x >>= 16; }
    if ((x & 0xFFULL) == 0ULL) { n += 8; x >>= 8; }
    if ((x & 0xFULL) == 0ULL) { n += 4; x >>= 4; }
    if ((x & 0x3ULL) == 0ULL) { n += 2; x >>= 2; }
    if ((x & 0x1ULL) == 0ULL) { n += 1; }
    return n;
}

/* --- VecN helpers ---------------------------------------------------------------------------- */

static inline void vn_zero(VecN *a) { memset(a, 0, sizeof(*a)); }
static inline int vn_eq(const VecN *a, const VecN *b, int nw) {
    for (int i = 0; i < nw; ++i) if (a->w[i] != b->w[i]) return 0;
    return 1;
}
static inline void vn_xor_eq(VecN *a, const VecN *b, int nw) {
    for (int i = 0; i < nw; ++i) a->w[i] ^= b->w[i];
}
static inline int vn_get(const VecN *a, int bit) {
    return (int)((a->w[bit >> 6] >> (bit & 63)) & 1ULL);
}
static inline void vn_set(VecN *a, int bit) { a->w[bit >> 6] |= 1ULL << (bit & 63); }
static inline void vn_flip(VecN *a, int bit) { a->w[bit >> 6] ^= 1ULL << (bit & 63); }
static inline int vn_and_pop(const VecN *a, const VecN *b, int nw) {
    int c = 0;
    for (int i = 0; i < nw; ++i) c += popcnt64(a->w[i] & b->w[i]);
    return c;
}

/* --- Strict bounded unsigned-decimal integer parser ------------------------------------------ */

static int parse_strict_int(const char *s, int min_v, int max_v, int *out) {
    if (!s || *s == '\0') return 0;
    uint64_t val = 0;
    for (const char *p = s; *p; ++p) {
        if (*p < '0' || *p > '9') return 0;
        uint64_t digit = (uint64_t)(*p - '0');
        if (val > ((uint64_t)INT_MAX - digit) / 10ULL) return 0;
        val = val * 10ULL + digit;
    }
    if ((int)val < min_v || (int)val > max_v) return 0;
    *out = (int)val;
    return 1;
}

/* --- Strict OpenQASM 2.0 Parser -------------------------------------------------------------- */

static int parse_qreg_arg(const char *s, int n, int *out_q) {
    while (*s == ' ' || *s == '\t') s++;
    if (s[0] != 'q' || s[1] != '[') return 0;
    const char *p = s + 2;
    const char *rb = strchr(p, ']');
    if (!rb || rb == p) return 0;
    size_t dlen = (size_t)(rb - p);
    if (dlen > 10) return 0;
    char numbuf[16];
    memcpy(numbuf, p, dlen);
    numbuf[dlen] = '\0';
    int q = -1;
    if (!parse_strict_int(numbuf, 0, n - 1, &q)) return 0;
    const char *tail = rb + 1;
    while (*tail == ' ' || *tail == '\t') tail++;
    if (*tail != '\0') return 0;
    *out_q = q;
    return 1;
}

static int parse_qasm_file(const char *path, CircuitC *c) {
    memset(c, 0, sizeof(*c));
    FILE *fp = fopen(path, "rb");
    if (!fp) { fprintf(stderr, "ERROR: cannot open %s\n", path); return 0; }
    if (fseek(fp, 0, SEEK_END) != 0) { fclose(fp); return 0; }
    long sz = ftell(fp);
    if (sz <= 0 || sz > MAX_FILE_BYTES) {
        fprintf(stderr, "ERROR: invalid QASM file size\n");
        fclose(fp);
        return 0;
    }
    if (fseek(fp, 0, SEEK_SET) != 0) { fclose(fp); return 0; }
    char *buf = (char *)malloc((size_t)sz + 1U);
    if (!buf) { fclose(fp); return 0; }
    if (fread(buf, 1U, (size_t)sz, fp) != (size_t)sz) { free(buf); fclose(fp); return 0; }
    buf[sz] = '\0';
    fclose(fp);

    /* Reject CR/CRLF and embedded NUL strictly across raw bytes */
    for (long i = 0; i < sz; ++i) {
        if (buf[i] == '\r') {
            fprintf(stderr, "ERROR: CR/CRLF rejected in QASM input\n");
            free(buf);
            return 0;
        }
        if (buf[i] == '\0') {
            fprintf(stderr, "ERROR: embedded NUL byte rejected in QASM input\n");
            free(buf);
            return 0;
        }
    }

    int cap = 1024;
    c->gates = (Gate *)malloc((size_t)cap * sizeof(Gate));
    if (!c->gates) { free(buf); return 0; }

    /* Strict header state machine: 0 -> OPENQASM 2.0; 1 -> include; 2 -> qreg q[N]; 3 -> gates */
    int stage = 0;
    char *p = buf;
    while (*p) {
        char *nl = strchr(p, '\n');
        if (nl) *nl = '\0';
        char *cm = strstr(p, "//");
        if (cm) *cm = '\0';
        while (*p == ' ' || *p == '\t') p++;
        size_t len = strlen(p);
        while (len > 0 && (p[len - 1] == ' ' || p[len - 1] == '\t')) p[--len] = '\0';

        if (len > 0) {
            if (stage == 0) {
                if (strcmp(p, "OPENQASM 2.0;") != 0) {
                    fprintf(stderr, "ERROR: expected 'OPENQASM 2.0;' header, got: %s\n", p);
                    free(c->gates); c->gates = NULL; free(buf); return 0;
                }
                stage = 1;
            } else if (stage == 1) {
                if (strcmp(p, "include \"qelib1.inc\";") != 0) {
                    fprintf(stderr, "ERROR: expected 'include \"qelib1.inc\";', got: %s\n", p);
                    free(c->gates); c->gates = NULL; free(buf); return 0;
                }
                stage = 2;
            } else if (stage == 2) {
                if (strncmp(p, "qreg ", 5) != 0) {
                    fprintf(stderr, "ERROR: expected 'qreg q[<N>];', got: %s\n", p);
                    free(c->gates); c->gates = NULL; free(buf); return 0;
                }
                const char *r = p + 5;
                while (*r == ' ' || *r == '\t') r++;
                if (r[0] != 'q' || r[1] != '[') {
                    fprintf(stderr, "ERROR: unsupported register declaration (expected qreg q[<N>];): %s\n", p);
                    free(c->gates); c->gates = NULL; free(buf); return 0;
                }
                const char *rb = strchr(r + 2, ']');
                if (!rb || rb == r + 2 || rb[1] != ';' || rb[2] != '\0') {
                    fprintf(stderr, "ERROR: malformed qreg declaration: %s\n", p);
                    free(c->gates); c->gates = NULL; free(buf); return 0;
                }
                size_t dlen = (size_t)(rb - (r + 2));
                if (dlen > 10) {
                    fprintf(stderr, "ERROR: qreg size too large\n");
                    free(c->gates); c->gates = NULL; free(buf); return 0;
                }
                char numbuf[16];
                memcpy(numbuf, r + 2, dlen);
                numbuf[dlen] = '\0';
                if (!parse_strict_int(numbuf, 1, MAX_N, &c->n)) {
                    fprintf(stderr, "ERROR: invalid qreg size '%s'\n", numbuf);
                    free(c->gates); c->gates = NULL; free(buf); return 0;
                }
                c->nw = (c->n + 63) >> 6;
                stage = 3;
            } else {
                if (strcmp(p, "OPENQASM 2.0;") == 0 ||
                    strcmp(p, "include \"qelib1.inc\";") == 0 ||
                    strncmp(p, "qreg ", 5) == 0) {
                    fprintf(stderr, "ERROR: duplicate header or qreg declaration: %s\n", p);
                    free(c->gates); c->gates = NULL; free(buf); return 0;
                }
                if (p[len - 1] != ';') {
                    fprintf(stderr, "ERROR: malformed QASM line (missing ';'): %s\n", p);
                    free(c->gates); c->gates = NULL; free(buf); return 0;
                }
                p[len - 1] = '\0';
                char *sp = p;
                while (*sp && *sp != ' ' && *sp != '\t') sp++;
                if (!*sp) {
                    fprintf(stderr, "ERROR: missing gate args: %s\n", p);
                    free(c->gates); c->gates = NULL; free(buf); return 0;
                }
                *sp = '\0';
                char *args = sp + 1;
                Gate g;
                g.q0 = -1; g.q1 = -1;
                int two_q = 0;
                if (strcmp(p, "h") == 0) g.op = G_H;
                else if (strcmp(p, "s") == 0) g.op = G_S;
                else if (strcmp(p, "sdg") == 0) g.op = G_SDG;
                else if (strcmp(p, "t") == 0) g.op = G_T;
                else if (strcmp(p, "tdg") == 0) g.op = G_TDG;
                else if (strcmp(p, "x") == 0) g.op = G_X;
                else if (strcmp(p, "z") == 0) g.op = G_Z;
                else if (strcmp(p, "cx") == 0) { g.op = G_CX; two_q = 1; }
                else {
                    fprintf(stderr, "ERROR: illegal non-Clifford+T gate '%s'\n", p);
                    free(c->gates); c->gates = NULL; free(buf); return 0;
                }
                if (two_q) {
                    char *comma = strchr(args, ',');
                    if (!comma || strchr(comma + 1, ',') != NULL) {
                        fprintf(stderr, "ERROR: cx requires exactly two operands\n");
                        free(c->gates); c->gates = NULL; free(buf); return 0;
                    }
                    *comma = '\0';
                    if (!parse_qreg_arg(args, c->n, &g.q0) ||
                        !parse_qreg_arg(comma + 1, c->n, &g.q1) ||
                        g.q0 == g.q1) {
                        fprintf(stderr, "ERROR: bad cx operands\n");
                        free(c->gates); c->gates = NULL; free(buf); return 0;
                    }
                } else {
                    if (strchr(args, ',') != NULL || !parse_qreg_arg(args, c->n, &g.q0)) {
                        fprintf(stderr, "ERROR: bad 1q operand\n");
                        free(c->gates); c->gates = NULL; free(buf); return 0;
                    }
                }
                if (c->n_gates >= cap) {
                    if (cap > MAX_GATES / 2) {
                        fprintf(stderr, "ERROR: gate count exceeds MAX_GATES\n");
                        free(c->gates); c->gates = NULL; free(buf); return 0;
                    }
                    int new_cap = cap * 2;
                    Gate *tmp = (Gate *)realloc(c->gates, (size_t)new_cap * sizeof(Gate));
                    if (!tmp) {
                        fprintf(stderr, "ERROR: out of memory growing gate array\n");
                        free(c->gates); c->gates = NULL; free(buf); return 0;
                    }
                    c->gates = tmp;
                    cap = new_cap;
                }
                c->gates[c->n_gates++] = g;
            }
        }
        if (!nl) break;
        p = nl + 1;
    }
    free(buf);
    if (stage != 3 || c->n < 1) {
        fprintf(stderr, "ERROR: incomplete OpenQASM 2.0 header or missing qreg\n");
        free(c->gates);
        c->gates = NULL;
        return 0;
    }
    return 1;
}

static int count_t_gates(const CircuitC *c) {
    int t = 0;
    for (int i = 0; i < c->n_gates; ++i) if (c->gates[i].op == G_T || c->gates[i].op == G_TDG) t++;
    return t;
}

static void find_t_bounds(const CircuitC *c, int *first_t, int *last_t, int *int_h) {
    int f = -1, l = -1;
    for (int i = 0; i < c->n_gates; ++i) {
        if (c->gates[i].op == G_T || c->gates[i].op == G_TDG) {
            if (f < 0) f = i;
            l = i;
        }
    }
    int ih = 0;
    if (f >= 0) {
        for (int i = f; i <= l; ++i) if (c->gates[i].op == G_H) ih++;
    }
    *first_t = f; *last_t = l; *int_h = ih;
}

/* --- Exact Multi-Word Symplectic Clifford Tableau -------------------------------------------- */

typedef struct {
    int n;
    int nw;
    VecN xx[MAX_N], xz[MAX_N];
    int xs[MAX_N];
    VecN zx[MAX_N], zz[MAX_N];
    int zs[MAX_N];
} TabC;

static void tab_init(TabC *t, int n) {
    memset(t, 0, sizeof(*t));
    t->n = n;
    t->nw = (n + 63) >> 6;
    for (int i = 0; i < n; ++i) {
        vn_set(&t->xx[i], i);
        vn_set(&t->zz[i], i);
    }
}

static void tab_append(TabC *t, Gate g) {
    int n = t->n;
    if (g.op == G_H) {
        int q = g.q0;
        for (int i = 0; i < n; ++i) {
            int bx = vn_get(&t->xx[i], q), bz = vn_get(&t->xz[i], q);
            if (bx && bz) t->xs[i] ^= 1;
            if (bx != bz) { vn_flip(&t->xx[i], q); vn_flip(&t->xz[i], q); }
            int bx2 = vn_get(&t->zx[i], q), bz2 = vn_get(&t->zz[i], q);
            if (bx2 && bz2) t->zs[i] ^= 1;
            if (bx2 != bz2) { vn_flip(&t->zx[i], q); vn_flip(&t->zz[i], q); }
        }
    } else if (g.op == G_S || g.op == G_SDG) {
        int q = g.q0;
        if (g.op == G_SDG) {
            for (int i = 0; i < n; ++i) {
                if (vn_get(&t->xx[i], q)) t->xs[i] ^= 1;
                if (vn_get(&t->zx[i], q)) t->zs[i] ^= 1;
            }
        }
        for (int i = 0; i < n; ++i) {
            int bx = vn_get(&t->xx[i], q), bz = vn_get(&t->xz[i], q);
            if (bx && bz) t->xs[i] ^= 1;
            if (bx) vn_flip(&t->xz[i], q);
            int bx2 = vn_get(&t->zx[i], q), bz2 = vn_get(&t->zz[i], q);
            if (bx2 && bz2) t->zs[i] ^= 1;
            if (bx2) vn_flip(&t->zz[i], q);
        }
    } else if (g.op == G_X) {
        int q = g.q0;
        for (int i = 0; i < n; ++i) {
            if (vn_get(&t->xz[i], q)) t->xs[i] ^= 1;
            if (vn_get(&t->zz[i], q)) t->zs[i] ^= 1;
        }
    } else if (g.op == G_Z) {
        int q = g.q0;
        for (int i = 0; i < n; ++i) {
            if (vn_get(&t->xx[i], q)) t->xs[i] ^= 1;
            if (vn_get(&t->zx[i], q)) t->zs[i] ^= 1;
        }
    } else if (g.op == G_CX) {
        int c = g.q0, tr = g.q1;
        for (int i = 0; i < n; ++i) {
            int xc = vn_get(&t->xx[i], c), zc = vn_get(&t->xz[i], c);
            int xt = vn_get(&t->xx[i], tr), zt = vn_get(&t->xz[i], tr);
            t->xs[i] ^= xc & zt & (xt ^ zc ^ 1);
            if (xc) vn_flip(&t->xx[i], tr);
            if (zt) vn_flip(&t->xz[i], c);

            int xc2 = vn_get(&t->zx[i], c), zc2 = vn_get(&t->zz[i], c);
            int xt2 = vn_get(&t->zx[i], tr), zt2 = vn_get(&t->zz[i], tr);
            t->zs[i] ^= xc2 & zt2 & (xt2 ^ zc2 ^ 1);
            if (xc2) vn_flip(&t->zx[i], tr);
            if (zt2) vn_flip(&t->zz[i], c);
        }
    }
}

/* Compute phase p in 0..3 of P(x1,z1)*P(x2,z2) = i^p P(x1^x2, z1^z2) */
static int pauli_mul_p(const VecN *x1, const VecN *z1, const VecN *x2, const VecN *z2, int nw) {
    VecN x12, z12;
    for (int i = 0; i < nw; ++i) { x12.w[i] = x1->w[i] ^ x2->w[i]; z12.w[i] = z1->w[i] ^ z2->w[i]; }
    int p = vn_and_pop(x1, z1, nw) + vn_and_pop(x2, z2, nw) + 2 * vn_and_pop(z1, x2, nw) - vn_and_pop(&x12, &z12, nw);
    return p & 3;
}

static int tab_conj(const TabC *t, const VecN *xin, const VecN *zin, int sin, VecN *xout, VecN *zout, int *sout) {
    int nw = t->nw;
    vn_zero(xout); vn_zero(zout);
    int phase = (vn_and_pop(xin, zin, nw) + 2 * (sin & 1)) & 3;
    for (int w = 0; w < nw; ++w) {
        uint64_t m = xin->w[w];
        while (m) {
            int q = (w << 6) + ctz64(m);
            m &= m - 1ULL;
            phase = (phase + pauli_mul_p(xout, zout, &t->xx[q], &t->xz[q], nw) + 2 * t->xs[q]) & 3;
            vn_xor_eq(xout, &t->xx[q], nw);
            vn_xor_eq(zout, &t->xz[q], nw);
        }
    }
    for (int w = 0; w < nw; ++w) {
        uint64_t m = zin->w[w];
        while (m) {
            int q = (w << 6) + ctz64(m);
            m &= m - 1ULL;
            phase = (phase + pauli_mul_p(xout, zout, &t->zx[q], &t->zz[q], nw) + 2 * t->zs[q]) & 3;
            vn_xor_eq(xout, &t->zx[q], nw);
            vn_xor_eq(zout, &t->zz[q], nw);
        }
    }
    if (phase & 1) return 0;
    *sout = (phase >> 1) & 1;
    return 1;
}

static int extract_diag_clifford_diff(const TabC *tb, const TabC *ta, int *s_vec, VecN *cz_rows) {
    int n = ta->n, nw = ta->nw;
    for (int q = 0; q < n; ++q) {
        if (!vn_eq(&ta->zx[q], &tb->zx[q], nw) || !vn_eq(&ta->zz[q], &tb->zz[q], nw) || ta->zs[q] != tb->zs[q]) {
            fprintf(stderr, "ERROR: Post-Clifford Z_%d mismatch\n", q);
            return 0;
        }
    }
    for (int q = 0; q < n; ++q) {
        vn_zero(&cz_rows[q]);
        for (int j = 0; j < n; ++j) {
            int ip = (vn_and_pop(&ta->xx[q], &tb->xz[j], nw) ^ vn_and_pop(&ta->xz[q], &tb->xx[j], nw)) & 1;
            if (ip) vn_set(&cz_rows[q], j);
        }
        VecN eq_v; vn_zero(&eq_v); vn_set(&eq_v, q);
        VecN rx, rz; int rs = 0;
        if (!tab_conj(tb, &eq_v, &cz_rows[q], 0, &rx, &rz, &rs)) {
            fprintf(stderr, "ERROR: tab_conj failed at %d\n", q);
            return 0;
        }
        if (!vn_eq(&rx, &ta->xx[q], nw) || !vn_eq(&rz, &ta->xz[q], nw)) {
            fprintf(stderr, "ERROR: Post-Clifford X_%d is not diagonal difference\n", q);
            return 0;
        }
        int xs_q = rs ^ ta->xs[q];
        s_vec[q] = (vn_get(&cz_rows[q], q) + 2 * xs_q) & 3;
    }
    for (int a = 0; a < n; ++a) {
        for (int b = a + 1; b < n; ++b) {
            if (vn_get(&cz_rows[a], b) != vn_get(&cz_rows[b], a)) {
                fprintf(stderr, "ERROR: Non-symmetric CZ at (%d, %d)\n", a, b);
                return 0;
            }
        }
    }
    return 1;
}

/* --- Independent Phase-Block Extractor (Zero-Internal-H) ------------------------------------- */

typedef struct {
    int n;
    int nw;
    int first_t;
    int last_t;
    int L[MAX_N];
    uint8_t *Q;
    VecN *tri;
    TabC post_tab;
} BlockStats;

static int extract_block_stats(const CircuitC *c, BlockStats *bs) {
    memset(bs, 0, sizeof(*bs));
    int n = c->n, nw = c->nw;
    bs->n = n; bs->nw = nw;
    int int_h = 0;
    find_t_bounds(c, &bs->first_t, &bs->last_t, &int_h);
    if (int_h != 0) {
        fprintf(stderr, "ERROR: circuit has %d internal H gates\n", int_h);
        return 0;
    }
    bs->Q = (uint8_t *)calloc((size_t)n * (size_t)n, sizeof(uint8_t));
    bs->tri = (VecN *)calloc((size_t)n * (size_t)n, sizeof(VecN));
    if (!bs->Q || !bs->tri) return 0;

    tab_init(&bs->post_tab, n);
    if (bs->first_t < 0) {
        for (int i = 0; i < c->n_gates; ++i) tab_append(&bs->post_tab, c->gates[i]);
        return 1;
    }

    int block_start = 0;
    for (int idx = 0; idx < bs->first_t; ++idx) {
        if (c->gates[idx].op == G_H) block_start = idx + 1;
    }
    int block_end = c->n_gates;
    for (int idx = bs->last_t + 1; idx < c->n_gates; ++idx) {
        if (c->gates[idx].op == G_H) { block_end = idx; break; }
    }
    bs->first_t = block_start;
    bs->last_t = block_end - 1;

    VecN *lin = (VecN *)calloc((size_t)n, sizeof(VecN));
    int *cst = (int *)calloc((size_t)n, sizeof(int));
    if (!lin || !cst) { free(lin); free(cst); return 0; }
    for (int i = 0; i < n; ++i) { vn_set(&lin[i], i); }

    int bits[MAX_N];
    for (int idx = block_start; idx < block_end; ++idx) {
        Gate g = c->gates[idx];
        if (g.op == G_X) {
            cst[g.q0] ^= 1;
        } else if (g.op == G_CX) {
            vn_xor_eq(&lin[g.q1], &lin[g.q0], nw);
            cst[g.q1] ^= cst[g.q0];
        } else if (g.op == G_T || g.op == G_TDG || g.op == G_S || g.op == G_SDG || g.op == G_Z) {
            int ang = (g.op == G_T) ? 1 : (g.op == G_S) ? 2 : (g.op == G_Z) ? 4 : (g.op == G_SDG) ? 6 : 7;
            if (cst[g.q0]) ang = (-ang) & 7;
            const VecN *u = &lin[g.q0];
            int nb = 0;
            for (int w = 0; w < nw; ++w) {
                uint64_t m = u->w[w];
                while (m) { bits[nb++] = (w << 6) + ctz64(m); m &= m - 1ULL; }
            }
            for (int ia = 0; ia < nb; ++ia) {
                int a = bits[ia];
                bs->L[a] = (bs->L[a] + ang) & 7;
                for (int ib = ia + 1; ib < nb; ++ib) {
                    int b = bits[ib];
                    bs->Q[a * n + b] = (uint8_t)((bs->Q[a * n + b] + ang) & 3);
                }
                if (ang & 1) {
                    for (int ib = ia; ib < nb; ++ib) {
                        int b = bits[ib];
                        vn_xor_eq(&bs->tri[a * n + b], u, nw);
                    }
                }
            }
        } else {
            fprintf(stderr, "ERROR: unexpected gate in phase block\n");
            free(lin); free(cst);
            return 0;
        }
    }

    int is_id = 1;
    for (int i = 0; i < n; ++i) {
        if (cst[i] || vn_get(&lin[i], i) == 0) { is_id = 0; break; }
        VecN ei; vn_zero(&ei); vn_set(&ei, i);
        if (!vn_eq(&lin[i], &ei, nw)) { is_id = 0; break; }
    }
    if (!is_id) {
        VecN *arow = (VecN *)calloc((size_t)n, sizeof(VecN));
        VecN *irow = (VecN *)calloc((size_t)n, sizeof(VecN));
        if (!arow || !irow) { free(arow); free(irow); free(lin); free(cst); return 0; }
        for (int i = 0; i < n; ++i) {
            arow[i] = lin[i];
            vn_set(&irow[i], i);
            vn_zero(&bs->post_tab.xx[i]);
            vn_zero(&bs->post_tab.xz[i]);
            vn_zero(&bs->post_tab.zx[i]);
            vn_zero(&bs->post_tab.zz[i]);
            bs->post_tab.xs[i] = 0;
            bs->post_tab.zs[i] = 0;
        }
        for (int q = 0; q < n; ++q) {
            for (int w = 0; w < nw; ++w) {
                uint64_t m = lin[q].w[w];
                while (m) {
                    int j = (w << 6) + ctz64(m);
                    m &= m - 1ULL;
                    vn_set(&bs->post_tab.xx[j], q);
                }
            }
        }
        for (int col = 0; col < n; ++col) {
            int piv = -1;
            for (int r = col; r < n; ++r) {
                if (vn_get(&arow[r], col)) { piv = r; break; }
            }
            if (piv < 0) { free(arow); free(irow); free(lin); free(cst); return 0; }
            if (piv != col) {
                VecN t1 = arow[col]; arow[col] = arow[piv]; arow[piv] = t1;
                VecN t2 = irow[col]; irow[col] = irow[piv]; irow[piv] = t2;
            }
            for (int r = 0; r < n; ++r) {
                if (r != col && vn_get(&arow[r], col)) {
                    vn_xor_eq(&arow[r], &arow[col], nw);
                    vn_xor_eq(&irow[r], &irow[col], nw);
                }
            }
        }
        VecN bmask; vn_zero(&bmask);
        for (int q = 0; q < n; ++q) if (cst[q] & 1) vn_set(&bmask, q);
        for (int j = 0; j < n; ++j) {
            bs->post_tab.zz[j] = irow[j];
            bs->post_tab.zs[j] = (int)(vn_and_pop(&irow[j], &bmask, nw) & 1);
        }
        free(arow); free(irow);
    }
    free(lin); free(cst);
    for (int idx = block_end; idx < c->n_gates; ++idx) {
        tab_append(&bs->post_tab, c->gates[idx]);
    }
    return 1;
}

static void free_block_stats(BlockStats *bs) {
    free(bs->Q);
    free(bs->tri);
}

/* --- Arbitrary-Precision Signed Integer (Pure ISO C11, zero fixed-width overflow) ------------ */

typedef struct {
    int sign;     /* 0 if zero, +1 or -1 otherwise */
    int len;      /* number of active uint32_t limbs (little-endian) */
    int cap;
    uint32_t *d;
} BigInt;

static void bi_init(BigInt *x) {
    x->sign = 0; x->len = 0; x->cap = 0; x->d = NULL;
}

static void bi_free(BigInt *x) {
    free(x->d);
    x->d = NULL; x->sign = 0; x->len = 0; x->cap = 0;
}

static void bi_trim(BigInt *x) {
    while (x->len > 0 && x->d[x->len - 1] == 0U) x->len--;
    if (x->len == 0) x->sign = 0;
}

static int bi_reserve(BigInt *x, int need) {
    if (need <= x->cap) return 1;
    int nc = (x->cap > 0) ? x->cap : 4;
    while (nc < need) {
        if (nc > INT_MAX / 2) return 0;
        nc *= 2;
    }
    uint32_t *nd = (uint32_t *)realloc(x->d, (size_t)nc * sizeof(uint32_t));
    if (!nd) return 0;
    x->d = nd;
    x->cap = nc;
    return 1;
}

static void bi_set_zero(BigInt *x) {
    x->sign = 0;
    x->len = 0;
}

static int bi_set_i32(BigInt *x, int32_t v) {
    if (v == 0) { bi_set_zero(x); return 1; }
    if (!bi_reserve(x, 1)) return 0;
    if (v > 0) {
        x->sign = 1;
        x->d[0] = (uint32_t)v;
    } else {
        x->sign = -1;
        x->d[0] = (uint32_t)(-(int64_t)v);
    }
    x->len = 1;
    return 1;
}

static int bi_copy(BigInt *dst, const BigInt *src) {
    if (dst == src) return 1;
    if (src->sign == 0 || src->len == 0) { bi_set_zero(dst); return 1; }
    if (!bi_reserve(dst, src->len)) return 0;
    memcpy(dst->d, src->d, (size_t)src->len * sizeof(uint32_t));
    dst->len = src->len;
    dst->sign = src->sign;
    return 1;
}

static int bi_is_zero(const BigInt *x) { return x->sign == 0 || x->len == 0; }
static int bi_is_even(const BigInt *x) { return bi_is_zero(x) || ((x->d[0] & 1U) == 0U); }
static void bi_negate(BigInt *x) { if (!bi_is_zero(x)) x->sign = -x->sign; }

static int bi_eq(const BigInt *a, const BigInt *b) {
    if (a->sign != b->sign || a->len != b->len) return 0;
    for (int i = 0; i < a->len; ++i) if (a->d[i] != b->d[i]) return 0;
    return 1;
}

static int bi_cmp_abs(const BigInt *a, const BigInt *b) {
    if (a->len != b->len) return (a->len > b->len) ? 1 : -1;
    for (int i = a->len - 1; i >= 0; --i) {
        if (a->d[i] != b->d[i]) return (a->d[i] > b->d[i]) ? 1 : -1;
    }
    return 0;
}

static void bi_shr1(BigInt *x) {
    if (bi_is_zero(x)) return;
    uint32_t carry = 0U;
    for (int i = x->len - 1; i >= 0; --i) {
        uint32_t cur = x->d[i];
        x->d[i] = (cur >> 1) | (carry << 31);
        carry = cur & 1U;
    }
    bi_trim(x);
}

static int bi_shl_bits(BigInt *dst, const BigInt *src, int shift) {
    if (bi_is_zero(src) || shift == 0) return bi_copy(dst, src);
    int wsh = shift / 32;
    int bsh = shift % 32;
    int need = src->len + wsh + (bsh ? 1 : 0);
    BigInt tmp;
    bi_init(&tmp);
    if (!bi_reserve(&tmp, need)) return 0;
    memset(tmp.d, 0, (size_t)need * sizeof(uint32_t));
    if (bsh == 0) {
        for (int i = 0; i < src->len; ++i) tmp.d[i + wsh] = src->d[i];
    } else {
        uint32_t carry = 0U;
        for (int i = 0; i < src->len; ++i) {
            uint64_t v = ((uint64_t)src->d[i] << bsh) | (uint64_t)carry;
            tmp.d[i + wsh] = (uint32_t)(v & 0xFFFFFFFFULL);
            carry = (uint32_t)(v >> 32);
        }
        tmp.d[src->len + wsh] = carry;
    }
    tmp.len = need;
    tmp.sign = src->sign;
    bi_trim(&tmp);
    bi_free(dst);
    *dst = tmp;
    return 1;
}

static int bi_add_abs(BigInt *out, const BigInt *a, const BigInt *b) {
    int n = (a->len > b->len) ? a->len : b->len;
    if (!bi_reserve(out, n + 1)) return 0;
    uint64_t carry = 0ULL;
    for (int i = 0; i < n; ++i) {
        uint64_t av = (i < a->len) ? (uint64_t)a->d[i] : 0ULL;
        uint64_t bv = (i < b->len) ? (uint64_t)b->d[i] : 0ULL;
        uint64_t s = av + bv + carry;
        out->d[i] = (uint32_t)(s & 0xFFFFFFFFULL);
        carry = s >> 32;
    }
    if (carry) { out->d[n] = (uint32_t)carry; out->len = n + 1; }
    else { out->len = n; }
    return 1;
}

/* Assumes |a| >= |b| */
static int bi_sub_abs(BigInt *out, const BigInt *a, const BigInt *b) {
    if (!bi_reserve(out, a->len)) return 0;
    uint64_t borrow = 0ULL;
    for (int i = 0; i < a->len; ++i) {
        uint64_t av = (uint64_t)a->d[i];
        uint64_t bv = (i < b->len) ? (uint64_t)b->d[i] : 0ULL;
        uint64_t sub = bv + borrow;
        if (av >= sub) {
            out->d[i] = (uint32_t)(av - sub);
            borrow = 0ULL;
        } else {
            out->d[i] = (uint32_t)((1ULL << 32) + av - sub);
            borrow = 1ULL;
        }
    }
    out->len = a->len;
    return 1;
}

static int bi_add(BigInt *dst, const BigInt *a, const BigInt *b) {
    if (bi_is_zero(a)) return bi_copy(dst, b);
    if (bi_is_zero(b)) return bi_copy(dst, a);
    BigInt res;
    bi_init(&res);
    int ok = 1;
    if (a->sign == b->sign) {
        ok = bi_add_abs(&res, a, b);
        res.sign = a->sign;
    } else {
        int cmp = bi_cmp_abs(a, b);
        if (cmp == 0) {
            bi_set_zero(&res);
        } else if (cmp > 0) {
            ok = bi_sub_abs(&res, a, b);
            res.sign = a->sign;
        } else {
            ok = bi_sub_abs(&res, b, a);
            res.sign = b->sign;
        }
    }
    if (!ok) { bi_free(&res); return 0; }
    bi_trim(&res);
    bi_free(dst);
    *dst = res;
    return 1;
}

static int bi_sub(BigInt *dst, const BigInt *a, const BigInt *b) {
    BigInt nb = *b;
    nb.sign = -b->sign;
    return bi_add(dst, a, &nb);
}

static int bi_mul(BigInt *dst, const BigInt *a, const BigInt *b) {
    if (bi_is_zero(a) || bi_is_zero(b)) { bi_set_zero(dst); return 1; }
    int n = a->len + b->len;
    BigInt res;
    bi_init(&res);
    if (!bi_reserve(&res, n)) return 0;
    memset(res.d, 0, (size_t)n * sizeof(uint32_t));
    for (int i = 0; i < a->len; ++i) {
        uint64_t carry = 0ULL;
        uint64_t ai = (uint64_t)a->d[i];
        for (int j = 0; j < b->len; ++j) {
            uint64_t cur = (uint64_t)res.d[i + j] + ai * (uint64_t)b->d[j] + carry;
            res.d[i + j] = (uint32_t)(cur & 0xFFFFFFFFULL);
            carry = cur >> 32;
        }
        res.d[i + b->len] = (uint32_t)((uint64_t)res.d[i + b->len] + carry);
    }
    res.len = n;
    res.sign = a->sign * b->sign;
    bi_trim(&res);
    bi_free(dst);
    *dst = res;
    return 1;
}

/* --- Exact Z[1/sqrt(2), i] (DyadicCyclotomic) Arbitrary-Precision Statevector Simulator ------ */

typedef struct {
    BigInt c[4]; /* (a + b*w + c*w^2 + d*w^3) / 2^k */
    int k;
} DC;

static void dc_init(DC *x) {
    for (int i = 0; i < 4; ++i) bi_init(&x->c[i]);
    x->k = 0;
}

static void dc_free(DC *x) {
    for (int i = 0; i < 4; ++i) bi_free(&x->c[i]);
    x->k = 0;
}

static void dc_set_zero(DC *x) {
    for (int i = 0; i < 4; ++i) bi_set_zero(&x->c[i]);
    x->k = 0;
}

static int dc_set_i32(DC *x, int32_t a, int32_t b, int32_t c, int32_t d, int k) {
    if (!bi_set_i32(&x->c[0], a) || !bi_set_i32(&x->c[1], b) ||
        !bi_set_i32(&x->c[2], c) || !bi_set_i32(&x->c[3], d)) return 0;
    x->k = k;
    return 1;
}

static int dc_copy(DC *dst, const DC *src) {
    if (dst == src) return 1;
    for (int i = 0; i < 4; ++i) {
        if (!bi_copy(&dst->c[i], &src->c[i])) return 0;
    }
    dst->k = src->k;
    return 1;
}

static int dc_is_zero(const DC *x) {
    return bi_is_zero(&x->c[0]) && bi_is_zero(&x->c[1]) &&
           bi_is_zero(&x->c[2]) && bi_is_zero(&x->c[3]);
}

static void dc_reduce(DC *x) {
    if (dc_is_zero(x)) { x->k = 0; return; }
    while (x->k > 0 &&
           bi_is_even(&x->c[0]) && bi_is_even(&x->c[1]) &&
           bi_is_even(&x->c[2]) && bi_is_even(&x->c[3])) {
        for (int i = 0; i < 4; ++i) bi_shr1(&x->c[i]);
        x->k--;
    }
}

static int dc_add(DC *out, const DC *x, const DC *y) {
    const DC *hi = (x->k >= y->k) ? x : y;
    const DC *lo = (x->k >= y->k) ? y : x;
    int sh = hi->k - lo->k;
    DC res;
    dc_init(&res);
    res.k = hi->k;
    for (int i = 0; i < 4; ++i) {
        BigInt shifted;
        bi_init(&shifted);
        if (!bi_shl_bits(&shifted, &lo->c[i], sh) || !bi_add(&res.c[i], &hi->c[i], &shifted)) {
            bi_free(&shifted);
            dc_free(&res);
            return 0;
        }
        bi_free(&shifted);
    }
    dc_reduce(&res);
    dc_free(out);
    *out = res;
    return 1;
}

static int dc_sub(DC *out, const DC *x, const DC *y) {
    DC ny;
    dc_init(&ny);
    if (!dc_copy(&ny, y)) { dc_free(&ny); return 0; }
    for (int i = 0; i < 4; ++i) bi_negate(&ny.c[i]);
    int ok = dc_add(out, x, &ny);
    dc_free(&ny);
    return ok;
}

static int dc_mul(DC *out, const DC *x, const DC *y) {
    if (dc_is_zero(x) || dc_is_zero(y)) { dc_set_zero(out); return 1; }
    if (x->k > INT_MAX - y->k) return 0;
    DC res;
    dc_init(&res);
    BigInt p, acc;
    bi_init(&p);
    bi_init(&acc);
    static const int signs[4][4] = {
        { 1, -1, -1, -1},
        { 1,  1, -1, -1},
        { 1,  1,  1, -1},
        { 1,  1,  1,  1}
    };
    static const int yidx[4][4] = {
        {0, 3, 2, 1},
        {1, 0, 3, 2},
        {2, 1, 0, 3},
        {3, 2, 1, 0}
    };
    int ok = 1;
    for (int r = 0; r < 4 && ok; ++r) {
        bi_set_zero(&acc);
        for (int j = 0; j < 4 && ok; ++j) {
            ok = bi_mul(&p, &x->c[j], &y->c[yidx[r][j]]);
            if (!ok) break;
            if (signs[r][j] < 0) ok = bi_sub(&acc, &acc, &p);
            else ok = bi_add(&acc, &acc, &p);
        }
        if (ok) ok = bi_copy(&res.c[r], &acc);
    }
    bi_free(&p);
    bi_free(&acc);
    if (!ok) { dc_free(&res); return 0; }
    res.k = x->k + y->k;
    dc_reduce(&res);
    dc_free(out);
    *out = res;
    return 1;
}

static int dc_eq(const DC *x, const DC *y) {
    DC rx, ry;
    dc_init(&rx); dc_init(&ry);
    if (!dc_copy(&rx, x) || !dc_copy(&ry, y)) { dc_free(&rx); dc_free(&ry); return 0; }
    dc_reduce(&rx);
    dc_reduce(&ry);
    int eq = (rx.k == ry.k);
    for (int i = 0; i < 4 && eq; ++i) eq = bi_eq(&rx.c[i], &ry.c[i]);
    dc_free(&rx); dc_free(&ry);
    return eq;
}

static int dc_set_omega_pow(DC *out, int p) {
    static const int8_t tbl[8][4] = {
        {1,0,0,0}, {0,1,0,0}, {0,0,1,0}, {0,0,0,1},
        {-1,0,0,0}, {0,-1,0,0}, {0,0,-1,0}, {0,0,0,-1}
    };
    int idx = p & 7;
    return dc_set_i32(out, tbl[idx][0], tbl[idx][1], tbl[idx][2], tbl[idx][3], 0);
}

static int sim_apply_circuit(const CircuitC *c, DC *st) {
    int dim = 1 << c->n;
    DC inv_s2, w1, w2, w6, w7, s_sum, s_diff, t0, t1;
    dc_init(&inv_s2); dc_init(&w1); dc_init(&w2); dc_init(&w6); dc_init(&w7);
    dc_init(&s_sum); dc_init(&s_diff); dc_init(&t0); dc_init(&t1);
    int ok = dc_set_i32(&inv_s2, 0, 1, 0, -1, 1) &&
             dc_set_omega_pow(&w1, 1) && dc_set_omega_pow(&w2, 2) &&
             dc_set_omega_pow(&w6, 6) && dc_set_omega_pow(&w7, 7);

    for (int gi = 0; gi < c->n_gates && ok; ++gi) {
        Gate g = c->gates[gi];
        if (g.op == G_X) {
            int bit = 1 << g.q0;
            for (int i = 0; i < dim; ++i) {
                if ((i & bit) == 0) { DC tmp = st[i]; st[i] = st[i | bit]; st[i | bit] = tmp; }
            }
        } else if (g.op == G_Z) {
            int bit = 1 << g.q0;
            for (int i = 0; i < dim; ++i) {
                if (i & bit) {
                    for (int k = 0; k < 4; ++k) bi_negate(&st[i].c[k]);
                }
            }
        } else if (g.op == G_S || g.op == G_SDG || g.op == G_T || g.op == G_TDG) {
            const DC *w = (g.op == G_T) ? &w1 : (g.op == G_S) ? &w2 : (g.op == G_SDG) ? &w6 : &w7;
            int bit = 1 << g.q0;
            for (int i = 0; i < dim && ok; ++i) {
                if (i & bit) ok = dc_mul(&st[i], &st[i], w);
            }
        } else if (g.op == G_H) {
            int bit = 1 << g.q0;
            for (int i = 0; i < dim && ok; ++i) {
                if ((i & bit) == 0) {
                    int j = i | bit;
                    ok = dc_add(&s_sum, &st[i], &st[j]) &&
                         dc_sub(&s_diff, &st[i], &st[j]) &&
                         dc_mul(&t0, &s_sum, &inv_s2) &&
                         dc_mul(&t1, &s_diff, &inv_s2) &&
                         dc_copy(&st[i], &t0) &&
                         dc_copy(&st[j], &t1);
                }
            }
        } else if (g.op == G_CX) {
            int cb = 1 << g.q0, tb = 1 << g.q1;
            for (int i = 0; i < dim; ++i) {
                if ((i & cb) && ((i & tb) == 0)) {
                    int j = i | tb;
                    DC tmp = st[i]; st[i] = st[j]; st[j] = tmp;
                }
            }
        }
    }
    dc_free(&inv_s2); dc_free(&w1); dc_free(&w2); dc_free(&w6); dc_free(&w7);
    dc_free(&s_sum); dc_free(&s_diff); dc_free(&t0); dc_free(&t1);
    return ok;
}

static int verify_small_unitaries(const CircuitC *c_orig, const CircuitC *c_opt, int is_gad_proj) {
    int n_data = c_orig->n;
    int n_opt = c_opt->n;
    int h = n_opt - n_data;
    if (h < 0 || n_opt > 10) return 0;
    int dim_data = 1 << n_data;
    int dim_opt = 1 << n_opt;
    DC *s1 = (DC *)calloc((size_t)dim_data, sizeof(DC));
    DC *s2 = (DC *)calloc((size_t)dim_opt, sizeof(DC));
    if (!s1 || !s2) { free(s1); free(s2); return 0; }
    for (int i = 0; i < dim_data; ++i) dc_init(&s1[i]);
    for (int i = 0; i < dim_opt; ++i) dc_init(&s2[i]);

    DC sqrt2, scale, a_val, b_val, w_k, prod;
    dc_init(&sqrt2); dc_init(&scale); dc_init(&a_val); dc_init(&b_val); dc_init(&w_k); dc_init(&prod);
    int ok = dc_set_i32(&sqrt2, 0, 1, 0, -1, 0) && dc_set_i32(&scale, 1, 0, 0, 0, 0);
    if (ok && is_gad_proj) {
        for (int i = 0; i < h && ok; ++i) ok = dc_mul(&scale, &scale, &sqrt2);
    }

    int phase_k = -1;
    for (int col = 0; col < dim_data && ok; ++col) {
        for (int i = 0; i < dim_data; ++i) dc_set_zero(&s1[i]);
        for (int i = 0; i < dim_opt; ++i) dc_set_zero(&s2[i]);
        ok = dc_set_i32(&s1[col], 1, 0, 0, 0, 0) &&
             dc_set_i32(&s2[col], 1, 0, 0, 0, 0) &&
             sim_apply_circuit(c_orig, s1) &&
             sim_apply_circuit(c_opt, s2);
        int lim = is_gad_proj ? dim_data : dim_opt;
        for (int row = 0; row < lim && ok; ++row) {
            ok = dc_copy(&a_val, &s1[row]);
            if (!ok) break;
            dc_reduce(&a_val);
            if (is_gad_proj) ok = dc_mul(&b_val, &s2[row], &scale);
            else { ok = dc_copy(&b_val, &s2[row]); if (ok) dc_reduce(&b_val); }
            if (!ok) break;
            if (dc_is_zero(&a_val) && dc_is_zero(&b_val)) continue;
            if (dc_is_zero(&a_val) || dc_is_zero(&b_val)) { ok = 0; break; }
            if (phase_k < 0) {
                for (int k = 0; k < 8; ++k) {
                    if (!dc_set_omega_pow(&w_k, k) || !dc_mul(&prod, &a_val, &w_k)) { ok = 0; break; }
                    if (dc_eq(&prod, &b_val)) { phase_k = k; break; }
                }
                if (phase_k < 0) { ok = 0; break; }
            } else {
                if (!dc_set_omega_pow(&w_k, phase_k) || !dc_mul(&prod, &a_val, &w_k) || !dc_eq(&prod, &b_val)) {
                    ok = 0;
                    break;
                }
            }
        }
    }
    dc_free(&sqrt2); dc_free(&scale); dc_free(&a_val); dc_free(&b_val); dc_free(&w_k); dc_free(&prod);
    for (int i = 0; i < dim_data; ++i) dc_free(&s1[i]);
    for (int i = 0; i < dim_opt; ++i) dc_free(&s2[i]);
    free(s1); free(s2);
    return ok && phase_k >= 0;
}

/* Supplemental seeded Z/8Z computational-basis check (runs only when both circuits have 0 H gates) */
static int verify_seeded_diagonal_basis(const CircuitC *c_orig, const CircuitC *c_opt) {
    for (int i = 0; i < c_orig->n_gates; ++i) if (c_orig->gates[i].op == G_H) return 1;
    for (int i = 0; i < c_opt->n_gates; ++i) if (c_opt->gates[i].op == G_H) return 1;
    int n = c_orig->n, nw = c_orig->nw;

    uint64_t seed = 0x20261207deadbeefULL;
    int global_off = -1;
    DC w_p1, w_off, w_p2, prod;
    dc_init(&w_p1); dc_init(&w_off); dc_init(&w_p2); dc_init(&prod);

    int ok = 1;
    for (int tr = 0; tr < 2048 && ok; ++tr) {
        VecN x; vn_zero(&x);
        if (tr == 0) { /* |0> */ }
        else if (tr <= n) { vn_set(&x, tr - 1); }
        else {
            for (int w = 0; w < nw; ++w) {
                seed = seed * 6364136223846793005ULL + 1442695040888963407ULL;
                x.w[w] = seed;
            }
            int rem = n & 63;
            if (rem) x.w[nw - 1] &= (1ULL << rem) - 1ULL;
        }
        VecN s1 = x, s2 = x;
        int p1 = 0, p2 = 0;
        for (int i = 0; i < c_orig->n_gates; ++i) {
            Gate g = c_orig->gates[i];
            if (g.op == G_CX) { if (vn_get(&s1, g.q0)) vn_flip(&s1, g.q1); }
            else if (g.op == G_X) vn_flip(&s1, g.q0);
            else if (g.op == G_T) { if (vn_get(&s1, g.q0)) p1 += 1; }
            else if (g.op == G_S) { if (vn_get(&s1, g.q0)) p1 += 2; }
            else if (g.op == G_Z) { if (vn_get(&s1, g.q0)) p1 += 4; }
            else if (g.op == G_SDG) { if (vn_get(&s1, g.q0)) p1 += 6; }
            else if (g.op == G_TDG) { if (vn_get(&s1, g.q0)) p1 += 7; }
        }
        for (int i = 0; i < c_opt->n_gates; ++i) {
            Gate g = c_opt->gates[i];
            if (g.op == G_CX) { if (vn_get(&s2, g.q0)) vn_flip(&s2, g.q1); }
            else if (g.op == G_X) vn_flip(&s2, g.q0);
            else if (g.op == G_T) { if (vn_get(&s2, g.q0)) p2 += 1; }
            else if (g.op == G_S) { if (vn_get(&s2, g.q0)) p2 += 2; }
            else if (g.op == G_Z) { if (vn_get(&s2, g.q0)) p2 += 4; }
            else if (g.op == G_SDG) { if (vn_get(&s2, g.q0)) p2 += 6; }
            else if (g.op == G_TDG) { if (vn_get(&s2, g.q0)) p2 += 7; }
        }
        if (!vn_eq(&s1, &s2, nw)) {
            fprintf(stderr, "ERROR: Basis state output mismatch at trial %d\n", tr);
            ok = 0;
            break;
        }
        int diff = (p2 - p1) & 7;
        if (global_off < 0) global_off = diff;
        else if (diff != global_off) {
            fprintf(stderr, "ERROR: Z/8Z phase mismatch at trial %d\n", tr);
            ok = 0;
            break;
        }
        if (!dc_set_omega_pow(&w_p1, p1) || !dc_set_omega_pow(&w_off, global_off) ||
            !dc_set_omega_pow(&w_p2, p2) || !dc_mul(&prod, &w_p1, &w_off) ||
            !dc_eq(&prod, &w_p2)) {
            ok = 0;
            break;
        }
    }
    dc_free(&w_p1); dc_free(&w_off); dc_free(&w_p2); dc_free(&prod);
    return ok;
}

int main(int argc, char **argv) {
    if (argc != 7) {
        fprintf(stderr, "Usage: %s <qasm-eq|gad-small> <orig.qasm> <opt.qasm> <exp_t> <n_data> <h_anc>\n", argv[0]);
        return 2;
    }
    const char *mode = argv[1];
    const char *orig_path = argv[2];
    const char *opt_path = argv[3];
    int exp_t = 0, n_data = 0, h_anc = 0;
    if (!parse_strict_int(argv[4], 0, MAX_GATES, &exp_t) ||
        !parse_strict_int(argv[5], 1, MAX_N, &n_data) ||
        !parse_strict_int(argv[6], 0, MAX_N - n_data, &h_anc)) {
        fprintf(stderr, "ERROR: invalid integer CLI arguments (exp_t, n_data, h_anc)\n");
        return 2;
    }

    CircuitC c_orig, c_opt;
    if (!parse_qasm_file(orig_path, &c_orig) || !parse_qasm_file(opt_path, &c_opt)) {
        free(c_orig.gates);
        free(c_opt.gates);
        return 1;
    }

    int opt_t = count_t_gates(&c_opt);
    if (opt_t != exp_t) {
        fprintf(stderr, "ERROR: T-count mismatch: actual=%d expected=%d\n", opt_t, exp_t);
        free(c_orig.gates); free(c_opt.gates);
        return 1;
    }
    if (c_opt.n != n_data + h_anc) {
        fprintf(stderr, "ERROR: Qubit count mismatch: actual=%d expected=%d+%d\n", c_opt.n, n_data, h_anc);
        free(c_orig.gates); free(c_opt.gates);
        return 1;
    }

    if (strcmp(mode, "gad-small") == 0) {
        if (c_orig.n != n_data) {
            fprintf(stderr, "ERROR: raw orig qubit mismatch\n");
            free(c_orig.gates); free(c_opt.gates);
            return 1;
        }
        int ok = verify_small_unitaries(&c_orig, &c_opt, 1);
        free(c_orig.gates); free(c_opt.gates);
        if (!ok) { fprintf(stderr, "ERROR: Exact gad-small DyadicCyclotomic unitary check FAILED\n"); return 1; }
        printf("C11_UBSAN_OK mode=gad-small n_data=%d h_anc=%d opt_t=%d exact_unitary=PASS\n", n_data, h_anc, opt_t);
        return 0;
    }

    if (strcmp(mode, "qasm-eq") != 0) {
        fprintf(stderr, "ERROR: unknown mode %s\n", mode);
        free(c_orig.gates); free(c_opt.gates);
        return 2;
    }
    if (c_orig.n != c_opt.n) {
        fprintf(stderr, "ERROR: qasm-eq qubit count mismatch\n");
        free(c_orig.gates); free(c_opt.gates);
        return 1;
    }

    BlockStats *ba = (BlockStats *)calloc(1U, sizeof(BlockStats));
    BlockStats *bb = (BlockStats *)calloc(1U, sizeof(BlockStats));
    if (!ba || !bb || !extract_block_stats(&c_orig, ba) || !extract_block_stats(&c_opt, bb)) {
        if (ba) { free_block_stats(ba); free(ba); }
        if (bb) { free_block_stats(bb); free(bb); }
        free(c_orig.gates); free(c_opt.gates);
        return 1;
    }

    if (ba->first_t != bb->first_t) {
        fprintf(stderr, "ERROR: pre-T gate prefix length mismatch (%d vs %d)\n", ba->first_t, bb->first_t);
        free_block_stats(ba); free(ba); free_block_stats(bb); free(bb);
        free(c_orig.gates); free(c_opt.gates);
        return 1;
    }
    for (int i = 0; i < ba->first_t; ++i) {
        if (c_orig.gates[i].op != c_opt.gates[i].op ||
            c_orig.gates[i].q0 != c_opt.gates[i].q0 ||
            c_orig.gates[i].q1 != c_opt.gates[i].q1) {
            fprintf(stderr, "ERROR: pre-T prefix gate %d mismatch\n", i);
            free_block_stats(ba); free(ba); free_block_stats(bb); free(bb);
            free(c_orig.gates); free(c_opt.gates);
            return 1;
        }
    }

    int n = c_opt.n, nw = c_opt.nw;
    int64_t triples = (int64_t)n * (int64_t)(n + 1) * (int64_t)(n + 2) / 6;
    for (int a = 0; a < n; ++a) {
        for (int b = a; b < n; ++b) {
            if (!vn_eq(&ba->tri[a * n + b], &bb->tri[a * n + b], nw)) {
                for (int c = b; c < n; ++c) {
                    if (vn_get(&ba->tri[a * n + b], c) != vn_get(&bb->tri[a * n + b], c)) {
                        fprintf(stderr, "ERROR: Signature tensor mismatch at (%d,%d,%d)\n", a, b, c);
                        break;
                    }
                }
                free_block_stats(ba); free(ba); free_block_stats(bb); free(bb);
                free(c_orig.gates); free(c_opt.gates);
                return 1;
            }
        }
    }

    int s_vec[MAX_N];
    VecN *cz_rows = (VecN *)calloc((size_t)n, sizeof(VecN));
    if (!cz_rows || !extract_diag_clifford_diff(&bb->post_tab, &ba->post_tab, s_vec, cz_rows)) {
        free(cz_rows);
        free_block_stats(ba); free(ba); free_block_stats(bb); free(bb);
        free(c_orig.gates); free(c_opt.gates);
        return 1;
    }

    for (int a = 0; a < n; ++a) {
        if (((ba->L[a] + 2 * s_vec[a]) & 7) != bb->L[a]) {
            fprintf(stderr, "ERROR: Z/8Z linear moment mismatch at qubit %d\n", a);
            free(cz_rows);
            free_block_stats(ba); free(ba); free_block_stats(bb); free(bb);
            free(c_orig.gates); free(c_opt.gates);
            return 1;
        }
        for (int b = a + 1; b < n; ++b) {
            int q_ab = vn_get(&cz_rows[a], b);
            if (((ba->Q[a * n + b] + 2 * q_ab) & 3) != bb->Q[a * n + b]) {
                fprintf(stderr, "ERROR: Z/8Z quadratic moment mismatch at (%d,%d)\n", a, b);
                free(cz_rows);
                free_block_stats(ba); free(ba); free_block_stats(bb); free(bb);
                free(c_orig.gates); free(c_opt.gates);
                return 1;
            }
        }
    }
    free(cz_rows);

    int exact_unitary_done = 0;
    if (n <= 10) {
        if (!verify_small_unitaries(&c_orig, &c_opt, 0)) {
            fprintf(stderr, "ERROR: Full 2^n x 2^n DyadicCyclotomic unitary check FAILED\n");
            free_block_stats(ba); free(ba); free_block_stats(bb); free(bb);
            free(c_orig.gates); free(c_opt.gates);
            return 1;
        }
        exact_unitary_done = 1;
    } else {
        if (!verify_seeded_diagonal_basis(&c_orig, &c_opt)) {
            free_block_stats(ba); free(ba); free_block_stats(bb); free(bb);
            free(c_orig.gates); free(c_opt.gates);
            return 1;
        }
    }
    (void)nw;

    printf("C11_UBSAN_OK mode=qasm-eq n=%d n_data=%d h_anc=%d opt_t=%d triples=%" PRId64 " full_2n_unitary=%d\n",
           n, n_data, h_anc, opt_t, triples, exact_unitary_done);
    free_block_stats(ba); free(ba); free_block_stats(bb); free(bb);
    free(c_orig.gates); free(c_opt.gates);
    return 0;
}
