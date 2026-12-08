/*
 * certify_hyperbolic_floquet_spacetime.c -- Hardened ISO C11 + UBSan exact bulk
 * phenomenological spacetime fault-distance prover for 6-round CSS hyperbolic
 * Floquet codes (column-weight-2 detector matching graph on F x Z).
 *
 * Algorithm:
 *   Exact infinite-time 2-label BFS (Thomassen / Breuckmann shortest nontrivial
 *   Z_2^k-labeled cycle theorem on F x Z with zero time wraparound), finding the
 *   exact minimum-weight zero-detector nontrivial-logical fault set over all
 *   single-qubit data Pauli errors and single weight-2 measurement errors.
 *   Includes independent in-C verification of the reconstructed fault witness
 *   (zero fired detectors across all (face, cycle) pairs and nonzero logical
 *   flip mask), embedded FIPS 180-4 SHA-256 of the input file, strict stdout
 *   fflush/ferror checks (/dev/full safe), and zero floating-point arithmetic.
 *
 * Compile:
 *   cc -std=c11 -pedantic-errors -O3 -Wall -Wextra -Werror -DNDEBUG \
 *      -fsanitize=undefined -fno-sanitize-recover=all \
 *      -o certify_hyperbolic_floquet_spacetime scripts/certify_hyperbolic_floquet_spacetime.c
 *
 * Usage:
 *   certify_hyperbolic_floquet_spacetime --input FILE --cap C
 */
#define _POSIX_C_SOURCE 200809L
#include <errno.h>
#include <inttypes.h>
#include <limits.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define MAX_FACES 2048
#define MAX_FAULTS 16384
#define MAX_CAP 32
#define MAX_QSTATES 524288

static void die(const char *msg) {
  fprintf(stderr, "error: %s\n", msg);
  exit(2);
}

static void *xmalloc(size_t n) {
  void *p = malloc(n ? n : 1u);
  if (!p) die("out of memory");
  return p;
}

static void *xcalloc(size_t a, size_t b) {
  void *p = calloc(a ? a : 1u, b ? b : 1u);
  if (!p) die("out of memory");
  return p;
}

static int64_t now_ms(void) {
  struct timespec ts;
  if (clock_gettime(CLOCK_MONOTONIC, &ts) != 0) die("clock_gettime failed");
  return (int64_t)ts.tv_sec * 1000 + (int64_t)(ts.tv_nsec / 1000000);
}

static int parse_int_checked(const char *s, const char *name) {
  if (!s || !*s) die(name);
  errno = 0;
  char *end = NULL;
  long long v = strtoll(s, &end, 10);
  if (errno == ERANGE || end == s || *end != '\0' || v < INT_MIN || v > INT_MAX) die(name);
  return (int)v;
}

static uint64_t parse_hex64_checked(const char *s, const char *name) {
  if (!s || !*s) die(name);
  errno = 0;
  char *end = NULL;
  unsigned long long v = strtoull(s, &end, 16);
  if (errno == ERANGE || end == s || *end != '\0') die(name);
  return (uint64_t)v;
}

/* ==================== Embedded Pure-C FIPS 180-4 SHA-256 ==================== */
static const uint32_t SHA256_K[64] = {
  0x428a2f98u, 0x71374491u, 0xb5c0fbcfu, 0xe9b5dba5u, 0x3956c25bu, 0x59f111f1u, 0x923f82a4u, 0xab1c5ed5u,
  0xd807aa98u, 0x12835b01u, 0x243185beu, 0x550c7dc3u, 0x72be5d74u, 0x80deb1feu, 0x9bdc06a7u, 0xc19bf174u,
  0xe49b69c1u, 0xefbe4786u, 0x0fc19dc6u, 0x240ca1ccu, 0x2de92c6fu, 0x4a7484aau, 0x5cb0a9dcu, 0x76f988dau,
  0x983e5152u, 0xa831c66du, 0xb00327c8u, 0xbf597fc7u, 0xc6e00bf3u, 0xd5a79147u, 0x06ca6351u, 0x14292967u,
  0x27b70a85u, 0x2e1b2138u, 0x4d2c6dfcu, 0x53380d13u, 0x650a7354u, 0x766a0abbu, 0x81c2c92eu, 0x92722c85u,
  0xa2bfe8a1u, 0xa81a664bu, 0xc24b8b70u, 0xc76c51a3u, 0xd192e819u, 0xd6990624u, 0xf40e3585u, 0x106aa070u,
  0x19a4c116u, 0x1e376c08u, 0x2748774cu, 0x34b0bcb5u, 0x391c0cb3u, 0x4ed8aa4au, 0x5b9cca4fu, 0x682e6ff3u,
  0x748f82eeu, 0x78a5636fu, 0x84c87814u, 0x8cc70208u, 0x90befffau, 0xa4506cebu, 0xbef9a3f7u, 0xc67178f2u
};

static inline uint32_t rotr32(uint32_t x, unsigned r) {
  return (x >> r) | (x << (32u - r));
}

static void sha256_block(uint32_t st[8], const uint8_t b[64]) {
  uint32_t w[64];
  for (int i = 0; i < 16; i++) {
    w[i] = ((uint32_t)b[4 * i] << 24) | ((uint32_t)b[4 * i + 1] << 16) |
           ((uint32_t)b[4 * i + 2] << 8) | (uint32_t)b[4 * i + 3];
  }
  for (int i = 16; i < 64; i++) {
    uint32_t s0 = rotr32(w[i - 15], 7u) ^ rotr32(w[i - 15], 18u) ^ (w[i - 15] >> 3);
    uint32_t s1 = rotr32(w[i - 2], 17u) ^ rotr32(w[i - 2], 19u) ^ (w[i - 2] >> 10);
    w[i] = w[i - 16] + s0 + w[i - 7] + s1;
  }
  uint32_t a = st[0], b0 = st[1], c = st[2], d = st[3];
  uint32_t e = st[4], f = st[5], g = st[6], h = st[7];
  for (int i = 0; i < 64; i++) {
    uint32_t S1 = rotr32(e, 6u) ^ rotr32(e, 11u) ^ rotr32(e, 25u);
    uint32_t ch = (e & f) ^ (~e & g);
    uint32_t t1 = h + S1 + ch + SHA256_K[i] + w[i];
    uint32_t S0 = rotr32(a, 2u) ^ rotr32(a, 13u) ^ rotr32(a, 22u);
    uint32_t maj = (a & b0) ^ (a & c) ^ (b0 & c);
    uint32_t t2 = S0 + maj;
    h = g; g = f; f = e; e = d + t1;
    d = c; c = b0; b0 = a; a = t1 + t2;
  }
  st[0] += a; st[1] += b0; st[2] += c; st[3] += d;
  st[4] += e; st[5] += f; st[6] += g; st[7] += h;
}

static void sha256_hex(const uint8_t *data, size_t len, char out[65]) {
  uint32_t st[8] = {
    0x6a09e667u, 0xbb67ae85u, 0x3c6ef372u, 0xa54ff53au,
    0x510e527fu, 0x9b05688cu, 0x1f83d9abu, 0x5be0cd19u
  };
  size_t off = 0;
  while (len - off >= 64u) {
    sha256_block(st, data + off);
    off += 64u;
  }
  uint8_t tail[128];
  memset(tail, 0, sizeof(tail));
  size_t rem = len - off;
  if (rem) memcpy(tail, data + off, rem);
  tail[rem] = 0x80u;
  size_t total = (rem + 9u <= 64u) ? 64u : 128u;
  uint64_t bits = (uint64_t)len * 8ULL;
  for (int i = 0; i < 8; i++) tail[total - 1u - (size_t)i] = (uint8_t)(bits >> (8 * i));
  sha256_block(st, tail);
  if (total == 128u) sha256_block(st, tail + 64);
  for (int i = 0; i < 8; i++) snprintf(out + 8 * i, 9u, "%08" PRIx32, st[i]);
  out[64] = '\0';
}

static uint8_t *read_entire_file(const char *path, size_t *out_len) {
  FILE *f = fopen(path, "rb");
  if (!f) die("cannot open input file");
  size_t cap = 65536u, len = 0u;
  uint8_t *buf = xmalloc(cap);
  for (;;) {
    if (len == cap) {
      if (cap > (size_t)64u * 1024u * 1024u) { free(buf); fclose(f); die("input file too large"); }
      cap *= 2u;
      uint8_t *nb = realloc(buf, cap);
      if (!nb) { free(buf); fclose(f); die("out of memory"); }
      buf = nb;
    }
    size_t got = fread(buf + len, 1u, cap - len, f);
    len += got;
    if (got == 0u) {
      if (ferror(f)) { free(buf); fclose(f); die("read error"); }
      break;
    }
  }
  if (fclose(f) != 0) { free(buf); die("fclose failed"); }
  *out_len = len;
  return buf;
}

typedef struct {
  int u, v, ds, ds_base;
  uint64_t lo, hi;
} FaultEdge;

typedef struct {
  int to, dds, fi, is_fwd;
  uint64_t lo, hi;
} AdjEdge;

typedef struct {
  int face, ds, dist, parent_q, fi, cyc_off;
  uint64_t lo, hi;
} QNode;

typedef struct {
  uint8_t count;
  uint64_t lo1, hi1;
} VisState;

static int next_tok(const uint8_t **pp, const uint8_t *end, char *out, size_t cap) {
  const uint8_t *p = *pp;
  while (p < end && (*p == ' ' || *p == '\t' || *p == '\n' || *p == '\r' || *p == '\f' || *p == '\v')) {
    p++;
  }
  if (p >= end) {
    *pp = p;
    return 0;
  }
  size_t len = 0u;
  while (p < end && !(*p == ' ' || *p == '\t' || *p == '\n' || *p == '\r' || *p == '\f' || *p == '\v')) {
    if (len + 1u >= cap) die("token exceeds buffer");
    out[len++] = (char)*p++;
  }
  out[len] = '\0';
  *pp = p;
  return 1;
}

static int valid_logical_label_width(uint64_t lo, uint64_t hi, int k) {
  if (k <= 64) {
    if (hi != 0ULL) return 0;
    if (k < 64) {
      uint64_t mask = (1ULL << k) - 1ULL;
      if ((lo & ~mask) != 0ULL) return 0;
    }
    return 1;
  }
  if (k < 128) {
    uint64_t hmask = (1ULL << (k - 64)) - 1ULL;
    if ((hi & ~hmask) != 0ULL) return 0;
  }
  return 1;
}

int main(int argc, char **argv) {
  const char *in_path = NULL;
  int cap = 12;
  for (int i = 1; i < argc; i++) {
    if (strcmp(argv[i], "--input") == 0 && i + 1 < argc) {
      in_path = argv[++i];
    } else if (strcmp(argv[i], "--cap") == 0 && i + 1 < argc) {
      cap = parse_int_checked(argv[++i], "cap");
    } else {
      die("unknown argument");
    }
  }
  if (!in_path) die("missing --input");
  if (cap < 1 || cap > MAX_CAP) die("cap out of range");

  size_t file_len = 0u;
  uint8_t *file_buf = read_entire_file(in_path, &file_len);
  char input_sha[65];
  sha256_hex(file_buf, file_len, input_sha);

  /* Parse directly from the hashed memory buffer (zero hash-to-parse TOCTOU). */
  const uint8_t *cur_p = file_buf;
  const uint8_t *end_p = file_buf + file_len;
  char t1[64], t2[64], t3[64], t4[64], t5[64], t6[64];
  if (!next_tok(&cur_p, end_p, t1, sizeof(t1)) ||
      !next_tok(&cur_p, end_p, t2, sizeof(t2)) ||
      !next_tok(&cur_p, end_p, t3, sizeof(t3))) {
    die("bad header");
  }
  int num_faces = parse_int_checked(t1, "num_faces");
  int num_faults = parse_int_checked(t2, "num_faults");
  int k = parse_int_checked(t3, "k");
  if (num_faces < 1 || num_faces > MAX_FACES) die("num_faces out of range");
  if (num_faults < 1 || num_faults > MAX_FAULTS) die("num_faults out of range");
  if (k < 1 || k > 128) die("k out of range");

  FaultEdge *faults = xcalloc((size_t)num_faults, sizeof(FaultEdge));
  int *deg = xcalloc((size_t)num_faces, sizeof(int));
  for (int i = 0; i < num_faults; i++) {
    if (!next_tok(&cur_p, end_p, t1, sizeof(t1)) ||
        !next_tok(&cur_p, end_p, t2, sizeof(t2)) ||
        !next_tok(&cur_p, end_p, t3, sizeof(t3)) ||
        !next_tok(&cur_p, end_p, t4, sizeof(t4)) ||
        !next_tok(&cur_p, end_p, t5, sizeof(t5)) ||
        !next_tok(&cur_p, end_p, t6, sizeof(t6))) {
      die("bad fault row");
    }
    int u = parse_int_checked(t1, "u");
    int v = parse_int_checked(t2, "v");
    int ds = parse_int_checked(t3, "ds");
    int ds_base = parse_int_checked(t4, "ds_base");
    uint64_t lo = parse_hex64_checked(t5, "lo");
    uint64_t hi = parse_hex64_checked(t6, "hi");
    if (u < 0 || u >= num_faces || v < 0 || v >= num_faces) die("face id out of range");
    /* Canonical unit-stride contract required by the |nds| <= best_d - nd pruning rule. */
    if (ds < -1 || ds > 1 || ds_base < -1 || ds_base > 1) die("ds out of unit-stride range [-1, 1]");
    if (!valid_logical_label_width(lo, hi, k)) die("logical label exceeds declared logical width k");
    faults[i].u = u;
    faults[i].v = v;
    faults[i].ds = ds;
    faults[i].ds_base = ds_base;
    faults[i].lo = lo;
    faults[i].hi = hi;
    deg[u]++;
    deg[v]++;
  }
  if (next_tok(&cur_p, end_p, t1, sizeof(t1))) die("trailing tokens in input");
  free(file_buf);

  int *adj_off = xcalloc((size_t)(num_faces + 1), sizeof(int));
  for (int i = 0; i < num_faces; i++) adj_off[i + 1] = adj_off[i] + deg[i];
  AdjEdge *adj = xcalloc((size_t)adj_off[num_faces], sizeof(AdjEdge));
  int *cur_pos = xcalloc((size_t)num_faces, sizeof(int));
  memcpy(cur_pos, adj_off, (size_t)num_faces * sizeof(int));
  for (int i = 0; i < num_faults; i++) {
    int u = faults[i].u, v = faults[i].v, ds = faults[i].ds;
    uint64_t lo = faults[i].lo, hi = faults[i].hi;
    adj[cur_pos[u]++] = (AdjEdge){ v, ds, i, 1, lo, hi };
    adj[cur_pos[v]++] = (AdjEdge){ u, -ds, i, 0, lo, hi };
  }
  free(deg);
  free(cur_pos);

  int64_t t_start = now_ms();
  int ds_span = 2 * cap + 1;
  size_t vis_sz = (size_t)num_faces * (size_t)ds_span;
  VisState *vis = xcalloc(vis_sz, sizeof(VisState));
  QNode *queue = xmalloc((size_t)MAX_QSTATES * sizeof(QNode));

  int best_d = cap + 1;
  uint64_t best_lo = 0ULL, best_hi = 0ULL;
  int best_fi[MAX_CAP];
  int best_cyc[MAX_CAP];
  uint64_t states_visited = 0ULL;

  for (int src = 0; src < num_faces; src++) {
    memset(vis, 0, vis_sz * sizeof(VisState));
    int qh = 0, qt = 0;
    size_t s0_idx = (size_t)src * (size_t)ds_span + (size_t)cap;
    vis[s0_idx].count = 1u;
    vis[s0_idx].lo1 = 0ULL;
    vis[s0_idx].hi1 = 0ULL;
    queue[qt++] = (QNode){ src, 0, 0, -1, -1, 0, 0ULL, 0ULL };

    while (qh < qt) {
      QNode cur = queue[qh];
      int cur_idx = qh++;
      states_visited++;
      if (cur.dist >= best_d) continue;

      for (int ei = adj_off[cur.face]; ei < adj_off[cur.face + 1]; ei++) {
        AdjEdge e = adj[ei];
        int nd = cur.dist + 1;
        int nds = cur.ds + e.dds;
        uint64_t nlo = cur.lo ^ e.lo;
        uint64_t nhi = cur.hi ^ e.hi;
        /* Physical circuit cycle index s for this fault instance:
         * Forward edge u->v leaves (u, s + ds_base) = (u, cur.ds) => s = cur.ds - ds_base.
         * Reverse edge v->u leaves (v, s + ds_base + ds) = (v, cur.ds) => s = cur.ds - (ds_base + ds). */
        int cyc_rel = e.is_fwd ? (cur.ds - faults[e.fi].ds_base)
                               : (cur.ds - (faults[e.fi].ds_base + faults[e.fi].ds));

        if (e.to == src && nds == 0) {
          if ((nlo != 0ULL || nhi != 0ULL) && nd < best_d) {
            best_d = nd;
            best_lo = nlo;
            best_hi = nhi;
            best_fi[nd - 1] = e.fi;
            best_cyc[nd - 1] = cyc_rel;
            int back = cur_idx;
            for (int step = nd - 2; step >= 0; step--) {
              best_fi[step] = queue[back].fi;
              best_cyc[step] = queue[back].cyc_off;
              back = queue[back].parent_q;
            }
          }
          continue;
        }
        int abs_nds = nds < 0 ? -nds : nds;
        if (nd >= best_d || abs_nds > best_d - nd || abs_nds > cap) continue;

        size_t v_idx = (size_t)e.to * (size_t)ds_span + (size_t)(nds + cap);
        if (vis[v_idx].count == 0u) {
          vis[v_idx].count = 1u;
          vis[v_idx].lo1 = nlo;
          vis[v_idx].hi1 = nhi;
          if (qt >= MAX_QSTATES) die("BFS queue overflow");
          queue[qt++] = (QNode){ e.to, nds, nd, cur_idx, e.fi, cyc_rel, nlo, nhi };
        } else if (vis[v_idx].count == 1u && (vis[v_idx].lo1 != nlo || vis[v_idx].hi1 != nhi)) {
          vis[v_idx].count = 2u;
          if (qt >= MAX_QSTATES) die("BFS queue overflow");
          queue[qt++] = (QNode){ e.to, nds, nd, cur_idx, e.fi, cyc_rel, nlo, nhi };
        }
      }
    }
  }

  if (best_d > cap) die("no nontrivial spacetime fault cycle found within cap");

  /* Independent in-C verification of the reconstructed minimum-weight witness */
  uint64_t chk_lo = 0ULL, chk_hi = 0ULL;
  int min_c = INT_MAX, max_c = INT_MIN;
  for (int i = 0; i < best_d; i++) {
    int fi = best_fi[i];
    int c1 = best_cyc[i] + faults[fi].ds_base;
    int c2 = best_cyc[i] + faults[fi].ds_base + faults[fi].ds;
    if (c1 < min_c) min_c = c1;
    if (c2 < min_c) min_c = c2;
    if (c1 > max_c) max_c = c1;
    if (c2 > max_c) max_c = c2;
    for (int j = i + 1; j < best_d; j++) {
      if (best_fi[i] == best_fi[j] && best_cyc[i] == best_cyc[j]) {
        die("witness contains duplicate fault instance");
      }
    }
    chk_lo ^= faults[fi].lo;
    chk_hi ^= faults[fi].hi;
  }
  if (chk_lo != best_lo || chk_hi != best_hi || (chk_lo == 0ULL && chk_hi == 0ULL)) {
    die("witness logical mask verification failed");
  }
  int span_c = max_c - min_c + 1;
  uint8_t *det_par = xcalloc((size_t)num_faces * (size_t)span_c, sizeof(uint8_t));
  for (int i = 0; i < best_d; i++) {
    int fi = best_fi[i];
    int u = faults[fi].u, v = faults[fi].v;
    int c1 = best_cyc[i] + faults[fi].ds_base - min_c;
    int c2 = best_cyc[i] + faults[fi].ds_base + faults[fi].ds - min_c;
    det_par[(size_t)u * (size_t)span_c + (size_t)c1] ^= 1u;
    det_par[(size_t)v * (size_t)span_c + (size_t)c2] ^= 1u;
  }
  for (size_t i = 0; i < (size_t)num_faces * (size_t)span_c; i++) {
    if (det_par[i] != 0u) die("witness triggered nonzero detector in C self-check");
  }
  free(det_par);

  int64_t elapsed_ms = now_ms() - t_start;
  if (elapsed_ms < 0) elapsed_ms = 0;

  char hex_buf[40];
  if (best_hi != 0ULL) {
    snprintf(hex_buf, sizeof(hex_buf), "%" PRIx64 "%016" PRIx64, best_hi, best_lo);
  } else {
    snprintf(hex_buf, sizeof(hex_buf), "%" PRIx64, best_lo);
  }

  printf("{\n");
  printf("  \"engine\": \"certify_hyperbolic_floquet_spacetime\",\n");
  printf("  \"num_faces\": %d,\n", num_faces);
  printf("  \"num_faults\": %d,\n", num_faults);
  printf("  \"k\": %d,\n", k);
  printf("  \"upper_cap\": %d,\n", cap);
  printf("  \"exact_d_spacetime\": %d,\n", best_d);
  printf("  \"complete\": true,\n");
  printf("  \"states_visited\": %" PRIu64 ",\n", states_visited);
  printf("  \"elapsed_ms\": %" PRId64 ",\n", elapsed_ms);
  printf("  \"witness_verified_in_c\": true,\n");
  printf("  \"logical_flip_mask_hex\": \"%s\",\n", hex_buf);
  printf("  \"witness_fault_instances\": [\n");
  for (int i = 0; i < best_d; i++) {
    printf("    {\"fault_idx\": %d, \"cycle_offset\": %d}%s\n",
           best_fi[i], best_cyc[i], (i + 1 < best_d) ? "," : "");
  }
  printf("  ],\n");
  printf("  \"input_sha256\": \"%s\"\n", input_sha);
  printf("}\n");

  if (fflush(stdout) != 0 || ferror(stdout)) die("stdout write error");

  free(vis);
  free(queue);
  free(adj_off);
  free(adj);
  free(faults);
  return 0;
}
