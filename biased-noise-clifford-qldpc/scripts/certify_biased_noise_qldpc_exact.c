/*
 * certify_biased_noise_qldpc_exact.c -- Hardened ISO C11 + UBSan exact minimum-distance prover
 * for Biased-Noise Clifford-Deformed qLDPC codes: --mode css (branch-and-bound), --mode enum (exact 2^dim_ker Gray-code quotient), and --mode pauli (exact non-CSS meet-in-the-middle).
 *
 * Algorithm:
 *   Parallel indecomposable-cluster branch-and-bound with CSR cache-compact adjacency,
 *   verified automorphism orbit reduction (sym_mode=1) or full unreduced root sweep
 *   (sym_mode=0), exact XOR unit propagation, stabilizer-majority weight-minimality
 *   pruning, timestamped disjoint-check packing lower bound, exact GF(2) all-ones
 *   parity check, exact rem==1 leaf closure, independent from-scratch witness
 *   verification, embedded FIPS 180-4 SHA-256 of the input file, strict pthread
 *   return-code checks, and strict stdout fflush/ferror checks (/dev/full safe).
 *   Zero floating-point arithmetic anywhere.
 *
 * Compile:
 *   cc -std=c11 -pedantic-errors -O3 -Wall -Wextra -Werror -DNDEBUG \
 *      -fsanitize=undefined -fno-sanitize-recover=all -pthread \
 *      -o certify_biased_noise_qldpc_exact scripts/certify_biased_noise_qldpc_exact.c
 *
 * Usage:
 *   certify_biased_noise_qldpc_exact --input FILE --maxw W [--threads T] [--split-depth D]
 *                        [--sym-mode 0|1] [--side both|Z|X]
 */
#define _POSIX_C_SOURCE 200809L
#include <errno.h>
#include <inttypes.h>
#include <limits.h>
#include <pthread.h>
#include <stdatomic.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define MAXN 1024
#define MAXM 1024
#define MAXW 16       /* 16 * 64 = 1024 bits */
#define MAXRW 256
#define MAXCW 64
#define MAXGENS 16
#define MAXWT 64
#define MAXSTAB 65536
#define MAXSTABW 24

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

static inline int ctz64(uint64_t x) {
  int n = 0;
  if ((x & 0xFFFFFFFFULL) == 0ULL) { n += 32; x >>= 32; }
  if ((x & 0x0000FFFFULL) == 0ULL) { n += 16; x >>= 16; }
  if ((x & 0x000000FFULL) == 0ULL) { n += 8;  x >>= 8;  }
  if ((x & 0x0000000FULL) == 0ULL) { n += 4;  x >>= 4;  }
  if ((x & 0x00000003ULL) == 0ULL) { n += 2;  x >>= 2;  }
  if ((x & 0x00000001ULL) == 0ULL) { n += 1; }
  return n;
}

static inline int popcnt64(uint64_t x) {
  x = x - ((x >> 1) & 0x5555555555555555ULL);
  x = (x & 0x3333333333333333ULL) + ((x >> 2) & 0x3333333333333333ULL);
  x = (x + (x >> 4)) & 0x0F0F0F0F0F0F0F0FULL;
  return (int)((x * 0x0101010101010101ULL) >> 56);
}

static long long parse_ll_checked(const char *s, const char *name) {
  if (!s || !*s) die(name);
  errno = 0;
  char *end = NULL;
  long long v = strtoll(s, &end, 10);
  if (errno == ERANGE || end == s || *end != '\0') die(name);
  return v;
}

static int parse_int_checked(const char *s, const char *name) {
  long long v = parse_ll_checked(s, name);
  if (v < INT_MIN || v > INT_MAX) die(name);
  return (int)v;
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
      if (cap > (size_t)64u * 1024u * 1024u) {
        free(buf);
        fclose(f);
        die("input file too large");
      }
      cap *= 2u;
      uint8_t *nb = realloc(buf, cap);
      if (!nb) {
        free(buf);
        fclose(f);
        die("out of memory");
      }
      buf = nb;
    }
    size_t got = fread(buf + len, 1u, cap - len, f);
    len += got;
    if (got == 0u) {
      if (ferror(f)) {
        free(buf);
        fclose(f);
        die("read error");
      }
      break;
    }
  }
  if (fclose(f) != 0) {
    free(buf);
    die("fclose failed");
  }
  *out_len = len;
  return buf;
}

/* ==================== CSS Code Representation & Verification ==================== */
typedef struct {
  int n, mx, mz, ngens, W;
  int hx_len[MAXM], hx[MAXM][MAXRW];
  int hz_len[MAXM], hz[MAXM][MAXRW];
  uint64_t hx_bits[MAXM][MAXW], hz_bits[MAXM][MAXW];
  int gens[MAXGENS][MAXN];
  int max_rw_x, max_rw_z;
  int rank_x, rank_z, k;
  int num_orbits;
  int orbit_id[MAXN];
  int orbit_root[MAXN];
} RawCSS;

typedef struct {
  int n, nc, W, max_cwt, even_only;
  int *cq_off, *cq_idx;
  int *qc_off, *qc_idx;
  int nb;
  uint64_t bas[MAXM][MAXW];
  int piv[MAXM];
  int ns;
  int *sq_off, *sq_idx;
  uint8_t *sthr;
  int *qs_off, *qs_idx;
} Sector;

static void free_sector(Sector *sec) {
  free(sec->cq_off); free(sec->cq_idx);
  free(sec->qc_off); free(sec->qc_idx);
  free(sec->sq_off); free(sec->sq_idx);
  free(sec->sthr);
  free(sec->qs_off); free(sec->qs_idx);
  memset(sec, 0, sizeof(*sec));
}

static int cmp_bits_w = 0;
static int cmp_row_bits(const void *a, const void *b) {
  const uint64_t *pa = (const uint64_t *)a;
  const uint64_t *pb = (const uint64_t *)b;
  for (int w = 0; w < cmp_bits_w; w++) {
    if (pa[w] < pb[w]) return -1;
    if (pa[w] > pb[w]) return 1;
  }
  return 0;
}

static int ech_insert(int W, int *nb, uint64_t bas[][MAXW], int *piv, const uint64_t *in_v) {
  uint64_t v[MAXW];
  memcpy(v, in_v, sizeof(uint64_t) * (size_t)W);
  for (int i = 0; i < *nb; i++) {
    int p = piv[i];
    if ((v[p >> 6] >> (p & 63)) & 1ULL) {
      for (int w = 0; w < W; w++) v[w] ^= bas[i][w];
    }
  }
  for (int w = 0; w < W; w++) {
    if (v[w]) {
      int p = w * 64 + ctz64(v[w]);
      memcpy(bas[*nb], v, sizeof(uint64_t) * (size_t)W);
      piv[*nb] = p;
      (*nb)++;
      return 1;
    }
  }
  return 0;
}

static int verify_perm_preserves_rowspace(int n, int m, int W, uint64_t orig[][MAXW], const int *perm) {
  static uint64_t bas[MAXM][MAXW];
  static int piv[MAXM];
  int nb = 0;
  for (int r = 0; r < m; r++) ech_insert(W, &nb, bas, piv, orig[r]);
  for (int r = 0; r < m; r++) {
    uint64_t v[MAXW];
    memset(v, 0, sizeof(uint64_t) * (size_t)W);
    for (int q = 0; q < n; q++) {
      if ((orig[r][q >> 6] >> (q & 63)) & 1ULL) {
        int pq = perm[q];
        v[pq >> 6] |= 1ULL << (pq & 63);
      }
    }
    for (int i = 0; i < nb; i++) {
      int p = piv[i];
      if ((v[p >> 6] >> (p & 63)) & 1ULL) {
        for (int w = 0; w < W; w++) v[w] ^= bas[i][w];
      }
    }
    for (int w = 0; w < W; w++) {
      if (v[w] != 0ULL) return 0;
    }
  }
  return 1;
}

static int verify_perm_preserves_rows(int n, int m, int W, uint64_t orig[][MAXW], const int *perm) {
  static uint64_t a[MAXM][MAXW], b[MAXM][MAXW];
  for (int r = 0; r < m; r++) {
    memcpy(a[r], orig[r], sizeof(uint64_t) * (size_t)W);
    memset(b[r], 0, sizeof(uint64_t) * (size_t)W);
    for (int q = 0; q < n; q++) {
      if ((orig[r][q >> 6] >> (q & 63)) & 1ULL) {
        int pq = perm[q];
        b[r][pq >> 6] |= 1ULL << (pq & 63);
      }
    }
  }
  cmp_bits_w = W;
  qsort(a, (size_t)m, sizeof(a[0]), cmp_row_bits);
  qsort(b, (size_t)m, sizeof(b[0]), cmp_row_bits);
  for (int r = 0; r < m; r++) {
    if (memcmp(a[r], b[r], sizeof(uint64_t) * (size_t)W) != 0) return 0;
  }
  return 1;
}

static int read_file_int_checked(FILE *f, const char *name) {
  char tok[64];
  if (fscanf(f, "%63s", tok) != 1) die(name);
  if (strlen(tok) >= 63u) die(name);
  return parse_int_checked(tok, name);
}

static void parse_and_verify_css(const uint8_t *buf, size_t len, RawCSS *css) {
  memset(css, 0, sizeof(*css));
  if (len == 0u) die("empty input file");
  if (memchr(buf, '\0', len) != NULL) die("NUL byte in input file");
  FILE *f = fmemopen((void *)buf, len, "r");
  if (!f) die("fmemopen failed");
  css->n = read_file_int_checked(f, "bad CSS header n");
  css->mx = read_file_int_checked(f, "bad CSS header m_X");
  css->mz = read_file_int_checked(f, "bad CSS header m_Z");
  css->ngens = read_file_int_checked(f, "bad CSS header ngens");
  if (css->n < 1 || css->n > MAXN) die("n out of range");
  if (css->mx < 1 || css->mx > MAXM || css->mz < 1 || css->mz > MAXM) die("m_X or m_Z out of range");
  if (css->ngens < 0 || css->ngens > MAXGENS) die("ngens out of range");
  css->W = (css->n + 63) / 64;

  for (int r = 0; r < css->mx; r++) {
    int rw = read_file_int_checked(f, "bad H_X row weight");
    if (rw < 1 || rw > MAXRW) die("bad H_X row weight");
    css->hx_len[r] = rw;
    if (rw > css->max_rw_x) css->max_rw_x = rw;
    for (int j = 0; j < rw; j++) {
      int q = read_file_int_checked(f, "bad H_X qubit index");
      if (q < 0 || q >= css->n) die("bad H_X qubit index");
      if ((css->hx_bits[r][q >> 6] >> (q & 63)) & 1ULL) die("duplicate qubit in H_X row");
      css->hx[r][j] = q;
      css->hx_bits[r][q >> 6] |= 1ULL << (q & 63);
    }
  }
  for (int r = 0; r < css->mz; r++) {
    int rw = read_file_int_checked(f, "bad H_Z row weight");
    if (rw < 1 || rw > MAXRW) die("bad H_Z row weight");
    css->hz_len[r] = rw;
    if (rw > css->max_rw_z) css->max_rw_z = rw;
    for (int j = 0; j < rw; j++) {
      int q = read_file_int_checked(f, "bad H_Z qubit index");
      if (q < 0 || q >= css->n) die("bad H_Z qubit index");
      if ((css->hz_bits[r][q >> 6] >> (q & 63)) & 1ULL) die("duplicate qubit in H_Z row");
      css->hz[r][j] = q;
      css->hz_bits[r][q >> 6] |= 1ULL << (q & 63);
    }
  }
  for (int g = 0; g < css->ngens; g++) {
    uint8_t seen[MAXN] = {0};
    for (int q = 0; q < css->n; q++) {
      int pq = read_file_int_checked(f, "bad automorphism entry");
      if (pq < 0 || pq >= css->n) die("bad automorphism entry");
      if (seen[pq]) die("automorphism generator is not a bijection");
      seen[pq] = 1;
      css->gens[g][q] = pq;
    }
  }
  char extra[2];
  if (fscanf(f, "%1s", extra) == 1) die("trailing tokens in input file");
  if (fclose(f) != 0) die("fclose fmemopen failed");

  for (int rx = 0; rx < css->mx; rx++) {
    for (int rz = 0; rz < css->mz; rz++) {
      int par = 0;
      for (int w = 0; w < css->W; w++) par ^= popcnt64(css->hx_bits[rx][w] & css->hz_bits[rz][w]) & 1;
      if (par) die("H_X and H_Z do not commute mod 2");
    }
  }

  static uint64_t bas[MAXM][MAXW];
  static int piv[MAXM];
  int nb = 0;
  for (int r = 0; r < css->mx; r++) ech_insert(css->W, &nb, bas, piv, css->hx_bits[r]);
  css->rank_x = nb;
  nb = 0;
  for (int r = 0; r < css->mz; r++) ech_insert(css->W, &nb, bas, piv, css->hz_bits[r]);
  css->rank_z = nb;
  css->k = css->n - css->rank_x - css->rank_z;
  if (css->k <= 0) die("CSS code has k <= 0");

  for (int g = 0; g < css->ngens; g++) {
    if (!verify_perm_preserves_rows(css->n, css->mx, css->W, css->hx_bits, css->gens[g]) &&
        !verify_perm_preserves_rowspace(css->n, css->mx, css->W, css->hx_bits, css->gens[g]))
      die("automorphism generator does not preserve H_X");
    if (!verify_perm_preserves_rows(css->n, css->mz, css->W, css->hz_bits, css->gens[g]) &&
        !verify_perm_preserves_rowspace(css->n, css->mz, css->W, css->hz_bits, css->gens[g]))
      die("automorphism generator does not preserve H_Z");
  }

  int inv_gens[MAXGENS][MAXN];
  for (int g = 0; g < css->ngens; g++) {
    for (int q = 0; q < css->n; q++) inv_gens[g][css->gens[g][q]] = q;
  }

  for (int q = 0; q < css->n; q++) css->orbit_id[q] = -1;
  int n_orb = 0;
  int queue[MAXN];
  for (int q = 0; q < css->n; q++) {
    if (css->orbit_id[q] >= 0) continue;
    css->orbit_root[n_orb] = q;
    css->orbit_id[q] = n_orb;
    int qh = 0, qt = 0;
    queue[qt++] = q;
    while (qh < qt) {
      int u = queue[qh++];
      for (int g = 0; g < css->ngens; g++) {
        int v1 = css->gens[g][u];
        if (css->orbit_id[v1] < 0) { css->orbit_id[v1] = n_orb; queue[qt++] = v1; }
        int v2 = inv_gens[g][u];
        if (css->orbit_id[v2] < 0) { css->orbit_id[v2] = n_orb; queue[qt++] = v2; }
      }
    }
    n_orb++;
  }
  css->num_orbits = n_orb;
}

static void build_sector(const RawCSS *css, char side, Sector *sec) {
  free_sector(sec);
  sec->n = css->n;
  sec->W = css->W;
  int m_chk = (side == 'Z') ? css->mx : css->mz;
  int m_oth = (side == 'Z') ? css->mz : css->mx;
  sec->nc = m_chk;

  sec->cq_off = xcalloc((size_t)m_chk + 1u, sizeof(int));
  int *qc_deg = xcalloc((size_t)css->n, sizeof(int));
  int tot_cq = 0;
  for (int r = 0; r < m_chk; r++) {
    int rw = (side == 'Z') ? css->hx_len[r] : css->hz_len[r];
    sec->cq_off[r] = tot_cq;
    tot_cq += rw;
    for (int j = 0; j < rw; j++) {
      int q = (side == 'Z') ? css->hx[r][j] : css->hz[r][j];
      qc_deg[q]++;
    }
  }
  sec->cq_off[m_chk] = tot_cq;
  sec->cq_idx = xmalloc(sizeof(int) * (size_t)tot_cq);
  sec->qc_off = xcalloc((size_t)css->n + 1u, sizeof(int));
  sec->max_cwt = 1;
  int tot_qc = 0;
  for (int q = 0; q < css->n; q++) {
    sec->qc_off[q] = tot_qc;
    if (qc_deg[q] > MAXCW) die("qubit degree exceeds MAXCW");
    if (qc_deg[q] > sec->max_cwt) sec->max_cwt = qc_deg[q];
    tot_qc += qc_deg[q];
  }
  sec->qc_off[css->n] = tot_qc;
  sec->qc_idx = xmalloc(sizeof(int) * (size_t)tot_qc);
  int *qc_cur = xcalloc((size_t)css->n, sizeof(int));
  for (int q = 0; q < css->n; q++) qc_cur[q] = sec->qc_off[q];
  for (int r = 0; r < m_chk; r++) {
    int rw = (side == 'Z') ? css->hx_len[r] : css->hz_len[r];
    for (int j = 0; j < rw; j++) {
      int q = (side == 'Z') ? css->hx[r][j] : css->hz[r][j];
      sec->cq_idx[sec->cq_off[r] + j] = q;
      sec->qc_idx[qc_cur[q]++] = r;
    }
  }
  free(qc_deg);
  free(qc_cur);

  /* Exact GF(2) all-ones parity check */
  static uint64_t chk_bas[MAXM][MAXW];
  static int chk_piv[MAXM];
  int chk_nb = 0;
  for (int r = 0; r < m_chk; r++) {
    const uint64_t *bits = (side == 'Z') ? css->hx_bits[r] : css->hz_bits[r];
    ech_insert(sec->W, &chk_nb, chk_bas, chk_piv, bits);
  }
  uint64_t all1[MAXW] = {0};
  for (int q = 0; q < css->n; q++) all1[q >> 6] |= 1ULL << (q & 63);
  for (int i = 0; i < chk_nb; i++) {
    int p = chk_piv[i];
    if ((all1[p >> 6] >> (p & 63)) & 1ULL) {
      for (int w = 0; w < sec->W; w++) all1[w] ^= chk_bas[i][w];
    }
  }
  int all1_zero = 1;
  for (int w = 0; w < sec->W; w++) {
    if (all1[w]) { all1_zero = 0; break; }
  }
  sec->even_only = all1_zero;

  /* Echelon basis of H_other */
  sec->nb = 0;
  for (int r = 0; r < m_oth; r++) {
    const uint64_t *bits = (side == 'Z') ? css->hz_bits[r] : css->hx_bits[r];
    ech_insert(sec->W, &sec->nb, sec->bas, sec->piv, bits);
  }

  /* Stabilizer-majority family S (single rows of H_other + overlapping pair sums of wt <= 12) */
  int (*tmp_sq)[MAXSTABW] = xmalloc(sizeof(int[MAXSTABW]) * (size_t)MAXSTAB);
  int *tmp_len = xcalloc((size_t)MAXSTAB, sizeof(int));
  int ns = 0;
  for (int r = 0; r < m_oth; r++) {
    int rw = (side == 'Z') ? css->hz_len[r] : css->hx_len[r];
    const int *row = (side == 'Z') ? css->hz[r] : css->hx[r];
    if (rw > 0 && rw <= MAXSTABW && ns < MAXSTAB) {
      tmp_len[ns] = rw;
      for (int j = 0; j < rw; j++) tmp_sq[ns][j] = row[j];
      ns++;
    }
  }
  int n_base = ns;
  uint8_t mark[MAXN] = {0};
  int qs_buf[MAXSTABW];
  for (int a = 0; a < n_base; a++) {
    for (int i = 0; i < tmp_len[a]; i++) mark[tmp_sq[a][i]] = 1;
    for (int b = a + 1; b < n_base; b++) {
      int ov = 0;
      for (int j = 0; j < tmp_len[b]; j++) ov += mark[tmp_sq[b][j]];
      if (ov == 0) continue;
      int wt = tmp_len[a] + tmp_len[b] - 2 * ov;
      if (wt > 0 && wt <= 12 && wt <= MAXSTABW && ns < MAXSTAB) {
        int len = 0;
        for (int i = 0; i < tmp_len[a]; i++) {
          int q = tmp_sq[a][i], in_b = 0;
          for (int j = 0; j < tmp_len[b]; j++) {
            if (tmp_sq[b][j] == q) { in_b = 1; break; }
          }
          if (!in_b) qs_buf[len++] = q;
        }
        for (int j = 0; j < tmp_len[b]; j++) {
          int q = tmp_sq[b][j];
          if (!mark[q]) qs_buf[len++] = q;
        }
        tmp_len[ns] = len;
        for (int i = 0; i < len; i++) tmp_sq[ns][i] = qs_buf[i];
        ns++;
      }
    }
    for (int i = 0; i < tmp_len[a]; i++) mark[tmp_sq[a][i]] = 0;
  }

  sec->ns = ns;
  sec->sq_off = xcalloc((size_t)ns + 1u, sizeof(int));
  sec->sthr = xmalloc((size_t)(ns ? ns : 1));
  int *qs_deg = xcalloc((size_t)css->n, sizeof(int));
  int tot_sq = 0;
  for (int s = 0; s < ns; s++) {
    sec->sq_off[s] = tot_sq;
    sec->sthr[s] = (uint8_t)(tmp_len[s] / 2);
    tot_sq += tmp_len[s];
    for (int j = 0; j < tmp_len[s]; j++) qs_deg[tmp_sq[s][j]]++;
  }
  sec->sq_off[ns] = tot_sq;
  sec->sq_idx = xmalloc(sizeof(int) * (size_t)(tot_sq ? tot_sq : 1));
  sec->qs_off = xcalloc((size_t)css->n + 1u, sizeof(int));
  int tot_qs = 0;
  for (int q = 0; q < css->n; q++) {
    sec->qs_off[q] = tot_qs;
    tot_qs += qs_deg[q];
  }
  sec->qs_off[css->n] = tot_qs;
  sec->qs_idx = xmalloc(sizeof(int) * (size_t)(tot_qs ? tot_qs : 1));
  int *qs_cur = xcalloc((size_t)css->n, sizeof(int));
  for (int q = 0; q < css->n; q++) qs_cur[q] = sec->qs_off[q];
  for (int s = 0; s < ns; s++) {
    for (int j = 0; j < tmp_len[s]; j++) {
      int q = tmp_sq[s][j];
      sec->sq_idx[sec->sq_off[s] + j] = q;
      sec->qs_idx[qs_cur[q]++] = s;
    }
  }
  free(tmp_sq);
  free(tmp_len);
  free(qs_deg);
  free(qs_cur);
}

static int is_nontrivial(const Sector *sec, const uint64_t *v) {
  uint64_t t[MAXW];
  memcpy(t, v, sizeof(uint64_t) * (size_t)sec->W);
  for (int i = 0; i < sec->nb; i++) {
    int p = sec->piv[i];
    if ((t[p >> 6] >> (p & 63)) & 1ULL) {
      for (int w = 0; w < sec->W; w++) t[w] ^= sec->bas[i][w];
    }
  }
  for (int w = 0; w < sec->W; w++) if (t[w]) return 1;
  return 0;
}

static int verify_logical_from_scratch(const Sector *sec, const int *qs, int len) {
  if (len <= 0 || len > MAXWT) return 0;
  uint64_t v[MAXW] = {0};
  uint8_t seen[MAXN] = {0};
  for (int i = 0; i < len; i++) {
    int q = qs[i];
    if (q < 0 || q >= sec->n || seen[q]) return 0;
    seen[q] = 1;
    v[q >> 6] |= 1ULL << (q & 63);
  }
  for (int r = 0; r < sec->nc; r++) {
    int par = 0;
    for (int j = sec->cq_off[r]; j < sec->cq_off[r + 1]; j++) par ^= seen[sec->cq_idx[j]];
    if (par & 1) return 0;
  }
  return is_nontrivial(sec, v);
}

/* ==================== Parallel Exact Cluster + Propagation Engine ==================== */
typedef struct {
  int np;
  int Pq[MAXWT];
  uint64_t ex_bits[MAXW];
} Task;

typedef struct {
  const Sector *sec;
  int wmax;
  int split_depth;
  uint8_t st[MAXN]; /* 0 = free, 1 = in P, 2 = excluded */
  uint8_t syn[MAXM];
  int avail[MAXM];
  uint8_t s_hit[MAXSTAB];
  int unsatList[MAXM], unsatPos[MAXM], nun;
  int Pq[MAXWT], np;
  uint64_t cvec[MAXW];
  int trail_q[MAXN * 2];
  int ntrail;
  int chk_q[MAXM * 4], chk_qh, chk_qt;
  int stab_q[MAXSTAB * 2], stab_qh, stab_qt;
  uint32_t pack_mark[MAXN], pack_gen;
  uint64_t nodes;
  int found, foundw;
  int foundQ[MAXWT];
  Task *tasks;
  size_t ntasks, captasks;
} Ctx;

static atomic_int g_found_flag;
static atomic_size_t g_next_task;
static Task *g_tasks = NULL;
static size_t *g_task_order = NULL;
static size_t g_ntasks = 0;
static const Sector *g_sec = NULL;
static int g_wmax = 0;
static uint64_t *g_task_nodes = NULL;
static uint8_t *g_task_done = NULL;
static pthread_mutex_t g_win_mtx = PTHREAD_MUTEX_INITIALIZER;
static atomic_size_t g_workers_completed = 0;
static int g_win_w = 0;
static int g_win_q[MAXWT];

static inline void ctx_flip(Ctx *c, int ch) {
  c->syn[ch] ^= 1u;
  if (c->syn[ch]) {
    c->unsatPos[ch] = c->nun;
    c->unsatList[c->nun++] = ch;
  } else {
    int p = c->unsatPos[ch];
    int last = c->unsatList[--c->nun];
    c->unsatList[p] = last;
    c->unsatPos[last] = p;
  }
}

static inline void raw_addq(Ctx *c, int q) {
  c->st[q] = 1;
  c->Pq[c->np++] = q;
  c->cvec[q >> 6] ^= 1ULL << (q & 63);
  const Sector *s = c->sec;
  for (int t = s->qc_off[q]; t < s->qc_off[q + 1]; t++) {
    int ch = s->qc_idx[t];
    c->avail[ch]--;
    ctx_flip(c, ch);
  }
  for (int t = s->qs_off[q]; t < s->qs_off[q + 1]; t++) c->s_hit[s->qs_idx[t]]++;
}

static inline void raw_remq(Ctx *c, int q) {
  c->st[q] = 0;
  c->np--;
  c->cvec[q >> 6] ^= 1ULL << (q & 63);
  const Sector *s = c->sec;
  for (int t = s->qc_off[q]; t < s->qc_off[q + 1]; t++) {
    int ch = s->qc_idx[t];
    c->avail[ch]++;
    ctx_flip(c, ch);
  }
  for (int t = s->qs_off[q]; t < s->qs_off[q + 1]; t++) c->s_hit[s->qs_idx[t]]--;
}

static inline void raw_ex_set(Ctx *c, int q) {
  c->st[q] = 2;
  const Sector *s = c->sec;
  for (int t = s->qc_off[q]; t < s->qc_off[q + 1]; t++) c->avail[s->qc_idx[t]]--;
}

static inline void raw_ex_clear(Ctx *c, int q) {
  c->st[q] = 0;
  const Sector *s = c->sec;
  for (int t = s->qc_off[q]; t < s->qc_off[q + 1]; t++) c->avail[s->qc_idx[t]]++;
}

static int packing_ok(Ctx *c, int rem) {
  const Sector *s = c->sec;
  uint32_t gen = ++c->pack_gen;
  if (gen == 0u) {
    memset(c->pack_mark, 0, sizeof(uint32_t) * (size_t)s->n);
    gen = c->pack_gen = 1u;
  }
  int pack = 0;
  int nun = c->nun;
  for (int i = 0; i < nun; i++) {
    int ch = c->unsatList[i];
    int beg = s->cq_off[ch], end = s->cq_off[ch + 1];
    int ok = 1;
    for (int j = beg; j < end; j++) {
      int q = s->cq_idx[j];
      if (c->st[q] == 0 && c->pack_mark[q] == gen) { ok = 0; break; }
    }
    if (ok) {
      if (++pack > rem) return 0;
      for (int j = beg; j < end; j++) {
        int q = s->cq_idx[j];
        if (c->st[q] == 0) c->pack_mark[q] = gen;
      }
    }
  }
  return 1;
}

static int assign_addq(Ctx *c, int q) {
  uint8_t cur = c->st[q];
  if (cur == 1) return 1;
  if (cur == 2 || c->np >= c->wmax) return 0;
  c->trail_q[c->ntrail++] = q;
  c->st[q] = 1;
  c->Pq[c->np++] = q;
  c->cvec[q >> 6] ^= 1ULL << (q & 63);
  const Sector *s = c->sec;
  int bad = 0;
  for (int t = s->qc_off[q]; t < s->qc_off[q + 1]; t++) {
    int ch = s->qc_idx[t];
    int av = --c->avail[ch];
    ctx_flip(c, ch);
    if (av == 0 && c->syn[ch]) bad = 1;
    else if (av == 1 && c->chk_qt < MAXM * 4) c->chk_q[c->chk_qt++] = ch;
  }
  for (int t = s->qs_off[q]; t < s->qs_off[q + 1]; t++) {
    int sr = s->qs_idx[t];
    uint8_t hit = ++c->s_hit[sr];
    uint8_t thr = s->sthr[sr];
    if (hit > thr) bad = 1;
    else if (hit == thr && c->stab_qt < MAXSTAB * 2) c->stab_q[c->stab_qt++] = sr;
  }
  return !bad;
}

static int assign_ex(Ctx *c, int q) {
  uint8_t cur = c->st[q];
  if (cur == 2) return 1;
  if (cur == 1) return 0;
  c->trail_q[c->ntrail++] = q;
  c->st[q] = 2;
  const Sector *s = c->sec;
  int bad = 0;
  for (int t = s->qc_off[q]; t < s->qc_off[q + 1]; t++) {
    int ch = s->qc_idx[t];
    int av = --c->avail[ch];
    if (av == 0 && c->syn[ch]) bad = 1;
    else if (av == 1 && c->chk_qt < MAXM * 4) c->chk_q[c->chk_qt++] = ch;
  }
  return !bad;
}

static int propagate(Ctx *c) {
  const Sector *s = c->sec;
  while (c->chk_qh < c->chk_qt || c->stab_qh < c->stab_qt) {
    while (c->chk_qh < c->chk_qt) {
      int ch = c->chk_q[c->chk_qh++];
      int av = c->avail[ch];
      if (av == 0) {
        if (c->syn[ch]) return 0;
        continue;
      }
      if (av == 1) {
        int u = -1;
        for (int j = s->cq_off[ch]; j < s->cq_off[ch + 1]; j++) {
          int q = s->cq_idx[j];
          if (c->st[q] == 0) { u = q; break; }
        }
        if (u < 0) continue;
        if (c->syn[ch]) {
          if (!assign_addq(c, u)) return 0;
        } else {
          if (!assign_ex(c, u)) return 0;
        }
      }
    }
    while (c->stab_qh < c->stab_qt) {
      int sr = c->stab_q[c->stab_qh++];
      uint8_t hit = c->s_hit[sr], thr = s->sthr[sr];
      if (hit > thr) return 0;
      if (hit == thr) {
        for (int j = s->sq_off[sr]; j < s->sq_off[sr + 1]; j++) {
          int u = s->sq_idx[j];
          if (c->st[u] == 0) {
            if (!assign_ex(c, u)) return 0;
          }
        }
      }
    }
  }
  return 1;
}

static inline void undo_to(Ctx *c, int mark) {
  while (c->ntrail > mark) {
    int q = c->trail_q[--c->ntrail];
    if (c->st[q] == 1) raw_remq(c, q);
    else raw_ex_clear(c, q);
  }
}

static void ctx_reset(Ctx *c) {
  const Sector *s = c->sec;
  memset(c->st, 0, (size_t)s->n);
  memset(c->syn, 0, (size_t)s->nc);
  memset(c->s_hit, 0, (size_t)s->ns);
  for (int ch = 0; ch < s->nc; ch++) c->avail[ch] = s->cq_off[ch + 1] - s->cq_off[ch];
  c->nun = 0;
  c->np = 0;
  c->ntrail = 0;
  c->chk_qh = c->chk_qt = 0;
  c->stab_qh = c->stab_qt = 0;
  memset(c->cvec, 0, sizeof(uint64_t) * (size_t)s->W);
}

static void ctx_push_task(Ctx *c) {
  if (c->ntasks == c->captasks) {
    size_t nc = c->captasks ? c->captasks * 2u : 1024u;
    Task *nt = realloc(c->tasks, nc * sizeof(Task));
    if (!nt) die("out of memory allocating tasks");
    c->tasks = nt;
    c->captasks = nc;
  }
  Task *t = &c->tasks[c->ntasks++];
  t->np = c->np;
  for (int i = 0; i < c->np; i++) t->Pq[i] = c->Pq[i];
  memset(t->ex_bits, 0, sizeof(uint64_t) * (size_t)c->sec->W);
  for (int q = 0; q < c->sec->n; q++) {
    if (c->st[q] == 2) t->ex_bits[q >> 6] |= 1ULL << (q & 63);
  }
}

static void dfs(Ctx *c) {
  if (c->found) return;
  if (c->split_depth == 0 && (c->nodes & 4095ULL) == 0ULL &&
      atomic_load_explicit(&g_found_flag, memory_order_relaxed)) {
    return;
  }
  c->nodes++;
  if (c->nun == 0) {
    if (is_nontrivial(c->sec, c->cvec)) {
      c->found = 1;
      c->foundw = c->np;
      memcpy(c->foundQ, c->Pq, sizeof(int) * (size_t)c->np);
      if (c->split_depth == 0) {
        if (pthread_mutex_lock(&g_win_mtx) != 0) die("pthread_mutex_lock failed");
        if (!atomic_load(&g_found_flag)) {
          g_win_w = c->np;
          memcpy(g_win_q, c->Pq, sizeof(int) * (size_t)c->np);
          atomic_store(&g_found_flag, 1);
        }
        if (pthread_mutex_unlock(&g_win_mtx) != 0) die("pthread_mutex_unlock failed");
      }
    }
    return;
  }
  int rem = c->wmax - c->np;
  int rem_lb = (c->nun + c->sec->max_cwt - 1) / c->sec->max_cwt;
  if (rem_lb > rem) return;
  if (c->nun > rem && !packing_ok(c, rem)) return;
  if (c->split_depth > 0 && c->np >= c->split_depth) {
    ctx_push_task(c);
    return;
  }

  if (rem == 1) {
    const Sector *s = c->sec;
    int bc = c->unsatList[0], bcnt = c->avail[bc];
    for (int i = 1; i < c->nun; i++) {
      int ch = c->unsatList[i];
      int av = c->avail[ch];
      if (av < bcnt) {
        bcnt = av;
        bc = ch;
        if (av <= 1) break;
      }
    }
    if (bcnt == 0) return;
    for (int j = s->cq_off[bc]; j < s->cq_off[bc + 1]; j++) {
      int q = s->cq_idx[j];
      if (c->st[q] != 0) continue;
      int beg = s->qc_off[q], end = s->qc_off[q + 1];
      if (end - beg != c->nun) continue;
      int ok = 1;
      for (int t = beg; t < end; t++) {
        if (!c->syn[s->qc_idx[t]]) { ok = 0; break; }
      }
      if (!ok) continue;
      uint64_t v[MAXW];
      memcpy(v, c->cvec, sizeof(uint64_t) * (size_t)s->W);
      v[q >> 6] ^= 1ULL << (q & 63);
      if (is_nontrivial(s, v)) {
        c->found = 1;
        c->foundw = c->np + 1;
        memcpy(c->foundQ, c->Pq, sizeof(int) * (size_t)c->np);
        c->foundQ[c->np] = q;
        if (c->split_depth == 0) {
          if (pthread_mutex_lock(&g_win_mtx) != 0) die("pthread_mutex_lock failed");
          if (!atomic_load(&g_found_flag)) {
            g_win_w = c->foundw;
            memcpy(g_win_q, c->foundQ, sizeof(int) * (size_t)c->foundw);
            atomic_store(&g_found_flag, 1);
          }
          if (pthread_mutex_unlock(&g_win_mtx) != 0) die("pthread_mutex_unlock failed");
        }
        return;
      }
    }
    return;
  }

  const Sector *s = c->sec;
  int bc = -1, bcnt = INT_MAX;
  for (int i = 0; i < c->nun; i++) {
    int ch = c->unsatList[i];
    int av = c->avail[ch];
    if (av < bcnt) {
      bcnt = av;
      bc = ch;
      if (av <= 1) break;
    }
  }
  if (bcnt == 0) return;

  int cands[MAXRW], nc = 0;
  for (int j = s->cq_off[bc]; j < s->cq_off[bc + 1]; j++) {
    int q = s->cq_idx[j];
    if (c->st[q] == 0) cands[nc++] = q;
  }

  int outer_mark = c->ntrail;
  for (int j = 0; j < nc; j++) {
    int q = cands[j];
    uint8_t sq = c->st[q];
    if (sq == 2) continue;
    if (sq == 1) {
      dfs(c);
      break;
    }
    int mark = c->ntrail;
    c->chk_qh = c->chk_qt = 0;
    c->stab_qh = c->stab_qt = 0;
    if (assign_addq(c, q) && propagate(c)) {
      dfs(c);
    }
    undo_to(c, mark);
    if (c->found) break;
    if (c->split_depth == 0 && atomic_load_explicit(&g_found_flag, memory_order_relaxed)) break;
    if (j + 1 < nc) {
      c->chk_qh = c->chk_qt = 0;
      c->stab_qh = c->stab_qt = 0;
      if (!assign_ex(c, q) || !propagate(c)) break;
    }
  }
  undo_to(c, outer_mark);
}

static void *worker_fn(void *arg) {
  (void)arg;
  Ctx *c = xcalloc(1u, sizeof(Ctx));
  c->sec = g_sec;
  c->wmax = g_wmax;
  c->split_depth = 0;
  for (;;) {
    if (atomic_load_explicit(&g_found_flag, memory_order_relaxed)) break;
    size_t slot = atomic_fetch_add(&g_next_task, 1u);
    if (slot >= g_ntasks) break;
    size_t idx = g_task_order[slot];
    const Task *t = &g_tasks[idx];
    ctx_reset(c);
    for (int w = 0; w < c->sec->W; w++) {
      uint64_t m = t->ex_bits[w];
      while (m) {
        int bit = ctz64(m);
        raw_ex_set(c, (w << 6) | bit);
        m &= m - 1ULL;
      }
    }
    for (int i = 0; i < t->np; i++) raw_addq(c, t->Pq[i]);
    c->nodes = 0;
    c->found = 0;
    dfs(c);
    g_task_nodes[idx] = c->nodes;
    if (!atomic_load_explicit(&g_found_flag, memory_order_relaxed)) g_task_done[idx] = 1;
  }
  free(c);
  atomic_fetch_add(&g_workers_completed, 1u);
  return NULL;
}

typedef struct {
  int w;
  size_t tasks, tasks_done;
  uint64_t nodes;
  int found;
  int64_t elapsed_ms;
} LevelLog;

typedef struct {
  char side;
  int exact_d;
  int proven_lb;
  int complete;
  int witness_len;
  int witness[MAXWT];
  int nlevels;
  LevelLog levels[MAXWT + 1];
  uint64_t total_nodes;
  int64_t total_ms;
} SectorResult;

static int cmp_int_asc(const void *a, const void *b) {
  int ia = *(const int *)a;
  int ib = *(const int *)b;
  return (ia > ib) - (ia < ib);
}

static void solve_sector(const RawCSS *css, const Sector *sec, char side,
                         int maxw, int threads, int split_depth, int sym_mode,
                         SectorResult *res) {
  memset(res, 0, sizeof(*res));
  res->side = side;
  res->proven_lb = 1;
  int64_t t_all0 = now_ms();

  int nroots = sym_mode ? css->num_orbits : css->n;
  int roots[MAXN];
  for (int i = 0; i < nroots; i++) roots[i] = sym_mode ? css->orbit_root[i] : i;

  /* Sort roots by descending check-degree (tie-break ascending qubit index) */
  for (int i = 0; i < nroots; i++) {
    int best = i;
    int bdeg = sec->qc_off[roots[i] + 1] - sec->qc_off[roots[i]];
    for (int j = i + 1; j < nroots; j++) {
      int deg = sec->qc_off[roots[j] + 1] - sec->qc_off[roots[j]];
      if (deg > bdeg || (deg == bdeg && roots[j] < roots[best])) {
        bdeg = deg;
        best = j;
      }
    }
    if (best != i) {
      int tmp = roots[i];
      roots[i] = roots[best];
      roots[best] = tmp;
    }
  }

  Ctx *root = xcalloc(1u, sizeof(Ctx));
  root->sec = sec;

  for (int w = 1; w <= maxw; w++) {
    int64_t tw0 = now_ms();
    int found = 0;
    int win_w = 0;
    int win_q[MAXWT];
    uint64_t level_nodes = 0;
    size_t tasks = 0, tasks_done = 0;

    if (sec->even_only && (w & 1)) {
      /* All-ones vector lies in rowspace(H_chk), so odd-weight codewords are impossible. */
      level_nodes = 1;
    } else {
      int use_split = (threads > 1 && split_depth > 1 && w > split_depth + 1);
      root->wmax = w;
      root->split_depth = use_split ? split_depth : 0;
      root->ntasks = 0;
      root->nodes = 0;
      root->found = 0;
      atomic_store(&g_found_flag, 0);

      for (int ri = 0; ri < nroots && !root->found; ri++) {
        ctx_reset(root);
        int bad = 0;
        for (int pj = 0; pj < ri; pj++) {
          int prev_root = roots[pj];
          if (sym_mode) {
            int oid = css->orbit_id[prev_root];
            for (int q = 0; q < css->n; q++) {
              if (css->orbit_id[q] == oid) {
                if (!assign_ex(root, q)) { bad = 1; break; }
              }
            }
          } else {
            if (!assign_ex(root, prev_root)) { bad = 1; }
          }
          if (bad) break;
        }
        if (bad) continue;
        root->chk_qh = root->chk_qt = 0;
        root->stab_qh = root->stab_qt = 0;
        if (!propagate(root)) continue;
        if (!assign_addq(root, roots[ri]) || !propagate(root)) continue;
        dfs(root);
      }
      level_nodes += root->nodes;

      if (root->found) {
        found = 1;
        win_w = root->foundw;
        memcpy(win_q, root->foundQ, sizeof(int) * (size_t)win_w);
      } else if (use_split && root->ntasks > 0u) {
        tasks = root->ntasks;
        g_tasks = root->tasks;
        g_ntasks = tasks;
        g_sec = sec;
        g_wmax = w;

        size_t pow2 = 1u;
        int bits = 0;
        while (pow2 < tasks) { pow2 <<= 1; bits++; }
        g_task_order = xmalloc(tasks * sizeof(size_t));
        size_t pos = 0u;
        for (size_t i = 0u; i < pow2; i++) {
          size_t rev = 0u, x = i;
          for (int b = 0; b < bits; b++) { rev = (rev << 1) | (x & 1u); x >>= 1; }
          if (rev < tasks) g_task_order[pos++] = rev;
        }
        if (pos != tasks) die("task order bijection failure");
        g_task_nodes = xcalloc(tasks, sizeof(uint64_t));
        g_task_done = xcalloc(tasks, sizeof(uint8_t));
        atomic_store(&g_found_flag, 0);
        atomic_store(&g_next_task, 0u);
        g_win_w = 0;
        atomic_store(&g_workers_completed, 0u);

        int nt = threads;
        if ((size_t)nt > tasks) nt = (int)tasks;
        pthread_t *tids = xcalloc((size_t)nt, sizeof(pthread_t));
        for (int i = 0; i < nt; i++) {
          if (pthread_create(&tids[i], NULL, worker_fn, NULL) != 0) die("pthread_create failed");
        }
        for (int i = 0; i < nt; i++) {
          if (pthread_join(tids[i], NULL) != 0) die("pthread_join failed");
        }
        free(tids);
        if (atomic_load(&g_workers_completed) != (size_t)nt) die("worker completion accounting mismatch");

        tasks_done = 0u;
        for (size_t i = 0u; i < tasks; i++) {
          level_nodes += g_task_nodes[i];
          if (g_task_done[i]) tasks_done++;
        }
        if (!atomic_load(&g_found_flag) && tasks_done != tasks) die("incomplete level task accounting");
        if (atomic_load(&g_found_flag)) {
          found = 1;
          win_w = g_win_w;
          memcpy(win_q, g_win_q, sizeof(int) * (size_t)win_w);
        }
        free(g_task_order);
        free(g_task_nodes);
        free(g_task_done);
        g_task_order = NULL;
        g_task_nodes = NULL;
        g_task_done = NULL;
      }
    }

    int64_t tw1 = now_ms();
    int64_t dt = tw1 - tw0;
    if (dt < 0) dt = 0;
    LevelLog *lg = &res->levels[res->nlevels++];
    lg->w = w;
    lg->tasks = tasks;
    lg->tasks_done = tasks_done;
    lg->nodes = level_nodes;
    lg->found = found;
    lg->elapsed_ms = dt;
    res->total_nodes += level_nodes;

    if (found) {
      qsort(win_q, (size_t)win_w, sizeof(int), cmp_int_asc);
      if (!verify_logical_from_scratch(sec, win_q, win_w))
        die("internal error: reported witness failed scratch verification");
      if (win_w != w) die("internal error: iterative deepening weight mismatch");
      res->exact_d = win_w;
      res->proven_lb = win_w;
      res->witness_len = win_w;
      memcpy(res->witness, win_q, sizeof(int) * (size_t)win_w);
      res->complete = 1;
      break;
    }
    if (tasks > 0u && tasks_done != tasks) die("internal error: incomplete tasks without witness");
    res->proven_lb = w + 1;
    if (w == maxw) res->complete = 1;
  }

  free(root->tasks);
  free(root);
  int64_t total_dt = now_ms() - t_all0;
  res->total_ms = total_dt < 0 ? 0 : total_dt;
}

static void print_sector_json(const SectorResult *r) {
  printf("{\"side\": \"%c\", \"exact_d\": %d, \"proven_lb\": %d, \"complete\": %s, "
         "\"total_nodes\": %" PRIu64 ", \"elapsed_ms\": %" PRId64 ", \"witness\": [",
         r->side, r->exact_d, r->proven_lb, r->complete ? "true" : "false",
         r->total_nodes, r->total_ms);
  for (int i = 0; i < r->witness_len; i++) printf("%s%d", i ? ", " : "", r->witness[i]);
  printf("], \"levels\": [");
  for (int i = 0; i < r->nlevels; i++) {
    const LevelLog *lg = &r->levels[i];
    printf("%s{\"w\": %d, \"tasks\": %zu, \"tasks_done\": %zu, \"nodes\": %" PRIu64
           ", \"found\": %s, \"elapsed_ms\": %" PRId64 "}",
           i ? ", " : "", lg->w, lg->tasks, lg->tasks_done, lg->nodes,
           lg->found ? "true" : "false", lg->elapsed_ms);
  }
  printf("]}");
}


/* ==================== Mode ENUM: Exact Exhaustive Quotient Enumeration ==================== */

typedef struct {
  uint64_t w[MAXW];
} BitVec;

static inline int bv_get(const BitVec *v, int j) {
  return (int)((v->w[j >> 6] >> (j & 63)) & 1ULL);
}
static inline void bv_set(BitVec *v, int j) {
  v->w[j >> 6] |= (1ULL << (j & 63));
}
static inline void bv_xor(BitVec *a, const BitVec *b, int nw) {
  for (int i = 0; i < nw; i++) a->w[i] ^= b->w[i];
}
static inline int bv_is_zero(const BitVec *v, int nw) {
  uint64_t acc = 0ULL;
  for (int i = 0; i < nw; i++) acc |= v->w[i];
  return acc == 0ULL;
}
static inline int bv_popcnt(const BitVec *v, int nw) {
  int s = 0;
  for (int i = 0; i < nw; i++) s += popcnt64(v->w[i]);
  return s;
}
static inline int bv_dot_mod2(const BitVec *a, const BitVec *b, int nw) {
  int s = 0;
  for (int i = 0; i < nw; i++) s ^= (popcnt64(a->w[i] & b->w[i]) & 1);
  return s;
}

static int bv_rref(BitVec *rows, int nrows, int n, int nw, int *piv_cols) {
  int r = 0;
  for (int col = 0; col < n && r < nrows; col++) {
    int piv = -1;
    for (int i = r; i < nrows; i++) {
      if (bv_get(&rows[i], col)) { piv = i; break; }
    }
    if (piv < 0) continue;
    if (piv != r) {
      BitVec tmp = rows[r];
      rows[r] = rows[piv];
      rows[piv] = tmp;
    }
    for (int i = 0; i < nrows; i++) {
      if (i != r && bv_get(&rows[i], col)) bv_xor(&rows[i], &rows[r], nw);
    }
    if (piv_cols) piv_cols[r] = col;
    r++;
  }
  return r;
}

typedef struct {
  const char *p;
  const char *end;
} BufScan;

static void scan_skip_ws(BufScan *sc) {
  while (sc->p < sc->end && (*sc->p == ' ' || *sc->p == '\t' || *sc->p == '\n')) sc->p++;
}

static int scan_int(BufScan *sc, const char *err) {
  scan_skip_ws(sc);
  if (sc->p >= sc->end) die(err);
  if (*sc->p < '0' || *sc->p > '9') die(err);
  long long v = 0;
  while (sc->p < sc->end && *sc->p >= '0' && *sc->p <= '9') {
    v = v * 10 + (*sc->p - '0');
    if (v > INT_MAX) die(err);
    sc->p++;
  }
  return (int)v;
}

static int scan_tok(BufScan *sc, char *out, size_t cap) {
  scan_skip_ws(sc);
  if (sc->p >= sc->end) return 0;
  size_t k = 0;
  while (sc->p < sc->end && *sc->p != ' ' && *sc->p != '\t' && *sc->p != '\n') {
    if (k + 1 >= cap) die("token too long");
    out[k++] = *sc->p++;
  }
  out[k] = '\0';
  return 1;
}

static void run_mode_enum(const uint8_t *buf, size_t len, const char *input_sha256) {
  for (size_t i = 0; i < len; i++) {
    if (buf[i] == '\r' || buf[i] == 0u) die("CR or NUL byte forbidden in enum input");
  }
  BufScan sc = {(const char *)buf, (const char *)buf + len};
  char hdr[32];
  if (!scan_tok(&sc, hdr, sizeof(hdr)) || strcmp(hdr, "ENUM") != 0) die("expected ENUM header");
  int n = scan_int(&sc, "invalid n");
  int m_chk = scan_int(&sc, "invalid m_check");
  int m_stb = scan_int(&sc, "invalid m_stab");
  if (n < 1 || n > MAXN) die("enum n out of range");
  if (m_chk < 0 || m_chk > MAXM) die("enum m_check out of range");
  if (m_stb < 0 || m_stb > MAXM) die("enum m_stab out of range");
  int nw = (n + 63) >> 6;

  BitVec *chk = xcalloc((size_t)(m_chk ? m_chk : 1), sizeof(BitVec));
  BitVec *stb = xcalloc((size_t)(m_stb ? m_stb : 1), sizeof(BitVec));
  for (int i = 0; i < m_chk; i++) {
    int rw = scan_int(&sc, "invalid chk rw");
    if (rw < 0 || rw > n) die("enum chk rw out of range");
    int prev = -1;
    for (int j = 0; j < rw; j++) {
      int q = scan_int(&sc, "invalid chk col");
      if (q < 0 || q >= n || q <= prev) die("enum chk col out of range or unsorted");
      bv_set(&chk[i], q);
      prev = q;
    }
  }
  for (int i = 0; i < m_stb; i++) {
    int rw = scan_int(&sc, "invalid stb rw");
    if (rw < 0 || rw > n) die("enum stb rw out of range");
    int prev = -1;
    for (int j = 0; j < rw; j++) {
      int q = scan_int(&sc, "invalid stb col");
      if (q < 0 || q >= n || q <= prev) die("enum stb col out of range or unsorted");
      bv_set(&stb[i], q);
      prev = q;
    }
  }
  scan_skip_ws(&sc);
  if (sc.p != sc.end) die("trailing tokens in enum input");

  /* Verify exact orthogonality stb * chk^T == 0 mod 2 */
  for (int i = 0; i < m_stb; i++) {
    for (int j = 0; j < m_chk; j++) {
      if (bv_dot_mod2(&stb[i], &chk[j], nw) != 0) die("enum orthogonality violation");
    }
  }

  BitVec *chk_r = xcalloc((size_t)(m_chk ? m_chk : 1), sizeof(BitVec));
  if (m_chk > 0) memcpy(chk_r, chk, sizeof(BitVec) * (size_t)m_chk);
  int chk_pivs[MAXN];
  int rank_chk = bv_rref(chk_r, m_chk, n, nw, chk_pivs);
  int dim_ker = n - rank_chk;
  if (dim_ker < 1 || dim_ker > 20) die("enum dim_ker out of range (1..20)");

  uint8_t is_chk_piv[MAXN];
  memset(is_chk_piv, 0, sizeof(is_chk_piv));
  for (int i = 0; i < rank_chk; i++) is_chk_piv[chk_pivs[i]] = 1u;

  BitVec ker_basis[20];
  int kb = 0;
  for (int col = 0; col < n; col++) {
    if (is_chk_piv[col]) continue;
    memset(&ker_basis[kb], 0, sizeof(BitVec));
    bv_set(&ker_basis[kb], col);
    for (int i = 0; i < rank_chk; i++) {
      if (bv_get(&chk_r[i], col)) bv_set(&ker_basis[kb], chk_pivs[i]);
    }
    kb++;
  }
  if (kb != dim_ker) die("internal enum nullspace basis mismatch");

  BitVec *stb_r = xcalloc((size_t)(m_stb ? m_stb : 1), sizeof(BitVec));
  if (m_stb > 0) memcpy(stb_r, stb, sizeof(BitVec) * (size_t)m_stb);
  int stb_pivs[MAXN];
  int rank_stb = bv_rref(stb_r, m_stb, n, nw, stb_pivs);
  if (rank_stb >= dim_ker) die("enum k_eff <= 0");
  int k_eff = dim_ker - rank_stb;

  /* Split ker(chk) = row(stb) (+) L */
  BitVec aug[MAXN];
  int aug_pivs[MAXN];
  int n_aug = rank_stb;
  for (int i = 0; i < rank_stb; i++) {
    aug[i] = stb_r[i];
    aug_pivs[i] = stb_pivs[i];
  }
  BitVec l_basis[20];
  int nl = 0;
  for (int i = 0; i < dim_ker; i++) {
    BitVec v = ker_basis[i];
    for (int j = 0; j < n_aug; j++) {
      if (bv_get(&v, aug_pivs[j])) bv_xor(&v, &aug[j], nw);
    }
    if (!bv_is_zero(&v, nw)) {
      int first = -1;
      for (int c = 0; c < n; c++) {
        if (bv_get(&v, c)) { first = c; break; }
      }
      if (first < 0) die("internal enum quotient pivot failure");
      l_basis[nl++] = ker_basis[i];
      aug[n_aug] = v;
      aug_pivs[n_aug] = first;
      n_aug++;
    }
  }
  if (nl != k_eff) die("internal enum logical basis size mismatch");

  int64_t t0 = now_ms();
  uint32_t n_sp = 1u << (unsigned)rank_stb;
  BitVec *sp_all = xcalloc((size_t)n_sp, sizeof(BitVec));
  uint32_t sp_cnt = 1u;
  for (int i = 0; i < rank_stb; i++) {
    for (uint32_t j = 0; j < sp_cnt; j++) {
      sp_all[sp_cnt + j] = sp_all[j];
      bv_xor(&sp_all[sp_cnt + j], &stb_r[i], nw);
    }
    sp_cnt <<= 1u;
  }

  BitVec cur_l;
  memset(&cur_l, 0, sizeof(cur_l));
  uint32_t lim_l = 1u << (unsigned)k_eff;
  int min_w = n + 1;
  uint64_t min_cnt = 0ULL;
  uint64_t checked = 0ULL;
  BitVec best_vec;
  memset(&best_vec, 0, sizeof(best_vec));

  for (uint32_t g = 1u; g < lim_l; g++) {
    uint32_t lsb = g & (0u - g);
    int bit = ctz64((uint64_t)lsb);
    bv_xor(&cur_l, &l_basis[bit], nw);
    for (uint32_t s = 0u; s < n_sp; s++) {
      BitVec v = cur_l;
      bv_xor(&v, &sp_all[s], nw);
      int wt = bv_popcnt(&v, nw);
      checked++;
      if (wt < min_w) {
        min_w = wt;
        min_cnt = 1ULL;
        best_vec = v;
      } else if (wt == min_w) {
        min_cnt++;
      }
    }
  }

  /* Verify witness from scratch against raw chk and stb */
  if (min_w < 1 || min_w > n || min_cnt == 0ULL) die("enum found no valid witness");
  if (bv_popcnt(&best_vec, nw) != min_w) die("enum witness weight mismatch");
  for (int i = 0; i < m_chk; i++) {
    if (bv_dot_mod2(&best_vec, &chk[i], nw) != 0) die("enum witness failed check syndrome");
  }
  BitVec rem = best_vec;
  for (int i = 0; i < rank_stb; i++) {
    if (bv_get(&rem, stb_pivs[i])) bv_xor(&rem, &stb_r[i], nw);
  }
  if (bv_is_zero(&rem, nw)) die("enum witness is trivial stabilizer");

  int64_t dt = now_ms() - t0;
  if (dt < 0) dt = 0;

  printf("{\"engine\": \"certify_biased_noise_qldpc_exact\", \"mode\": \"enum\", "
         "\"n\": %d, \"m_check\": %d, \"m_stab\": %d, \"rank_check\": %d, \"rank_stab\": %d, "
         "\"dim_ker\": %d, \"k_eff\": %d, \"nontrivial_checked\": %" PRIu64 ", "
         "\"min_weight\": %d, \"min_weight_count\": %" PRIu64 ", \"elapsed_ms\": %" PRId64 ", "
         "\"input_sha256\": \"%s\", \"witness\": [",
         n, m_chk, m_stb, rank_chk, rank_stb, dim_ker, k_eff, checked, min_w, min_cnt, dt, input_sha256);
  int first_w = 1;
  for (int c = 0; c < n; c++) {
    if (bv_get(&best_vec, c)) {
      printf("%s%d", first_w ? "" : ", ", c);
      first_w = 0;
    }
  }
  printf("]}\n");

  free(sp_all);
  free(stb_r);
  free(chk_r);
  free(stb);
  free(chk);
}

/* ==================== Mode PAULI: Exact Non-CSS Full Pauli Distance (Meet-in-the-Middle) ==================== */

typedef struct {
  uint64_t syn;
  uint64_t px;
  uint64_t pz;
  int wt;
  int max_q;
} PauliEntry;

static int cmp_pauli_syn(const void *a, const void *b) {
  const PauliEntry *x = (const PauliEntry *)a;
  const PauliEntry *y = (const PauliEntry *)b;
  if (x->syn < y->syn) return -1;
  if (x->syn > y->syn) return 1;
  if (x->wt < y->wt) return -1;
  if (x->wt > y->wt) return 1;
  return 0;
}

static int pauli_is_trivial(uint64_t px, uint64_t pz, int n, int rank_s,
                            const uint64_t *rref_x, const uint64_t *rref_z, const int *pivs) {
  for (int i = 0; i < rank_s; i++) {
    int p = pivs[i];
    int bit = (p < n) ? (int)((px >> p) & 1ULL) : (int)((pz >> (p - n)) & 1ULL);
    if (bit) {
      px ^= rref_x[i];
      pz ^= rref_z[i];
    }
  }
  return (px == 0ULL && pz == 0ULL);
}

static void run_mode_pauli(const uint8_t *buf, size_t len, int maxw, const char *input_sha256) {
  for (size_t i = 0; i < len; i++) {
    if (buf[i] == '\r' || buf[i] == 0u) die("CR or NUL byte forbidden in pauli input");
  }
  if (maxw < 1 || maxw > 5) die("pauli mode supports maxw 1..5");
  BufScan sc = {(const char *)buf, (const char *)buf + len};
  char hdr[32];
  if (!scan_tok(&sc, hdr, sizeof(hdr)) || strcmp(hdr, "PAULI") != 0) die("expected PAULI header");
  int n = scan_int(&sc, "invalid n");
  int m = scan_int(&sc, "invalid m");
  if (n < 1 || n > 60 || m < 1 || m > 60) die("pauli n, m out of range (1..60)");

  uint64_t sx[64], sz[64];
  memset(sx, 0, sizeof(sx));
  memset(sz, 0, sizeof(sz));
  for (int i = 0; i < m; i++) {
    int kx = scan_int(&sc, "invalid kx");
    if (kx < 0 || kx > n) die("pauli kx out of range");
    int prev = -1;
    for (int j = 0; j < kx; j++) {
      int q = scan_int(&sc, "invalid x col");
      if (q < 0 || q >= n || q <= prev) die("pauli x col invalid");
      sx[i] |= (1ULL << q);
      prev = q;
    }
    int kz = scan_int(&sc, "invalid kz");
    if (kz < 0 || kz > n) die("pauli kz out of range");
    prev = -1;
    for (int j = 0; j < kz; j++) {
      int q = scan_int(&sc, "invalid z col");
      if (q < 0 || q >= n || q <= prev) die("pauli z col invalid");
      sz[i] |= (1ULL << q);
      prev = q;
    }
  }
  scan_skip_ws(&sc);
  if (sc.p != sc.end) die("trailing tokens in pauli input");

  /* Verify symplectic commutation sx*sz^T + sz*sx^T == 0 mod 2 */
  for (int i = 0; i < m; i++) {
    for (int j = i + 1; j < m; j++) {
      int c = (popcnt64(sx[i] & sz[j]) + popcnt64(sz[i] & sx[j])) & 1;
      if (c != 0) die("pauli stabilizer non-commutation");
    }
  }

  /* RREF of [sx | sz] over F_2^{2n} */
  uint64_t rx[64], rz[64];
  memcpy(rx, sx, sizeof(rx));
  memcpy(rz, sz, sizeof(rz));
  int pivs[64];
  int rank_s = 0;
  for (int col = 0; col < 2 * n && rank_s < m; col++) {
    int piv = -1;
    for (int i = rank_s; i < m; i++) {
      int b = (col < n) ? (int)((rx[i] >> col) & 1ULL) : (int)((rz[i] >> (col - n)) & 1ULL);
      if (b) { piv = i; break; }
    }
    if (piv < 0) continue;
    if (piv != rank_s) {
      uint64_t tx = rx[rank_s]; rx[rank_s] = rx[piv]; rx[piv] = tx;
      uint64_t tz = rz[rank_s]; rz[rank_s] = rz[piv]; rz[piv] = tz;
    }
    for (int i = 0; i < m; i++) {
      if (i == rank_s) continue;
      int b = (col < n) ? (int)((rx[i] >> col) & 1ULL) : (int)((rz[i] >> (col - n)) & 1ULL);
      if (b) { rx[i] ^= rx[rank_s]; rz[i] ^= rz[rank_s]; }
    }
    pivs[rank_s++] = col;
  }
  int k = n - rank_s;
  if (k <= 0) die("pauli code has k <= 0");

  /* Precompute single-qubit syndromes: syn_q[q][p] for p in {1:X, 2:Z, 3:Y} */
  uint64_t syn_q[64][4];
  memset(syn_q, 0, sizeof(syn_q));
  for (int q = 0; q < n; q++) {
    uint64_t sX = 0ULL, sZ = 0ULL;
    for (int i = 0; i < m; i++) {
      if ((sz[i] >> q) & 1ULL) sX |= (1ULL << i);
      if ((sx[i] >> q) & 1ULL) sZ |= (1ULL << i);
    }
    syn_q[q][1] = sX;
    syn_q[q][2] = sZ;
    syn_q[q][3] = sX ^ sZ;
  }

  int64_t t0 = now_ms();
  /* Build sorted table of all Paulis of weight w1 in {0, 1, 2} (max 1 + 3*n + 9*n*(n-1)/2 <= 16500) */
  size_t cap = (size_t)(1 + 3 * n + 9 * n * (n - 1) / 2);
  PauliEntry *tab = xmalloc(sizeof(PauliEntry) * cap);
  size_t ntab = 0u;
  tab[ntab++] = (PauliEntry){0ULL, 0ULL, 0ULL, 0, -1};
  for (int q1 = 0; q1 < n; q1++) {
    for (int p1 = 1; p1 <= 3; p1++) {
      uint64_t px1 = (p1 & 1) ? (1ULL << q1) : 0ULL;
      uint64_t pz1 = (p1 & 2) ? (1ULL << q1) : 0ULL;
      tab[ntab++] = (PauliEntry){syn_q[q1][p1], px1, pz1, 1, q1};
      if (maxw >= 2) {
        for (int q2 = q1 + 1; q2 < n; q2++) {
          for (int p2 = 1; p2 <= 3; p2++) {
            uint64_t px2 = px1 | ((p2 & 1) ? (1ULL << q2) : 0ULL);
            uint64_t pz2 = pz1 | ((p2 & 2) ? (1ULL << q2) : 0ULL);
            tab[ntab++] = (PauliEntry){syn_q[q1][p1] ^ syn_q[q2][p2], px2, pz2, 2, q2};
          }
        }
      }
    }
  }
  qsort(tab, ntab, sizeof(PauliEntry), cmp_pauli_syn);

  int best_w = maxw + 1;
  uint64_t win_x = 0ULL, win_z = 0ULL;
  uint64_t checked_paulis = 0ULL;

  /* Exact combinatorial count of all Paulis of weight 1..maxw */
  {
    uint64_t binom = 1ULL, p3 = 1ULL;
    for (int j = 1; j <= maxw && j <= n; j++) {
      binom = binom * (uint64_t)(n - j + 1) / (uint64_t)j;
      p3 *= 3ULL;
      checked_paulis += binom * p3;
    }
  }

  /* Helper macro: binary search syn in tab, test all matches with max_q < min_q2 and wt1 + wt2 <= maxw */
  #define LOOKUP_MITM(SYN_VAL, PX2, PZ2, WT2, MIN_Q2) do { \
    uint64_t target_syn = (SYN_VAL); \
    size_t lo = 0u, hi = ntab; \
    while (lo < hi) { \
      size_t mid = lo + ((hi - lo) >> 1u); \
      if (tab[mid].syn < target_syn) lo = mid + 1u; else hi = mid; \
    } \
    for (size_t idx = lo; idx < ntab && tab[idx].syn == target_syn; idx++) { \
      int tot = tab[idx].wt + (WT2); \
      if (tot < 1 || tot > maxw || tot >= best_w) continue; \
      if (tab[idx].max_q >= (MIN_Q2)) continue; \
      uint64_t cx = tab[idx].px | (PX2); \
      uint64_t cz = tab[idx].pz | (PZ2); \
      if (!pauli_is_trivial(cx, cz, n, rank_s, rx, rz, pivs)) { \
        best_w = tot; win_x = cx; win_z = cz; \
      } \
    } \
  } while (0)

  /* 1. Weight 1..2 directly (WT2 = 0, MIN_Q2 = n) */
  LOOKUP_MITM(0ULL, 0ULL, 0ULL, 0, n);

  /* 2. Weight 3..4 via (w1 in 1..2) + (w2 in 1..2) with max_q1 < min_q2 */
  if (maxw >= 3) {
    for (int q1 = 0; q1 < n; q1++) {
      for (int p1 = 1; p1 <= 3; p1++) {
        uint64_t px1 = (p1 & 1) ? (1ULL << q1) : 0ULL;
        uint64_t pz1 = (p1 & 2) ? (1ULL << q1) : 0ULL;
        uint64_t sy1 = syn_q[q1][p1];
        /* w1=2 + w2=1 => w=3 */
        LOOKUP_MITM(sy1, px1, pz1, 1, q1);
        if (maxw >= 4) {
          for (int q2 = q1 + 1; q2 < n; q2++) {
            for (int p2 = 1; p2 <= 3; p2++) {
              uint64_t px2 = px1 | ((p2 & 1) ? (1ULL << q2) : 0ULL);
              uint64_t pz2 = pz1 | ((p2 & 2) ? (1ULL << q2) : 0ULL);
              uint64_t sy2 = sy1 ^ syn_q[q2][p2];
              /* w1=2 + w2=2 => w=4 */
              LOOKUP_MITM(sy2, px2, pz2, 2, q1);
              if (maxw >= 5) {
                for (int q3 = q2 + 1; q3 < n; q3++) {
                  for (int p3 = 1; p3 <= 3; p3++) {
                    uint64_t px3 = px2 | ((p3 & 1) ? (1ULL << q3) : 0ULL);
                    uint64_t pz3 = pz2 | ((p3 & 2) ? (1ULL << q3) : 0ULL);
                    uint64_t sy3 = sy2 ^ syn_q[q3][p3];
                    /* w1=2 + w2=3 => w=5 */
                    LOOKUP_MITM(sy3, px3, pz3, 3, q1);
                  }
                }
              }
            }
          }
        }
      }
    }
  }
  #undef LOOKUP_MITM

  int found = (best_w <= maxw);
  if (found) {
    /* Verify witness from scratch */
    if (popcnt64(win_x | win_z) != best_w) die("pauli witness weight mismatch");
    for (int i = 0; i < m; i++) {
      int c = (popcnt64(win_x & sz[i]) + popcnt64(win_z & sx[i])) & 1;
      if (c != 0) die("pauli witness failed commutation check");
    }
    if (pauli_is_trivial(win_x, win_z, n, rank_s, rx, rz, pivs)) die("pauli witness is trivial");
  }

  int64_t dt = now_ms() - t0;
  if (dt < 0) dt = 0;
  printf("{\"engine\": \"certify_biased_noise_qldpc_exact\", \"mode\": \"pauli\", "
         "\"n\": %d, \"m\": %d, \"rank_s\": %d, \"k\": %d, \"maxw\": %d, "
         "\"checked_paulis\": %" PRIu64 ", \"found\": %s, \"exact_d_pauli\": %d, "
         "\"proven_lb\": %d, \"elapsed_ms\": %" PRId64 ", \"input_sha256\": \"%s\", \"witness_X\": [",
         n, m, rank_s, k, maxw, checked_paulis, found ? "true" : "false",
         found ? best_w : -1, found ? best_w : (maxw + 1), dt, input_sha256);
  int fx = 1;
  if (found) {
    for (int q = 0; q < n; q++) if ((win_x >> q) & 1ULL) { printf("%s%d", fx ? "" : ", ", q); fx = 0; }
  }
  printf("], \"witness_Z\": [");
  int fz = 1;
  if (found) {
    for (int q = 0; q < n; q++) if ((win_z >> q) & 1ULL) { printf("%s%d", fz ? "" : ", ", q); fz = 0; }
  }
  printf("]}\n");
  free(tab);
}

int main(int argc, char **argv) {
  const char *input_path = NULL;
  const char *mode_arg = "css";
  int maxw = -1;
  int threads = 1;
  int split_depth = 4;
  int sym_mode = 1;
  const char *side_arg = "both";

  for (int i = 1; i < argc; i++) {
    if (strcmp(argv[i], "--input") == 0 && i + 1 < argc) {
      input_path = argv[++i];
    } else if (strcmp(argv[i], "--mode") == 0 && i + 1 < argc) {
      mode_arg = argv[++i];
    } else if (strcmp(argv[i], "--maxw") == 0 && i + 1 < argc) {
      maxw = parse_int_checked(argv[++i], "invalid --maxw");
    } else if (strcmp(argv[i], "--threads") == 0 && i + 1 < argc) {
      threads = parse_int_checked(argv[++i], "invalid --threads");
    } else if (strcmp(argv[i], "--split-depth") == 0 && i + 1 < argc) {
      split_depth = parse_int_checked(argv[++i], "invalid --split-depth");
    } else if (strcmp(argv[i], "--sym-mode") == 0 && i + 1 < argc) {
      sym_mode = parse_int_checked(argv[++i], "invalid --sym-mode");
    } else if (strcmp(argv[i], "--side") == 0 && i + 1 < argc) {
      side_arg = argv[++i];
    } else {
      die("unknown or incomplete CLI argument");
    }
  }

  if (!input_path) die("missing --input");

  size_t input_len = 0u;
  uint8_t *input_buf = read_entire_file(input_path, &input_len);
  char input_sha256[65];
  sha256_hex(input_buf, input_len, input_sha256);

  if (strcmp(mode_arg, "enum") == 0) {
    run_mode_enum(input_buf, input_len, input_sha256);
    free(input_buf);
    if (fflush(stdout) != 0 || ferror(stdout) != 0) die("stdout write error");
    return 0;
  }
  if (strcmp(mode_arg, "pauli") == 0) {
    if (maxw < 1 || maxw > 5) die("pauli mode requires --maxw 1..5");
    run_mode_pauli(input_buf, input_len, maxw, input_sha256);
    free(input_buf);
    if (fflush(stdout) != 0 || ferror(stdout) != 0) die("stdout write error");
    return 0;
  }
  if (strcmp(mode_arg, "css") != 0) die("--mode must be css, enum, or pauli");

  if (maxw < 1 || maxw > MAXWT) die("maxw out of range (1..64)");
  if (threads < 1 || threads > 256) die("threads out of range (1..256)");
  if (split_depth < 0 || split_depth > 10) die("split-depth out of range (0..10)");
  if (sym_mode != 0 && sym_mode != 1) die("sym-mode must be 0 or 1");

  int do_z = 0, do_x = 0;
  if (strcmp(side_arg, "both") == 0) { do_z = 1; do_x = 1; }
  else if (strcmp(side_arg, "Z") == 0) { do_z = 1; }
  else if (strcmp(side_arg, "X") == 0) { do_x = 1; }
  else die("--side must be Z, X, or both");

  RawCSS *css = xcalloc(1u, sizeof(RawCSS));
  Sector *sec = xcalloc(1u, sizeof(Sector));
  parse_and_verify_css(input_buf, input_len, css);
  free(input_buf);

  SectorResult res_z, res_x;
  memset(&res_z, 0, sizeof(res_z));
  memset(&res_x, 0, sizeof(res_x));
  if (do_z) {
    build_sector(css, 'Z', sec);
    solve_sector(css, sec, 'Z', maxw, threads, split_depth, sym_mode, &res_z);
  }
  if (do_x) {
    build_sector(css, 'X', sec);
    solve_sector(css, sec, 'X', maxw, threads, split_depth, sym_mode, &res_x);
  }

  printf("{\"engine\": \"certify_biased_noise_qldpc_exact\", \"mode\": \"css\", \"n\": %d, \"mx\": %d, \"mz\": %d, "
         "\"rank_x\": %d, \"rank_z\": %d, \"k\": %d, \"max_rw_x\": %d, \"max_rw_z\": %d, "
         "\"automorphism_gens\": %d, \"automorphism_orbits\": %d, "
         "\"sym_mode\": %d, \"threads\": %d, \"split_depth\": %d, \"maxw\": %d, "
         "\"input_sha256\": \"%s\"",
         css->n, css->mx, css->mz, css->rank_x, css->rank_z, css->k,
         css->max_rw_x, css->max_rw_z, css->ngens, css->num_orbits,
         sym_mode, threads, split_depth, maxw, input_sha256);
  if (do_z) { printf(", \"sector_Z\": "); print_sector_json(&res_z); }
  if (do_x) { printf(", \"sector_X\": "); print_sector_json(&res_x); }
  printf("}\n");

  free_sector(sec);
  free(sec);
  free(css);

  if (fflush(stdout) != 0 || ferror(stdout) != 0) die("stdout write error");
  return 0;
}
