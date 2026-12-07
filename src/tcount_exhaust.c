/*
 * tcount_exhaust.c -- exhaustive search for symmetric GF(2) decompositions of a pure-cubic signature
 * tensor with exactly R factors.  Integers only; no floating point, no randomness.
 *
 * Problem.  S is a symmetric 3-tensor over GF(2) on n coordinates with S_aab = 0 for all a, b (pure
 * cubic) and with n linearly independent slices (non-degenerate).  A solution is an n x R binary
 * matrix U with distinct nonzero columns u_1..u_R such that sum_r u_r (x) u_r (x) u_r = S.  The
 * program enumerates every solution exactly once up to the order of the columns.
 *
 * Canonical form.  The matrix is built one row at a time.  After k rows the columns are grouped into
 * blocks of equal prefixes (the first k entries of a column), kept contiguous; the next row is
 * constant "ones first, then zeros" inside every block.  Sorting the columns of any solution in
 * decreasing lexicographic order (row 0 most significant) gives exactly one matrix of this shape, so
 * every column-permutation class of solutions is one root-to-leaf path of the search tree.
 *
 * Tests applied to a candidate row k (all are necessary conditions for the finished matrix):
 *   (E)  entry parities: the row has even weight, meets every earlier row in an even number of
 *        columns, and meets every AND of two earlier rows in S[i][j][k] columns modulo 2.  These are
 *        the tensor entries S_kkk, S_ikk = S_iik and S_ijk.  They are linear in the parities of the
 *        numbers of ones per block and are solved by Gaussian elimination over GF(2).
 *   (W)  weight windows: for every message x in the span of e_0..e_k,
 *            rk S(x) + 2 <= wt(x^T U) <= R - 1 - rk S(x),
 *        where S(x) is the n x n slice sum_a x_a S_a.. and rk its GF(2) rank.  Proof: let X be the
 *        support of the codeword c = x^T U and U_X the columns in X.  Then S(x) = U_X U_X^T, the
 *        row space D of U_X contains the all-ones vector 1_X = c|_X, and 1_X is orthogonal to D
 *        because <c, y^T U> = S(x, x, y) = 0.  So D lies in the hyperplane 1_X^perp and its radical
 *        contains 1_X, whence rk S(x) <= (|X| - 1) - 1.  The columns outside X have the same Gram
 *        matrix (U U^T = 0), their row space consists of even-weight vectors, so
 *        rk S(x) <= R - |X| - 1; X is not everything because S(x) != 0.
 *   (D)  capacity: a block of equal prefixes must still be separable into distinct nonzero columns
 *        by the n - k - 1 rows that remain.
 * A finished matrix is re-checked against every entry of S before it is counted.
 *
 * Optional symmetry reduction (off unless the input file asks for it).  Add a zero column: the
 * R + 1 columns span a self-orthogonal code E containing the all-ones vector, and each of its R + 1
 * coordinates may play the role of the zero column, which gives R + 1 solutions with the same E.  For
 * a message x put fold(x) = min(w, R + 1 - w), w the weight of its codeword; fold depends on E only.
 *   "halffirst":  require wt(row 0) <= (R + 1) / 2 (take the zero column outside the lighter of the
 *                 two words of E that belong to e_0).
 *   "order K" followed by K pairs "p x" of message bitmasks: require fold(p) <= fold(x).
 * The caller is responsible for giving pairs that come from automorphisms of S in a chain of
 * stabilizers (qc_lab.tcount_wave2 derives and checks them); then at least one solution of every
 * orbit survives, so "no solution" still means that none exists.  The counts are then counts of
 * surviving solutions, not of all solutions.
 *
 * Input file:  n, then the number t of index triples, then t lines "a b c" with a < b < c, meaning
 * S_abc = 1 (and all permutations).  Optional sections: "replay R" and R column bitmasks (decimal,
 * bit a = coordinate a) of a known decomposition, for which the program reports whether its canonical
 * path passes the tests (E), (W), (D) (it must); "order" and "halffirst" as above.
 *
 * Usage:  tcount_exhaust FILE R [threads=1] [split_level=3] [max_print=4] [first_only=0]
 *                        [task_lo=0] [task_hi=-1] [budget_sec=0] [budget_nodes=0]
 * The states with split_level rows are listed first by one thread, in a fixed order; the subtrees
 * below them ("tasks") are then searched by the threads.  task_lo/task_hi select a range of tasks,
 * budget_sec stops the run after that many seconds, and budget_nodes stops after that many tree
 * nodes; an interrupted task is never marked done, and the output reports the prefix
 * task_lo .. done_hi - 1 of tasks that were searched to the end without interruption, so a long
 * search can be cut into several runs.  complete is true only when the full tree finished without
 * hitting any budget or early stop.  threads = 0 skips the search (replay and slice census only).
 * Output: one JSON object on stdout (including input_sha256 of the exact input bytes read).
 * The counts do not depend on the number of threads.
 */
#define _POSIX_C_SOURCE 200809L
#include <errno.h>
#include <limits.h>
#include <pthread.h>
#include <stdatomic.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define MAXN 16
#define MAXR 64
#define MAXEQ (1 + MAXN + MAXN * (MAXN - 1) / 2)

static int n, R;
static uint32_t Sa[MAXN][MAXN]; /* Sa[a][b]: bitmask over c of S_abc */
static uint8_t S3[MAXN][MAXN][MAXN];
static uint8_t *win_lo, *win_hi; /* per message x in [0, 2^n) */
static int rank_hist[MAXN + 1];
static int max_print = 4, first_only = 0;
/* Optional symmetry reduction (see the header): pairs (p, x) of messages with fold(p) <= fold(x) required,
 * fold(m) = min(wt, R + 1 - wt) of the codeword of m, and the rule wt(row 0) <= (R + 1) / 2. */
#define MAXORD 4096
static int n_ord, half_first;
static uint32_t ord_p[MAXORD], ord_x[MAXORD];
static int ord_level[MAXORD];
static atomic_int stop_flag;
static atomic_int any_budget_hit;
static atomic_int found_stop;
static uint64_t g_budget_nodes = 0;
static atomic_uint_fast64_t g_nodes_budget_used;
static long long g_budget_ms = 0;
static struct timespec g_t0;

typedef struct {
  int k;
  uint64_t rows[MAXN];
  int nb;
  uint8_t bstart[MAXR], blen[MAXR];
  uint16_t bpre[MAXR];
} State;

typedef struct {
  uint64_t *cw; /* cw[y] = codeword of the message y in the span of the rows chosen so far */
  uint64_t nodes[MAXN + 1];
  uint64_t candidates[MAXN + 1];
  uint64_t solutions;
  uint64_t aborted_solutions;
  uint64_t nprinted;
  uint64_t printed[64][MAXN];
  int aborted;
  /* collection of split-level states (phase 1 only) */
  State *tasks;
  size_t ntasks, captasks;
  int split;
} Ctx;

static void die(const char *msg) {
  fprintf(stderr, "error: %s\n", msg);
  exit(2);
}

static uint32_t rotr32(uint32_t x, unsigned nbits) { return (x >> nbits) | (x << (32u - nbits)); }

static void sha256_transform(uint32_t st[8], const uint8_t blk[64]) {
  static const uint32_t K[64] = {
    0x428a2f98u, 0x71374491u, 0xb5c0fbcfu, 0xe9b5dba5u, 0x3956c25bu, 0x59f111f1u, 0x923f82a4u, 0xab1c5ed5u,
    0xd807aa98u, 0x12835b01u, 0x243185beu, 0x550c7dc3u, 0x72be5d74u, 0x80deb1feu, 0x9bdc06a7u, 0xc19bf174u,
    0xe49b69c1u, 0xefbe4786u, 0x0fc19dc6u, 0x240ca1ccu, 0x2de92c6fu, 0x4a7484aau, 0x5cb0a9dcu, 0x76f988dau,
    0x983e5152u, 0xa831c66du, 0xb00327c8u, 0xbf597fc7u, 0xc6e00bf3u, 0xd5a79147u, 0x06ca6351u, 0x14292967u,
    0x27b70a85u, 0x2e1b2138u, 0x4d2c6dfcu, 0x53380d13u, 0x650a7354u, 0x766a0abbu, 0x81c2c92eu, 0x92722c85u,
    0xa2bfe8a1u, 0xa81a664bu, 0xc24b8b70u, 0xc76c51a3u, 0xd192e819u, 0xd6990624u, 0xf40e3585u, 0x106aa070u,
    0x19a4c116u, 0x1e376c08u, 0x2748774cu, 0x34b0bcb5u, 0x391c0cb3u, 0x4ed8aa4au, 0x5b9cca4fu, 0x682e6ff3u,
    0x748f82eeu, 0x78a5636fu, 0x84c87814u, 0x8cc70208u, 0x90befffau, 0xa4506cebu, 0xbef9a3f7u, 0xc67178f2u
  };
  uint32_t w[64];
  for (int i = 0; i < 16; i++)
    w[i] = ((uint32_t)blk[4 * i] << 24) | ((uint32_t)blk[4 * i + 1] << 16) |
           ((uint32_t)blk[4 * i + 2] << 8) | (uint32_t)blk[4 * i + 3];
  for (int i = 16; i < 64; i++) {
    uint32_t s0 = rotr32(w[i - 15], 7) ^ rotr32(w[i - 15], 18) ^ (w[i - 15] >> 3);
    uint32_t s1 = rotr32(w[i - 2], 17) ^ rotr32(w[i - 2], 19) ^ (w[i - 2] >> 10);
    w[i] = w[i - 16] + s0 + w[i - 7] + s1;
  }
  uint32_t a = st[0], b = st[1], c = st[2], d = st[3], e = st[4], f = st[5], g = st[6], h = st[7];
  for (int i = 0; i < 64; i++) {
    uint32_t S1 = rotr32(e, 6) ^ rotr32(e, 11) ^ rotr32(e, 25);
    uint32_t ch = (e & f) ^ ((~e) & g);
    uint32_t t1 = h + S1 + ch + K[i] + w[i];
    uint32_t S0 = rotr32(a, 2) ^ rotr32(a, 13) ^ rotr32(a, 22);
    uint32_t maj = (a & b) ^ (a & c) ^ (b & c);
    uint32_t t2 = S0 + maj;
    h = g; g = f; f = e; e = d + t1; d = c; c = b; b = a; a = t1 + t2;
  }
  st[0] += a; st[1] += b; st[2] += c; st[3] += d;
  st[4] += e; st[5] += f; st[6] += g; st[7] += h;
}

static void sha256_hex(const uint8_t *data, size_t len, char out[65]) {
  uint32_t st[8] = {
    0x6a09e667u, 0xbb67ae85u, 0x3c6ef372u, 0xa54ff53au,
    0x510e527fu, 0x9b05688cu, 0x1f83d9abu, 0x5be0cd19u
  };
  size_t pos = 0;
  while (len - pos >= 64) { sha256_transform(st, data + pos); pos += 64; }
  uint8_t tail[128];
  memset(tail, 0, sizeof tail);
  size_t rem = len - pos;
  if (rem) memcpy(tail, data + pos, rem);
  tail[rem] = 0x80u;
  size_t padded = (rem < 56) ? 64 : 128;
  uint64_t bits = (uint64_t)len * 8ULL;
  for (int i = 0; i < 8; i++) tail[padded - 1 - i] = (uint8_t)(bits >> (8 * i));
  sha256_transform(st, tail);
  if (padded == 128) sha256_transform(st, tail + 64);
  static const char hex[] = "0123456789abcdef";
  for (int i = 0; i < 8; i++)
    for (int j = 7; j >= 0; j--)
      out[i * 8 + (7 - j)] = hex[(st[i] >> (4 * j)) & 0xfu];
  out[64] = '\0';
}

static uint8_t *read_entire_file(const char *path, size_t *out_len) {
  FILE *f = fopen(path, "rb");
  if (!f) die("cannot open the input file");
  size_t cap = 4096, len = 0;
  uint8_t *buf = malloc(cap);
  if (!buf) { fclose(f); die("out of memory"); }
  for (;;) {
    if (len + 1 >= cap) {
      if (cap >= (64u << 20)) { free(buf); fclose(f); die("input file too large"); }
      cap *= 2;
      uint8_t *nb = realloc(buf, cap);
      if (!nb) { free(buf); fclose(f); die("out of memory"); }
      buf = nb;
    }
    size_t got = fread(buf + len, 1, cap - len - 1, f);
    len += got;
    if (got == 0) {
      if (ferror(f)) { free(buf); fclose(f); die("error reading the input file"); }
      break;
    }
  }
  fclose(f);
  if (len == 0) { free(buf); die("empty input file"); }
  for (size_t i = 0; i < len; i++)
    if (buf[i] == 0) { free(buf); die("NUL byte in the input file"); }
  buf[len] = 0;
  *out_len = len;
  return buf;
}

static int slice_rank(uint32_t x) {
  uint32_t m[MAXN];
  for (int b = 0; b < n; b++) {
    uint32_t row = 0;
    for (int a = 0; a < n; a++)
      if ((x >> a) & 1) row ^= Sa[a][b];
    m[b] = row;
  }
  int r = 0;
  for (int c = 0; c < n; c++) {
    int p = -1;
    for (int i = r; i < n; i++)
      if ((m[i] >> c) & 1) { p = i; break; }
    if (p < 0) continue;
    uint32_t t = m[p]; m[p] = m[r]; m[r] = t;
    for (int i = 0; i < n; i++)
      if (i != r && ((m[i] >> c) & 1)) m[i] ^= m[r];
    r++;
  }
  return r;
}

/* Full re-check of a finished matrix against the definition of the tensor. */
static int verify_solution(const uint64_t *rows) {
  for (int a = 0; a < n; a++)
    for (int b = a; b < n; b++)
      for (int c = b; c < n; c++) {
        int want = (a < b && b < c) ? S3[a][b][c] : 0;
        if ((__builtin_popcountll(rows[a] & rows[b] & rows[c]) & 1) != want) return 0;
      }
  /* distinct nonzero columns */
  uint32_t col[MAXR];
  for (int j = 0; j < R; j++) {
    uint32_t v = 0;
    for (int a = 0; a < n; a++) v |= (uint32_t)((rows[a] >> j) & 1) << a;
    if (!v) return 0;
    col[j] = v;
  }
  for (int i = 0; i < R; i++)
    for (int j = i + 1; j < R; j++)
      if (col[i] == col[j]) return 0;
  return 1;
}

static void search(const State *st, Ctx *ctx);

/* Try one candidate row at level k (already satisfying (E) and (D)): apply (W), then descend. */
static void try_row(const State *st, Ctx *ctx, uint64_t row, const uint8_t *ones) {
  int k = st->k;
  uint64_t *cw = ctx->cw;
  uint32_t span = (uint32_t)1 << k;
  ctx->candidates[k]++;
  for (uint32_t y = 0; y < span; y++) {
    int w = __builtin_popcountll(cw[y] ^ row);
    uint32_t idx = y | span;
    if (w < win_lo[idx] || w > win_hi[idx]) return;
  }
  if (half_first && k == 0 && 2 * __builtin_popcountll(row) > R + 1) return;
  for (int q = 0; q < n_ord; q++) {
    if (ord_level[q] != k) continue;
    uint32_t mp = ord_p[q], mx = ord_x[q];
    int wp = __builtin_popcountll((mp & span) ? (cw[mp ^ span] ^ row) : cw[mp]);
    int wx = __builtin_popcountll((mx & span) ? (cw[mx ^ span] ^ row) : cw[mx]);
    if (R + 1 - wp < wp) wp = R + 1 - wp;
    if (R + 1 - wx < wx) wx = R + 1 - wx;
    if (wp > wx) return;
  }
  if (g_budget_nodes > 0) {
    uint64_t used = (uint64_t)atomic_fetch_add_explicit(&g_nodes_budget_used, 1, memory_order_relaxed) + 1ULL;
    if (used >= g_budget_nodes) {
      atomic_store(&any_budget_hit, 1);
      atomic_store(&stop_flag, 1);
      ctx->aborted = 1;
      return;
    }
  }
  ctx->nodes[k + 1]++;
  if (ctx->tasks && g_budget_ms > 0 && ((ctx->nodes[k + 1] & 4095ULL) == 0ULL)) {
    struct timespec now;
    clock_gettime(CLOCK_MONOTONIC, &now);
    long long el_ms = (long long)(now.tv_sec - g_t0.tv_sec) * 1000LL +
                      (long long)(now.tv_nsec - g_t0.tv_nsec) / 1000000LL;
    if (el_ms >= g_budget_ms) {
      atomic_store(&any_budget_hit, 1);
      atomic_store(&stop_flag, 1);
      ctx->aborted = 1;
      return;
    }
  }
  State child;
  child.k = k + 1;
  memcpy(child.rows, st->rows, sizeof(uint64_t) * (size_t)k);
  child.rows[k] = row;
  int nb = 0;
  for (int b = 0; b < st->nb; b++) {
    int s = ones[b], len = st->blen[b];
    if (s > 0) {
      child.bstart[nb] = st->bstart[b];
      child.blen[nb] = (uint8_t)s;
      child.bpre[nb] = (uint16_t)(st->bpre[b] | (1u << k));
      nb++;
    }
    if (len - s > 0) {
      child.bstart[nb] = (uint8_t)(st->bstart[b] + s);
      child.blen[nb] = (uint8_t)(len - s);
      child.bpre[nb] = st->bpre[b];
      nb++;
    }
  }
  child.nb = nb;
  if (k + 1 == n) {
    if (!verify_solution(child.rows)) die("a finished matrix failed the full tensor check (internal error)");
    ctx->solutions++;
    if (ctx->nprinted < (uint64_t)max_print && ctx->nprinted < 64) {
      memcpy(ctx->printed[ctx->nprinted], child.rows, sizeof(uint64_t) * (size_t)n);
      ctx->nprinted++;
    }
    if (first_only) {
      ctx->aborted = 1;
      atomic_store(&found_stop, 1);
      atomic_store(&stop_flag, 1);
    }
    return;
  }
  if (ctx->tasks && k + 1 == ctx->split) {
    if (ctx->ntasks == ctx->captasks) {
      ctx->captasks = ctx->captasks ? 2 * ctx->captasks : 1024;
      ctx->tasks = realloc(ctx->tasks, ctx->captasks * sizeof(State));
      if (!ctx->tasks) die("out of memory");
    }
    ctx->tasks[ctx->ntasks++] = child;
    return;
  }
  for (uint32_t y = 0; y < span; y++) cw[y | span] = cw[y] ^ row;
  search(&child, ctx);
}

static void search(const State *st, Ctx *ctx) {
  if (atomic_load_explicit(&stop_flag, memory_order_relaxed)) { ctx->aborted = 1; return; }
  int k = st->k, m = st->nb;
  /* (E): linear system over GF(2) in the parities p_b of the number of ones per block. */
  uint64_t ech[MAXEQ];
  uint8_t erhs[MAXEQ];
  int pivcol[MAXEQ];
  int npiv = 0;
  uint64_t maskrow[MAXN];
  uint64_t all = 0;
  for (int b = 0; b < m; b++) all |= 1ULL << b;
  for (int i = 0; i < k; i++) {
    uint64_t mk = 0;
    for (int b = 0; b < m; b++)
      if ((st->bpre[b] >> i) & 1) mk |= 1ULL << b;
    maskrow[i] = mk;
  }
  int neq = 1 + k + k * (k - 1) / 2;
  for (int idx = 0; idx < neq; idx++) {
    uint64_t mk;
    uint8_t rhs;
    if (idx == 0) { mk = all; rhs = 0; }
    else if (idx <= k) { mk = maskrow[idx - 1]; rhs = 0; }
    else {
      /* pairs i < j in a fixed order */
      int t = idx - 1 - k, i = 0;
      while (t >= k - 1 - i) { t -= k - 1 - i; i++; }
      int j = i + 1 + t;
      mk = maskrow[i] & maskrow[j];
      rhs = S3[i][j][k];
    }
    for (int p = 0; p < npiv; p++)
      if ((mk >> pivcol[p]) & 1) { mk ^= ech[p]; rhs ^= erhs[p]; }
    if (!mk) {
      if (rhs) return; /* inconsistent */
      continue;
    }
    int pc = __builtin_ctzll(mk);
    for (int p = 0; p < npiv; p++)
      if ((ech[p] >> pc) & 1) { ech[p] ^= mk; erhs[p] ^= rhs; }
    ech[npiv] = mk; erhs[npiv] = rhs; pivcol[npiv] = pc; npiv++;
  }
  uint64_t pivmask = 0, p0 = 0;
  for (int p = 0; p < npiv; p++) {
    pivmask |= 1ULL << pivcol[p];
    if (erhs[p]) p0 |= 1ULL << pivcol[p];
  }
  int nfree = 0;
  uint64_t kern[MAXR];
  for (int b = 0; b < m; b++) {
    if ((pivmask >> b) & 1) continue;
    uint64_t v = 1ULL << b;
    for (int p = 0; p < npiv; p++)
      if ((ech[p] >> b) & 1) v |= 1ULL << pivcol[p];
    kern[nfree++] = v;
  }
  if (nfree > 40) die("parity kernel too large to enumerate at this level");
  /* (D) capacities for the two halves of a block after this row. */
  int rem = n - k - 1;
  int cap = rem >= 7 ? 127 : (1 << rem);
  int multi[MAXR], nmulti = 0;
  for (int b = 0; b < m; b++)
    if (st->blen[b] >= 2) multi[nmulti++] = b;
  uint64_t par = p0;
  uint64_t total = 1ULL << nfree;
  for (uint64_t g = 0; g < total; g++) {
    if (g) par ^= kern[__builtin_ctzll(g)]; /* Gray code over the kernel */
    if (atomic_load_explicit(&stop_flag, memory_order_relaxed)) { ctx->aborted = 1; return; }
    /* singleton blocks are fixed by the parity; multi blocks get every count of that parity */
    uint8_t ones[MAXR];
    uint64_t row = 0;
    int ok = 1;
    for (int b = 0; b < m && ok; b++) {
      if (st->blen[b] == 1) {
        int s = (int)((par >> b) & 1);
        int zero_pre = st->bpre[b] == 0;
        if (s > cap) ok = 0;
        if (1 - s > (zero_pre ? cap - 1 : cap)) ok = 0;
        ones[b] = (uint8_t)s;
        if (s) row |= 1ULL << st->bstart[b];
      }
    }
    if (!ok) continue;
    /* odometer over the multi blocks */
    int cnt[MAXR];
    int feasible = 1;
    for (int t = 0; t < nmulti; t++) {
      int b = multi[t], len = st->blen[b];
      int zcap = st->bpre[b] == 0 ? cap - 1 : cap;
      int s = (int)((par >> b) & 1);
      while (s <= len && (len - s > zcap)) s += 2;
      if (s > len || s > cap) { feasible = 0; break; }
      cnt[t] = s;
    }
    if (!feasible) continue;
    for (;;) {
      uint64_t r2 = row;
      for (int t = 0; t < nmulti; t++) {
        int b = multi[t];
        ones[b] = (uint8_t)cnt[t];
        if (cnt[t]) r2 |= ((cnt[t] >= 64 ? ~0ULL : ((1ULL << cnt[t]) - 1))) << st->bstart[b];
      }
      try_row(st, ctx, r2, ones);
      if (ctx->aborted) return;
      /* advance */
      int t = 0;
      for (; t < nmulti; t++) {
        int b = multi[t], len = st->blen[b];
        int zcap = st->bpre[b] == 0 ? cap - 1 : cap;
        int s = cnt[t] + 2;
        if (s <= len && s <= cap) { cnt[t] = s; break; }
        /* reset to the smallest admissible value */
        s = (int)((par >> b) & 1);
        while (s <= len && (len - s > zcap)) s += 2;
        cnt[t] = s;
      }
      if (t == nmulti) break;
    }
  }
}

static State *g_tasks;
static size_t g_ntasks, g_lo, g_hi;
static atomic_size_t g_next, g_finished;

typedef struct {
  uint8_t done;
  uint64_t nodes[MAXN + 1];
  uint64_t candidates[MAXN + 1];
  uint64_t solutions;
} TaskResult;
static TaskResult *g_results;

static void rebuild_cw(const State *st, uint64_t *cw) {
  cw[0] = 0;
  for (int i = 0; i < st->k; i++) {
    uint32_t span = (uint32_t)1 << i;
    for (uint32_t y = 0; y < span; y++) cw[y | span] = cw[y] ^ st->rows[i];
  }
}

/* One task = one subtree below a split-level state.  Its counters are stored only if the subtree was
 * searched to the end without hitting any budget or early-stop, so an interrupted run reports
 * strictly the tasks it finished completely. */
static void *worker(void *arg) {
  Ctx *ctx = arg;
  for (;;) {
    if (atomic_load(&stop_flag)) break;
    size_t i = atomic_fetch_add(&g_next, 1);
    if (i >= g_hi) break;
    memset(ctx->nodes, 0, sizeof ctx->nodes);
    memset(ctx->candidates, 0, sizeof ctx->candidates);
    ctx->solutions = 0;
    ctx->aborted = 0;
    rebuild_cw(&g_tasks[i], ctx->cw);
    search(&g_tasks[i], ctx);
    if (ctx->aborted || atomic_load(&any_budget_hit) || atomic_load(&found_stop)) {
      ctx->aborted_solutions += ctx->solutions;
      continue; /* interrupted: never mark done */
    }
    TaskResult *res = &g_results[i];
    memcpy(res->nodes, ctx->nodes, sizeof res->nodes);
    memcpy(res->candidates, ctx->candidates, sizeof res->candidates);
    res->solutions = ctx->solutions;
    res->done = 1;
    atomic_fetch_add(&g_finished, 1);
  }
  return NULL;
}

/* Replay: does the canonical path of a known decomposition pass every test? */
static int replay(const uint64_t *cols, int rr) {
  if (rr != R) { fprintf(stderr, "replay: %d columns but R = %d\n", rr, R); return -1; }
  uint64_t limit = 1ULL << n;
  for (int j = 0; j < R; j++) {
    if (cols[j] == 0 || cols[j] >= limit) return 0;
  }
  /* sort columns in decreasing lexicographic order, row 0 most significant */
  uint32_t key[MAXR];
  for (int j = 0; j < R; j++) {
    uint32_t v = 0;
    for (int a = 0; a < n; a++) v |= (uint32_t)(((cols[j] >> a) & 1ULL) << (n - 1 - a));
    key[j] = v;
  }
  for (int i = 0; i < R; i++)
    for (int j = i + 1; j < R; j++)
      if (key[j] > key[i]) { uint32_t t = key[i]; key[i] = key[j]; key[j] = t; }
  uint64_t rows[MAXN] = {0};
  for (int a = 0; a < n; a++) {
    for (int j = 0; j < R; j++)
      if ((key[j] >> (n - 1 - a)) & 1) rows[a] |= 1ULL << j;
  }
  if (!verify_solution(rows)) return 0;
  uint32_t size = (uint32_t)1 << n;
  uint64_t *cw = calloc(size, sizeof(uint64_t));
  if (!cw) die("out of memory");
  for (int i = 0; i < n; i++) {
    uint32_t span = (uint32_t)1 << i;
    for (uint32_t y = 0; y < span; y++) cw[y | span] = cw[y] ^ rows[i];
  }
  int ok = 1;
  for (uint32_t x = 1; x < size; x++) {
    int w = __builtin_popcountll(cw[x]);
    if (w < win_lo[x] || w > win_hi[x]) { ok = 0; break; }
  }
  if (ok && half_first && 2 * __builtin_popcountll(rows[0]) > R + 1) ok = 0;
  for (int q = 0; ok && q < n_ord; q++) {
    int wp = __builtin_popcountll(cw[ord_p[q]]);
    int wx = __builtin_popcountll(cw[ord_x[q]]);
    if (R + 1 - wp < wp) wp = R + 1 - wp;
    if (R + 1 - wx < wx) wx = R + 1 - wx;
    if (wp > wx) ok = 0;
  }
  free(cw);
  return ok ? 2 : 1;
}

static long long parse_ll_arg(const char *s, const char *name) {
  if (!s || !*s) die(name);
  errno = 0;
  char *end = NULL;
  long long v = strtoll(s, &end, 10);
  if (errno == ERANGE || end == s || *end != '\0') die(name);
  return v;
}

static int parse_int_arg(const char *s, const char *name) {
  long long v = parse_ll_arg(s, name);
  if (v < INT_MIN || v > INT_MAX) die(name);
  return (int)v;
}

int main(int argc, char **argv) {
  if (argc < 3)
    die("usage: tcount_exhaust FILE R [threads=1] [split_level=3] [max_print=4] [first_only=0] [task_lo=0] [task_hi=-1] [budget_sec=0] [budget_nodes=0]");
  size_t input_len = 0;
  uint8_t *input_buf = read_entire_file(argv[1], &input_len);
  char input_sha256[65];
  sha256_hex(input_buf, input_len, input_sha256);
  FILE *f = fmemopen(input_buf, input_len, "r");
  if (!f) { free(input_buf); die("fmemopen failed"); }
  R = parse_int_arg(argv[2], "invalid R");
  int threads = argc > 3 ? parse_int_arg(argv[3], "invalid threads") : 1;
  int split = argc > 4 ? parse_int_arg(argv[4], "invalid split_level") : 3;
  if (argc > 5) max_print = parse_int_arg(argv[5], "invalid max_print");
  if (argc > 6) first_only = parse_int_arg(argv[6], "invalid first_only");
  long long task_lo = argc > 7 ? parse_ll_arg(argv[7], "invalid task_lo") : 0;
  long long task_hi = argc > 8 ? parse_ll_arg(argv[8], "invalid task_hi") : -1;
  long long budget = argc > 9 ? parse_ll_arg(argv[9], "invalid budget_sec") : 0;
  long long budget_nodes_arg = argc > 10 ? parse_ll_arg(argv[10], "invalid budget_nodes") : 0;
  if (max_print < 0) die("max_print must be non-negative");
  if (first_only != 0 && first_only != 1) die("first_only must be 0 or 1");
  if (task_lo < 0) die("task_lo must be non-negative");
  if (budget < 0 || budget > LLONG_MAX / 1000LL) die("budget_sec out of range");
  if (budget_nodes_arg < 0) die("budget_nodes must be non-negative");
  g_budget_ms = budget * 1000LL;
  g_budget_nodes = (uint64_t)budget_nodes_arg;
  int t;
  if (fscanf(f, "%d %d", &n, &t) != 2) die("bad header");
  if (n < 1 || n > MAXN) die("n out of range");
  if (t < 0) die("t must be non-negative");
  if (R < 1 || R > MAXR) die("R out of range");
  if (threads < 0 || threads > 256) die("threads out of range");
  for (int i = 0; i < t; i++) {
    int a, b, c;
    if (fscanf(f, "%d %d %d", &a, &b, &c) != 3) die("bad triple");
    if (!(0 <= a && a < b && b < c && c < n)) die("triples must satisfy 0 <= a < b < c < n");
    if (S3[a][b][c]) die("repeated triple");
    int p[3] = {a, b, c};
    for (int u = 0; u < 3; u++)
      for (int v = 0; v < 3; v++)
        for (int w = 0; w < 3; w++)
          if (u != v && v != w && u != w) S3[p[u]][p[v]][p[w]] = 1;
    Sa[a][b] |= 1u << c; Sa[b][a] |= 1u << c;
    Sa[a][c] |= 1u << b; Sa[c][a] |= 1u << b;
    Sa[b][c] |= 1u << a; Sa[c][b] |= 1u << a;
  }
  char word[32];
  int have_replay = 0, rr = 0;
  uint64_t rcols[MAXR];
  while (fscanf(f, "%31s", word) == 1) {
    if (strcmp(word, "replay") == 0) {
      if (fscanf(f, "%d", &rr) != 1 || rr < 1 || rr > MAXR) die("bad replay header");
      for (int j = 0; j < rr; j++) {
        unsigned long long tmp = 0;
        if (fscanf(f, "%llu", &tmp) != 1) die("bad replay column");
        rcols[j] = (uint64_t)tmp;
      }
      have_replay = 1;
    } else if (strcmp(word, "order") == 0) {
      int cnt;
      if (fscanf(f, "%d", &cnt) != 1 || cnt < 0 || n_ord + cnt > MAXORD) die("bad order header");
      for (int j = 0; j < cnt; j++) {
        uint32_t mp, mx;
        if (fscanf(f, "%u %u", &mp, &mx) != 2) die("bad order pair");
        if (!mp || !mx || mp >> n || mx >> n) die("order messages must be nonzero and below 2^n");
        uint32_t top = mp > mx ? mp : mx;
        ord_p[n_ord] = mp; ord_x[n_ord] = mx;
        ord_level[n_ord] = 31 - __builtin_clz(top);
        n_ord++;
      }
    } else if (strcmp(word, "halffirst") == 0) {
      half_first = 1;
    } else {
      die("unknown section in the input file");
    }
  }
  fclose(f);
  free(input_buf);

  uint32_t size = (uint32_t)1 << n;
  win_lo = malloc(size); win_hi = malloc(size);
  if (!win_lo || !win_hi) die("out of memory");
  win_lo[0] = 0; win_hi[0] = 0;
  for (uint32_t x = 1; x < size; x++) {
    int r = slice_rank(x);
    rank_hist[r]++;
    if (r < 2) die("the tensor is degenerate (a nonzero slice combination vanishes); reduce it first");
    int lo = r + 2, hi = R - 1 - r;
    win_lo[x] = (uint8_t)lo;
    win_hi[x] = (uint8_t)(hi < 0 ? 0 : hi);
    if (hi < lo) { win_lo[x] = 255; win_hi[x] = 0; }
  }

  int replay_result = -1;
  if (have_replay) replay_result = replay(rcols, rr);
  if (threads == 0) { /* replay and slice census only, no search */
    printf("{\"n\": %d, \"R\": %d, \"input_sha256\": \"%s\", \"threads\": 0, \"split_level\": 0, \"tasks\": 0, \"task_lo\": 0, \"task_hi\": 0, \"done_hi\": 0, \"first_only\": %d, \"order_constraints\": %d, \"half_first\": %d, \"budget_ms\": %lld, \"budget_nodes\": %llu, \"any_budget_hit\": false, \"complete\": false, \"slice_rank_histogram\": {",
           n, R, input_sha256, first_only, n_ord, half_first, g_budget_ms, (unsigned long long)g_budget_nodes);
    int firstq = 1;
    for (int r = 0; r <= n; r++)
      if (rank_hist[r]) { printf("%s\"%d\": %d", firstq ? "" : ", ", r, rank_hist[r]); firstq = 0; }
    printf("}, \"root_nodes_per_level\": [], \"root_candidates_per_level\": [], \"task_nodes_per_level\": [], \"task_candidates_per_level\": [], \"solutions\": 0, \"solutions_in_any_finished_task\": 0, \"replay\": %d, \"elapsed_ms\": 0, \"examples\": []}\n", replay_result);
    return 0;
  }

  struct timespec t0, t1;
  clock_gettime(CLOCK_MONOTONIC, &t0);
  g_t0 = t0;
  /* Phase 1 (one thread): every state with split_level rows, in a fixed order. */
  Ctx root;
  memset(&root, 0, sizeof root);
  root.cw = calloc(size, sizeof(uint64_t));
  if (split < 1) split = 1;
  if (split > n - 1) split = n - 1;
  root.split = split;
  root.tasks = malloc(1024 * sizeof(State));
  root.captasks = 1024;
  State init;
  memset(&init, 0, sizeof init);
  init.k = 0; init.nb = 1; init.bstart[0] = 0; init.blen[0] = (uint8_t)R; init.bpre[0] = 0;
  root.nodes[0] = 1;
  search(&init, &root);
  g_tasks = root.tasks; g_ntasks = root.ntasks;
  if (task_lo < 0) die("task_lo must be non-negative");
  if ((size_t)task_lo > g_ntasks) task_lo = (long long)g_ntasks;
  if (task_hi < 0 || (size_t)task_hi > g_ntasks) task_hi = (long long)g_ntasks;
  if (task_hi < task_lo) task_hi = task_lo;
  g_lo = (size_t)task_lo; g_hi = (size_t)task_hi;
  g_results = calloc(g_ntasks ? g_ntasks : 1, sizeof(TaskResult));
  if (!g_results) die("out of memory");
  atomic_store(&g_next, g_lo);
  atomic_store(&g_finished, 0);
  /* Phase 2: the subtrees task_lo .. task_hi - 1. */
  Ctx *ctxs = calloc((size_t)threads, sizeof(Ctx));
  pthread_t *tids = calloc((size_t)threads, sizeof(pthread_t));
  for (int i = 0; i < threads; i++) {
    ctxs[i].cw = calloc(size, sizeof(uint64_t));
    ctxs[i].split = -1;
    pthread_create(&tids[i], NULL, worker, &ctxs[i]);
  }
  size_t want = g_hi - g_lo;
  long last_report = 0;
  for (;;) {
    size_t fin = atomic_load(&g_finished);
    if (fin >= want || atomic_load(&stop_flag)) break;
    struct timespec nap = {0, 50000000L};
    nanosleep(&nap, NULL);
    clock_gettime(CLOCK_MONOTONIC, &t1);
    long long el_ms = (long long)(t1.tv_sec - t0.tv_sec) * 1000LL +
                      (long long)(t1.tv_nsec - t0.tv_nsec) / 1000000LL;
    long el = (long)(el_ms / 1000LL);
    if (el - last_report >= 30) {
      last_report = el;
      fprintf(stderr, "[tcount_exhaust] R=%d tasks finished %zu / %zu (range %zu..%zu of %zu) after %ld s\n",
              R, atomic_load(&g_finished), want, g_lo, g_hi, g_ntasks, el);
    }
    if (g_budget_ms > 0 && el_ms >= g_budget_ms) {
      atomic_store(&any_budget_hit, 1);
      atomic_store(&stop_flag, 1);
    }
  }
  for (int i = 0; i < threads; i++) pthread_join(tids[i], NULL);
  clock_gettime(CLOCK_MONOTONIC, &t1);
  long ms = (long)((t1.tv_sec - t0.tv_sec) * 1000 + (t1.tv_nsec - t0.tv_nsec) / 1000000);

  /* Totals over the finished prefix task_lo .. done_hi - 1 only. */
  size_t done_hi = g_lo;
  while (done_hi < g_hi && g_results[done_hi].done) done_hi++;
  uint64_t nodes[MAXN + 1] = {0}, cands[MAXN + 1] = {0}, sols = 0, sols_any = root.solutions;
  for (size_t i = g_lo; i < done_hi; i++) {
    sols += g_results[i].solutions;
    for (int k = 0; k <= n; k++) { nodes[k] += g_results[i].nodes[k]; cands[k] += g_results[i].candidates[k]; }
  }
  for (size_t i = g_lo; i < g_hi; i++)
    if (g_results[i].done) sols_any += g_results[i].solutions;
  sols += root.solutions; /* only possible when split_level = n - 1 was clamped; kept for completeness */
  int hit_budget = atomic_load(&any_budget_hit) != 0;
  int hit_found_stop = atomic_load(&found_stop) != 0;
  uint64_t sols_aborted = 0;
  for (int i = 0; i < threads; i++) sols_aborted += ctxs[i].aborted_solutions;
  uint64_t sols_total = sols_any + sols_aborted;
  if (first_only && hit_found_stop) sols += sols_aborted;
  int complete = (!root.aborted && !hit_budget && !hit_found_stop &&
                  g_lo == 0 && g_hi == g_ntasks && done_hi == g_ntasks &&
                  (first_only == 0 || sols_total == 0));
  printf("{\"n\": %d, \"R\": %d, \"input_sha256\": \"%s\", \"threads\": %d, \"split_level\": %d, \"tasks\": %zu, \"task_lo\": %zu, \"task_hi\": %zu, \"done_hi\": %zu, \"first_only\": %d,\n",
         n, R, input_sha256, threads, split, g_ntasks, g_lo, g_hi, done_hi, first_only);
  printf(" \"budget_ms\": %lld, \"budget_nodes\": %llu, \"any_budget_hit\": %s,\n",
         g_budget_ms, (unsigned long long)g_budget_nodes, hit_budget ? "true" : "false");
  printf(" \"complete\": %s,\n", complete ? "true" : "false");
  printf(" \"order_constraints\": %d, \"half_first\": %d,\n", n_ord, half_first);
  printf(" \"slice_rank_histogram\": {");
  int firstp = 1;
  for (int r = 0; r <= n; r++)
    if (rank_hist[r]) { printf("%s\"%d\": %d", firstp ? "" : ", ", r, rank_hist[r]); firstp = 0; }
  printf("},\n \"root_nodes_per_level\": [");
  for (int k = 0; k <= n; k++) printf("%s%llu", k ? ", " : "", (unsigned long long)root.nodes[k]);
  printf("],\n \"root_candidates_per_level\": [");
  for (int k = 0; k < n; k++) printf("%s%llu", k ? ", " : "", (unsigned long long)root.candidates[k]);
  printf("],\n \"task_nodes_per_level\": [");
  for (int k = 0; k <= n; k++) printf("%s%llu", k ? ", " : "", (unsigned long long)nodes[k]);
  printf("],\n \"task_candidates_per_level\": [");
  for (int k = 0; k < n; k++) printf("%s%llu", k ? ", " : "", (unsigned long long)cands[k]);
  printf("],\n \"solutions\": %llu,\n \"solutions_in_any_finished_task\": %llu,\n \"replay\": %d,\n \"elapsed_ms\": %ld,\n \"examples\": [",
         (unsigned long long)sols, (unsigned long long)sols_any, replay_result, ms);
  int printed = 0;
  for (int i = -1; i < threads && printed < max_print; i++) {
    Ctx *c = i < 0 ? &root : &ctxs[i];
    for (uint64_t s2 = 0; s2 < c->nprinted && printed < max_print; s2++) {
      printf("%s[", printed ? ", " : "");
      for (int j = 0; j < R; j++) {
        uint32_t v = 0;
        for (int a = 0; a < n; a++) v |= (uint32_t)((c->printed[s2][a] >> j) & 1) << a;
        printf("%s%u", j ? ", " : "", v);
      }
      printf("]");
      printed++;
    }
  }
  printf("]}\n");
  return 0;
}
