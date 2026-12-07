"""Symmetry-adapted block structure for the NPA hierarchy of the K_n colouring game (exact parts).

Notation as in ``qc_lab.coloring_game``.  U is the *redundant* NPA basis of a level (words with letters
(x, a), a in [m], no two adjacent letters of one party with the same input), C the canonical basis
(colours a < m - 1), T the integer |C| x |U| matrix of canonical expansions (u = sum_i T_iu c_i as
operators).  The group G = S_n x S_m x Z_2 permutes U (permutation matrices P_g, a left action).

An invariant Gram matrix on C is G_C = T E T^T with E = sum_O g_O E_O, E_O the 0/1 indicator of an
orbit O of unordered pairs {u, v} of U.  Its sum of squares is sum_O g_O Pol_O with
Pol_O = sum_{(u, v) in O, both orders} canonical(u^dagger v).

Block criterion (used by the verifier).  Z = image of T^T is a P-invariant subspace of Q^U and
c^T G_C c = (T^T c)^T E (T^T c), so G_C >= 0 iff the invariant form E is >= 0 on Z.  For every
irreducible representation rho of G pick a primitive idempotent e_rho of Q[G] (here: products of Young
symmetrizers of S_n and S_m and (1 +- swap)/2).  On Z ~ sum_rho V_rho (x) C^{m_rho} (orthogonal sum,
P orthogonal) the form is sum_rho I (x) E_rho and e_rho acts as |a><b| (x) I with <b|a> = 1, so the
restriction of E to e_rho Z = |a> (x) C^{m_rho} is ||a||^2 E_rho.  Hence

    G_C >= 0  iff  for every rho:  W_rho^T E W_rho >= 0,

where the columns of W_rho form a basis of e_rho Z (dimension m_rho).  The verifier checks
dim(e_rho Z) by exact rank and the count sum_rho dim(rho) * rank(W_rho) = |C|, which can only hold
when every W_rho spans the whole of e_rho Z (rank(W_rho) <= m_rho and sum_rho dim(rho) m_rho = |C|).
"""

from __future__ import annotations

import itertools
import math
import random
from fractions import Fraction

import numpy as np

from qc_lab.coloring_game import ONE, concat_reduce, expand, game_polynomial, ldl_psd_integer, poly_add, scale_to_integers

LEVEL_TYPES = {
    "1+AB": [(0, 0), (1, 0), (0, 1), (1, 1)],
    "2": [(0, 0), (1, 0), (0, 1), (1, 1), (2, 0), (0, 2)],
    "1+AB+AAB": [(0, 0), (1, 0), (0, 1), (1, 1), (2, 1), (1, 2)],
    "2+AAB": [(0, 0), (1, 0), (0, 1), (1, 1), (2, 0), (0, 2), (2, 1), (1, 2)],
    "3": [(0, 0), (1, 0), (0, 1), (1, 1), (2, 0), (0, 2), (2, 1), (1, 2), (3, 0), (0, 3)],
}


def words_of_length(n: int, colours: int, length: int) -> list[tuple]:
    """Reduced words of one party with exactly `length` letters (x, a), a < colours, frontier order."""
    letters = [(x, a) for x in range(n) for a in range(colours)]
    frontier: list[tuple] = [()]
    for _ in range(length):
        frontier = [w + (ell,) for w in frontier for ell in letters if not (w and w[-1][0] == ell[0])]
    return frontier


def level_words(n: int, m: int, level: str, redundant: bool) -> list[tuple]:
    """NPA basis of a level: canonical (colours < m - 1) or redundant (all m colours).

    For the levels '1+AB', '2' and '1+AB+AAB' the canonical list equals ``npa_basis`` and the redundant
    list equals ``redundant_basis`` of ``qc_lab.coloring_game`` (same order)."""
    k = m if redundant else m - 1
    out = []
    for la, lb in LEVEL_TYPES[level]:
        WA, WB = words_of_length(n, k, la), words_of_length(n, k, lb)
        out += [(u, v) for u in WA for v in WB]
    return out


def act_word(g, w):
    sigma, tau, s = g
    al = tuple((sigma[x], tau[a]) for x, a in w[0])
    bl = tuple((sigma[y], tau[b]) for y, b in w[1])
    return (bl, al) if s else (al, bl)


def red_product(u, v):
    """u^dagger v for redundant words (projector letters are Hermitian): a redundant word or None."""
    a = concat_reduce(tuple(reversed(u[0])), v[0])
    if a is None:
        return None
    b = concat_reduce(tuple(reversed(u[1])), v[1])
    if b is None:
        return None
    return (a, b)


# ----------------------------------------------------------------------------------------------
# permutations, Young symmetrizers
# ----------------------------------------------------------------------------------------------


def perm_sign(p) -> int:
    s, seen = 1, set()
    for i in range(len(p)):
        if i in seen:
            continue
        j, L = i, 0
        while j not in seen:
            seen.add(j)
            j = p[j]
            L += 1
        if L % 2 == 0:
            s = -s
    return s


def partitions(k: int, maxpart: int | None = None):
    maxpart = k if maxpart is None else maxpart
    if k == 0:
        yield ()
        return
    for first in range(min(k, maxpart), 0, -1):
        for rest in partitions(k - first, first):
            yield (first,) + rest


def hook_dimension(lam) -> int:
    k = sum(lam)
    conj = [sum(1 for r in lam if r > j) for j in range(lam[0])] if lam else []
    hooks = 1
    for i, r in enumerate(lam):
        for j in range(r):
            hooks *= (r - j - 1) + (conj[j] - i - 1) + 1
    return math.factorial(k) // hooks


def subgroup_of_blocks(k: int, blocks: list[list[int]]):
    """All permutations of range(k) that permute each block among itself."""
    pieces = [list(itertools.permutations(b)) for b in blocks]
    for choice in itertools.product(*pieces):
        p = list(range(k))
        for b, img in zip(blocks, choice):
            for src, dst in zip(b, img):
                p[src] = dst
        yield tuple(p)


def young_groups(lam):
    """Row group and column group of the row-reading tableau of shape lam (rows filled 0, 1, 2, ...)."""
    k = sum(lam)
    rows, c = [], 0
    for r in lam:
        rows.append(list(range(c, c + r)))
        c += r
    cols = [[rows[i][j] for i in range(len(rows)) if len(rows[i]) > j] for j in range(lam[0])]
    R = list(subgroup_of_blocks(k, rows))
    C = list(subgroup_of_blocks(k, cols))
    return R, C


def irreps(n: int, m: int):
    """Irreducible representations of S_n x S_m x Z_2 as (lambda, mu, s), with their dimensions."""
    out = []
    for lam in partitions(n):
        for mu in partitions(m):
            for s in (0, 1):
                out.append(((lam, mu, s), hook_dimension(lam) * hook_dimension(mu)))
    return out


class WordPerms:
    """Permutation arrays of group elements on a word list (cached)."""

    def __init__(self, n: int, m: int, words: list[tuple]):
        self.n, self.m, self.words = n, m, words
        self.index = {w: i for i, w in enumerate(words)}
        self.cache: dict = {}

    def perm(self, g) -> np.ndarray:
        if g not in self.cache:
            self.cache[g] = np.array([self.index[act_word(g, w)] for w in self.words], dtype=np.int64)
        return self.cache[g]


INT_SAFE = 2**62


def apply_group_sum(WP: WordPerms, terms, X: np.ndarray) -> np.ndarray:
    """sum_g c_g P_g X for integer X (rows indexed by words); (P_g X)[g(u)] = X[u].

    For int64 input the result is exact: the sum has len(terms) terms with |c_g| = 1, so every partial
    sum is bounded by len(terms) * max|X|, which is checked against 2^62 before summing."""
    if X.dtype == np.int64:
        bound = len(terms) * max(abs(int(c)) for _, c in terms) * int(np.abs(X).max(initial=0))
        if bound >= INT_SAFE:
            raise OverflowError("group sum may leave the exact int64 range")
    out = np.zeros_like(X)
    for g, c in terms:
        p = WP.perm(g)
        out[p] += c * X
    return out


def apply_idempotent(WP: WordPerms, irrep, X: np.ndarray) -> np.ndarray:
    """Apply the (unnormalised) Young idempotent Y_lambda * Y_mu * (1 +- swap) to the columns of X.

    Y_lambda = (sum_{r in Row} r)(sum_{c in Col} sgn(c) c), applied as two group sums."""
    (lam, mu, s) = irrep
    n, m = WP.n, WP.m
    idn, idm = tuple(range(n)), tuple(range(m))
    X = apply_group_sum(WP, [((idn, idm, 0), 1), ((idn, idm, 1), -1 if s else 1)], X)
    R, C = young_groups(mu)
    X = apply_group_sum(WP, [((idn, c, 0), perm_sign(c)) for c in C], X)
    X = apply_group_sum(WP, [((idn, r, 0), 1) for r in R], X)
    R, C = young_groups(lam)
    X = apply_group_sum(WP, [((c, idm, 0), perm_sign(c)) for c in C], X)
    X = apply_group_sum(WP, [((r, idm, 0), 1) for r in R], X)
    return X


# ----------------------------------------------------------------------------------------------
# exact rank of integer matrices
# ----------------------------------------------------------------------------------------------


def integer_rank(rows: list[list[int]]) -> int:
    """Exact rank of an integer matrix (fraction-free Gaussian elimination, Python integers)."""
    M = [list(map(int, r)) for r in rows]
    if not M:
        return 0
    ncol = len(M[0])
    rank, prev = 0, 1
    for c in range(ncol):
        piv = next((i for i in range(rank, len(M)) if M[i][c] != 0), None)
        if piv is None:
            continue
        M[rank], M[piv] = M[piv], M[rank]
        p = M[rank][c]
        for i in range(rank + 1, len(M)):
            a = M[i][c]
            if a:
                Mi, Mr = M[i], M[rank]
                M[i] = [(p * Mi[j] - a * Mr[j]) // prev for j in range(ncol)]
            else:
                M[i] = [(p * v) // prev for v in M[i]]
        prev = p
        rank += 1
        if rank == len(M):
            break
    return rank


# ----------------------------------------------------------------------------------------------
# the structure of one level
# ----------------------------------------------------------------------------------------------


class LevelStructure:
    """Words, expansion matrix, pair orbits, orbit polynomials and block bases of one NPA level."""

    def __init__(self, n: int, m: int, level: str, seed: int = 20261201, log=None):
        self.n, self.m, self.level = n, m, level
        self.U = level_words(n, m, level, redundant=True)
        self.C = level_words(n, m, level, redundant=False)
        self.cidx = {c: i for i, c in enumerate(self.C)}
        self.uidx = {u: i for i, u in enumerate(self.U)}
        self.WP = WordPerms(n, m, self.U)
        self.seed = seed
        self.log = log or (lambda *a: None)
        self._build_T()
        self._build_orbits()

    # expansion matrix --------------------------------------------------------------------
    def _build_T(self):
        rows, cols, vals = [], [], []
        for j, u in enumerate(self.U):
            for mono, c in expand(u[0], u[1], self.m).items():
                rows.append(self.cidx[mono])
                cols.append(j)
                vals.append(int(c))
        self.T_entries = (np.array(rows), np.array(cols), np.array(vals, dtype=np.int64))
        TT = np.zeros((len(self.U), len(self.C)), dtype=np.int64)
        TT[self.T_entries[1], self.T_entries[0]] = self.T_entries[2]
        self.TT = TT  # T^T, |U| x |C|

    # orbits of unordered pairs ------------------------------------------------------------
    def _build_orbits(self):
        n, m = self.n, self.m
        G = [(s, t, w) for s in itertools.permutations(range(n)) for t in itertools.permutations(range(m)) for w in (0, 1)]
        self.group_order = len(G)
        P = np.array([self.WP.perm(g) for g in G])  # |G| x |U|
        nU = len(self.U)
        # word orbits: representative = minimum index of the orbit; g_to_rep maps a word to it
        rep = P.min(axis=0)
        g_to = P.argmin(axis=0)  # index of a group element with g(u) = rep(u)
        self.word_orbit_rep = rep
        # stabiliser orbit labels on U for each representative
        lab = {}
        for r in np.unique(rep):
            stab = np.nonzero(P[:, r] == r)[0]
            lab[r] = P[stab].min(axis=0)
        # key of an ordered pair (i, j): (rep(i), lab_rep(i)[g_i(j)]) as one integer
        keys = np.empty((nU, nU), dtype=np.int64)
        for i in range(nU):
            r = rep[i]
            gi = P[g_to[i]]
            keys[i] = r * nU + lab[r][gi]
        ukeys = np.minimum(keys, keys.T)
        iu, ju = np.triu_indices(nU)
        flat = ukeys[iu, ju]
        uniq, inv = np.unique(flat, return_inverse=True)
        self.n_orbits = len(uniq)
        self.pair_i, self.pair_j, self.pair_orbit = iu, ju, inv  # unordered pairs i <= j
        orbit_full = np.empty((nU, nU), dtype=np.int64)
        orbit_full[iu, ju] = inv
        orbit_full[ju, iu] = inv
        self.orbit_full = orbit_full
        self.log(f"[structure] (n,m)=({n},{m}) level {self.level}: |U|={nU} |C|={len(self.C)} |G|={len(G)} pair orbits={self.n_orbits}")

    # orbit polynomials --------------------------------------------------------------------
    def pairs_of_orbits(self):
        """(order, bounds): the unordered pairs of orbit o are order[bounds[o]:bounds[o + 1]] (indices into
        pair_i / pair_j)."""
        if not hasattr(self, "_porder"):
            order = np.argsort(self.pair_orbit, kind="stable")
            bounds = np.searchsorted(self.pair_orbit[order], np.arange(self.n_orbits + 1))
            self._porder = (order, bounds)
        return self._porder

    def party_expansion(self, word):
        """Canonical expansion of a reduced one-party word (all colours) as a list of (canonical word, int)."""
        cache = self.__dict__.setdefault("_pexp", {})
        if word not in cache:
            cache[word] = list(expand(word, (), self.m).items())
            cache[word] = [(k[0], v) for k, v in cache[word]]
        return cache[word]

    def orbit_polynomial(self, o: int) -> dict:
        """Pol_O = sum over the pairs (u, v) of the orbit, both orders, of canonical(u^dagger v)."""
        cache = self.__dict__.setdefault("_polc", {})
        if o in cache:
            return cache[o]
        order, bounds = self.pairs_of_orbits()
        U = self.U
        words: dict = {}
        for t in order[bounds[o] : bounds[o + 1]].tolist():
            i, j = int(self.pair_i[t]), int(self.pair_j[t])
            for a, b in ((i, j), (j, i)) if i != j else ((i, j),):
                w = red_product(U[a], U[b])
                if w is not None:
                    words[w] = words.get(w, 0) + 1
        pol: dict = {}
        for (wa, wb), c in words.items():
            ea, eb = self.party_expansion(wa), self.party_expansion(wb)
            for ka, va in ea:
                cva = c * va
                for kb, vb in eb:
                    key = (ka, kb)
                    pol[key] = pol.get(key, 0) + cva * vb
        pol = {k: v for k, v in pol.items() if v != 0}
        cache[o] = pol
        return pol

    def orbit_polynomials(self, orbits=None):
        """Pol_O as dicts {canonical monomial: integer} for the given orbits (default: all)."""
        orbits = range(self.n_orbits) if orbits is None else orbits
        return [self.orbit_polynomial(int(o)) for o in orbits]

    # block bases ----------------------------------------------------------------------------
    def block_bases(self, extra: int = 4):
        """For every irrep rho: integer matrix W_rho (|U| x m_rho) whose columns span e_rho Z, Z = Im T^T.

        Columns: e_rho applied to random integer combinations of the columns of T^T, then a maximal
        independent subset (chosen numerically, rank confirmed exactly)."""
        if hasattr(self, "_blocks"):
            return self._blocks
        rng = np.random.default_rng(self.seed)
        nC = len(self.C)
        out = []
        total = 0
        for irr, dim in irreps(self.n, self.m):
            k = 8
            while True:
                R = rng.integers(-2, 3, size=(nC, k))
                Z = self.TT @ R
                X = apply_idempotent(self.WP, irr, Z)
                Xf = X.astype(float)
                if not np.any(Xf):
                    r = 0
                    break
                sv = np.linalg.svd(Xf, compute_uv=False)
                r = int((sv > 1e-9 * sv[0]).sum())
                if r + extra <= k:
                    break
                k *= 2
            if r == 0:
                continue
            from scipy.linalg import qr

            _, _, piv = qr(Xf, pivoting=True, mode="economic")
            W = X[:, sorted(piv[:r])]
            out.append({"irrep": irr, "dim": dim, "W": W})
            total += dim * r
        self._blocks = out
        self.block_count_check = total
        self.log(f"[blocks] {len(out)} nonzero blocks, sizes {sorted([b['W'].shape[1] for b in out], reverse=True)}; sum dim*mult = {total} (|C| = {nC})")
        return out

    def block_coefficients(self):
        """For every block: integer array (n_orbits, k, k) with C[O] = W^T E_O W (E_O symmetric indicator)."""
        if hasattr(self, "_bcoef"):
            return self._bcoef
        out = []
        iu, ju, po = self.pair_i, self.pair_j, self.pair_orbit
        order = np.argsort(po, kind="stable")
        bounds = np.searchsorted(po[order], np.arange(self.n_orbits + 1))
        for b in self.block_bases():
            W = b["W"].astype(np.int64)
            k = W.shape[1]
            coef = np.zeros((self.n_orbits, k, k), dtype=np.int64)
            for o in range(self.n_orbits):
                sel = order[bounds[o] : bounds[o + 1]]
                I, J = iu[sel], ju[sel]
                M = W[I].T @ W[J]
                offd = I != J
                if offd.any():
                    M = M + W[J[offd]].T @ W[I[offd]]
                coef[o] = M
            out.append(coef)
        self._bcoef = out
        return out


def gram_E_from_params(S: LevelStructure, params) -> list[list[Fraction]]:
    """E = sum_O g_O E_O on U (exact Fractions, |U| x |U|)."""
    g = [Fraction(v) for v in params]
    nU = len(S.U)
    of = S.orbit_full
    return [[g[of[i, j]] for j in range(nU)] for i in range(nU)]


# ----------------------------------------------------------------------------------------------
# deterministic block bases and exact verification of block certificates
# ----------------------------------------------------------------------------------------------

PRIME = 2147483647  # 2^31 - 1


def modular_rank(M: np.ndarray, prime: int = PRIME) -> int:
    """Rank of an integer matrix modulo a prime (a lower bound of its rank over Q)."""
    A = np.mod(np.array(M, dtype=object), prime).astype(np.int64)
    rows, cols = A.shape
    r = 0
    for c in range(cols):
        if r == rows:
            break
        nz = np.nonzero(A[r:, c])[0]
        if len(nz) == 0:
            continue
        piv = r + nz[0]
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        inv = pow(int(A[r, c]), prime - 2, prime)
        A[r] = (A[r] * inv) % prime
        below = np.nonzero(A[r + 1 :, c])[0] + r + 1
        if len(below):
            f = A[below, c].copy()
            # entries are < 2^31, so every product is < 2^62 and stays inside int64
            A[below] = (A[below] - f[:, None] * A[r][None, :]) % prime
        r += 1
    return r


def block_W(S: "LevelStructure", irrep, cols) -> np.ndarray:
    """W = e_rho applied to the columns `cols` of T^T (exact integers)."""
    X = S.TT[:, list(cols)].astype(np.int64)
    W = apply_idempotent(S.WP, irrep, X)
    if np.abs(W).max(initial=0) >= 2**40:
        raise OverflowError("block basis entries too large for the int64 path")
    return W


def choose_block_columns(S: "LevelStructure"):
    """For every irrep: the canonical-word columns c (in increasing order) for which the vectors
    e_rho T^T[:, c] are linearly independent (greedy, numerical), with the block size."""
    from scipy.linalg import qr

    out = []
    allcols = list(range(len(S.C)))
    for irr, dim in irreps(S.n, S.m):
        W = block_W(S, irr, allcols)
        Wf = W.astype(float)
        if not np.any(Wf):
            continue
        sv = np.linalg.svd(Wf, compute_uv=False)
        r = int((sv > 1e-9 * sv[0]).sum())
        _, _, piv = qr(Wf, pivoting=True, mode="economic")
        cols = sorted(int(c) for c in piv[:r])
        out.append({"irrep": irr, "dim": dim, "cols": cols})
    return out


def block_coefficients_for(S: "LevelStructure", W: np.ndarray, orbits=None) -> np.ndarray:
    """Integer array (len(orbits), k, k): W^T E_O W for the given orbits O (default all; E_O symmetric 0/1 indicator)."""
    iu, ju = S.pair_i, S.pair_j
    order, bounds = S.pairs_of_orbits()
    orbits = list(range(S.n_orbits)) if orbits is None else [int(o) for o in orbits]
    k = W.shape[1]
    W = W.astype(np.int64)
    sizes = bounds[1:] - bounds[:-1]
    if 2 * int(sizes.max(initial=0)) * int(np.abs(W).max(initial=0)) ** 2 >= INT_SAFE:
        raise OverflowError("block coefficients may leave the exact int64 range")
    coef = np.zeros((len(orbits), k, k), dtype=np.int64)
    for t, o in enumerate(orbits):
        sel = order[bounds[o] : bounds[o + 1]]
        I, J = iu[sel], ju[sel]
        M = W[I].T @ W[J]
        offd = I != J
        if offd.any():
            M = M + W[J[offd]].T @ W[I[offd]]
        coef[t] = M
    return coef


def exact_block(coef: np.ndarray, params_int: list[int]) -> list[list[int]]:
    """sum_O params_int[O] * coef[O] with Python integers (no overflow)."""
    k = coef.shape[1]
    nz = [(o, c) for o, c in enumerate(params_int) if c != 0]
    out = [[0] * k for _ in range(k)]
    for i in range(k):
        for j in range(i, k):
            s = 0
            for o, c in nz:
                v = int(coef[o, i, j])
                if v:
                    s += c * v
            out[i][j] = s
            out[j][i] = s
    return out


def identity_difference(S: "LevelStructure", p, lam, params) -> dict:
    """sum_O g_O Pol_O - (lam - W_p) as a canonical polynomial (empty iff the identity holds exactly)."""
    acc: dict = {}
    for o, g in enumerate(params):
        g = Fraction(g)
        if g == 0:
            continue
        for k, v in S.orbit_polynomial(o).items():
            acc[k] = acc.get(k, 0) + g * v
    target = poly_add({ONE: Fraction(lam)}, game_polynomial(S.n, S.m, Fraction(p)), -1)
    return poly_add({k: v for k, v in acc.items() if v != 0}, target, -1)


_STRUCT_CACHE: dict = {}


def structure(n: int, m: int, level: str) -> "LevelStructure":
    key = (n, m, level)
    if key not in _STRUCT_CACHE:
        _STRUCT_CACHE[key] = LevelStructure(n, m, level)
    return _STRUCT_CACHE[key]


def verify_block_certificate(cert: dict) -> dict:
    """Exact check of a block certificate: lam - W_p = sum_O g_O Pol_O (canonical expansions), and
    G_C = T E(g) T^T >= 0 through the blocks W_rho^T E(g) W_rho (exact integer LDL^T), with the
    completeness count sum_rho dim(rho) * rank(W_rho) = |C| (ranks modulo 2^31 - 1, lower bounds)."""
    n, m, level = cert["n"], cert["m"], cert["level"]
    p, lam = Fraction(cert["p"]), Fraction(cert["lam"])
    S = structure(n, m, level)
    out = {"n": n, "m": m, "p": str(p), "lam": str(lam), "level": level, "size": len(S.C), "orbit_parameters": S.n_orbits}
    params = [Fraction(v) for v in cert["orbit_parameters"]]
    if len(params) != S.n_orbits:
        out.update(ok=False, message=f"{len(params)} orbit parameters for {S.n_orbits} orbits")
        return out
    diff = identity_difference(S, p, lam, params)
    if diff:
        k = next(iter(diff))
        out.update(ok=False, message=f"identity fails at {len(diff)} monomials, e.g. {k}: {diff[k]}")
        return out
    L = 1
    for g in params:
        L = L * g.denominator // math.gcd(L, g.denominator)
    gi = [int(g * L) for g in params]
    # the orbit labelling is invariant under generators of the group, so E(g) is an invariant form
    nU = len(S.U)
    idn, idm = tuple(range(n)), tuple(range(m))
    gens = [((1, 0) + idn[2:], idm, 0), (idn[1:] + (0,), idm, 0), (idn, (1, 0) + idm[2:], 0), (idn, idm[1:] + (0,), 0), (idn, idm, 1)]
    for g in gens:
        pg = S.WP.perm(g)
        if not np.array_equal(S.orbit_full[np.ix_(pg, pg)], S.orbit_full):
            out.update(ok=False, message="orbit labelling is not invariant")
            return out
    if sorted(set(S.orbit_full.ravel().tolist())) != list(range(S.n_orbits)) or nU != S.orbit_full.shape[0]:
        out.update(ok=False, message="orbit labelling incomplete")
        return out
    count, blocks = 0, []
    labels = {str(irr): (irr, dim) for irr, dim in irreps(n, m)}
    names = [b["irrep"] for b in cert["blocks"]]
    if len(set(names)) != len(names) or any(nm not in labels for nm in names):
        out.update(ok=False, message="block irreps repeated or unknown")
        return out
    for b in cert["blocks"]:
        irr, dim = labels[b["irrep"]]
        W = block_W(S, irr, b["cols"])
        rk = modular_rank(W.T)
        if rk != len(b["cols"]):
            out.update(ok=False, message=f"block {b['irrep']}: columns not independent (rank {rk} of {len(b['cols'])})")
            return out
        count += dim * rk
        nzo = [o for o, c in enumerate(gi) if c != 0]
        Bm = exact_block(block_coefficients_for(S, W, nzo), [gi[o] for o in nzo])
        ok, msg, r = ldl_psd_integer(Bm)
        if not ok:
            out.update(ok=False, message=f"block {b['irrep']} not PSD: {msg}")
            return out
        blocks.append({"irrep": b["irrep"], "dim": dim, "size": len(b["cols"]), "rank": r})
    if count != len(S.C):
        out.update(ok=False, message=f"blocks cover {count} of {len(S.C)} dimensions")
        return out
    out["ok"] = True
    out["blocks"] = blocks
    out["gram_rank"] = sum(b["dim"] * b["rank"] for b in blocks)
    out["message"] = (f"identity exact; {len(blocks)} blocks PSD by exact LDL^T, sum dim*size = {count} = |C|, "
                      f"Gram rank {out['gram_rank']} of {len(S.C)}")
    return out
