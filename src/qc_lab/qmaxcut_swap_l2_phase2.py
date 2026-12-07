"""Pure-stdlib, zero-float exact rational verifier for Quantum MaxCut Swap-Level-2 Phase 2.

Closes Q21's exact classification problem at n = 9 (lambda_max = 48) via:
  1. Exact combinatorial theorem & exhaustive verification of the minimal forbidden complement
     antichain F_min = {K_{1,3}, P_4, 3K_2 + P_3, 2P_3 + K_2} (proving 3P_3 is strictly
     redundant because 2P_3 + K_2 subseteq 3P_3).
  2. Exact symbolic algebraic verification in Q[S_n] of edge-deletion anti-monotonicity:
         2 * (I - s_{ij}) = (I - s_{ij})^2  in Q[S_n],
     proving G subseteq H => L_2^{swap}(G) <= L_2^{swap}(H).
  3. 100% zero-float exact rational degree-2 swap-SOS upper certification on all four maximal
     boundary graphs K_9 - F (F in F_min):
       - Exact pivoted rational LDL^T on every block Q_{main, b} - eps_b * I >= 0;
       - Exact rational Gershgorin dominance sum_j |Delta_{b,ij}| <= eps_b proving
         Delta_b + eps_b * I >= 0, hence Q_b = (Q_{main,b} - eps_b I) + (Delta_b + eps_b I) >= 0;
       - Direct symbolic expansion of sum_{a,b} Q_{a,b} e_a e_b^* in Q[S_9] via exact
         permutation composition (zero precomputed unverified tables);
       - Exact equality in the faithful qubit swap quotient Q[S_9] / I_qubit via evaluation on
         W_4 (dim 126, containing every 2-row irreducible S^(9), S^(8,1), S^(7,2), S^(6,3), S^(5,4)
         by Young's rule, matching Bene Watts et al. Theorem 3.6 and Eq. (4.1)) and exact
         Aut(G)-Reynolds verification matching 48 * I - H_G entry-by-entry over Q.
         (Equality in the unquotiented group algebra Q[S_9] is impossible because the sign
         character satisfies chi(48 I - H_G) = 48 - 4|E(G)| < 0.)
  4. Combined with Q21's 13 exact non-complete + K_9 primal non-exactness certificates, this
     establishes unconditionally:
       - Theorem 1: A 9-vertex graph G with lambda_max(H_G) = 48 satisfies L_2^{swap}(G) > 48
         if and only if complement(G) is isomorphic to a subgraph of {2K_3, K_3 + 2K_2, 4K_2}
         (exactly K_9 plus the 13 non-complete graphs of Q21).
       - Corollary 1: e_min(9; lambda_max = 48) = 30 unconditionally, with unique inclusion-minimal
         witnesses {K_9 - 2K_3, K_9 - (K_3 + 2K_2), K_9 - 4K_2}.
"""

from __future__ import annotations

from fractions import Fraction
import itertools
import json
from math import gcd, lcm
from pathlib import Path
from typing import Any

from qc_lab.oracles import verify_exact_rational_psd
from qc_lab.qmaxcut_swap_l2 import (
    SwapBasisElement,
    build_b2_tilde_basis,
    build_hamiltonian_sz,
    build_weight_space,
    compose_perm,
    compute_pair_orbits,
    is_automorphism,
    normalize_edges,
    parse_fraction,
    perm_action_on_weight_space,
    swap_perm,
    verify_hamiltonian_upper_bound,
    verify_nonexactness_certificate,
)


EXPECTED_MINIMAL_FORBIDDEN_IDS: tuple[str, ...] = (
    "k9_minus_k13_sos",
    "k9_minus_p4_sos",
    "k9_minus_3k2_p3_sos",
    "k9_minus_2p3_k2_sos",
)

EXPECTED_BOUNDARY_SPECS: dict[str, tuple[str, list[tuple[int, int]]]] = {
    "k9_minus_k13_sos": ("K_{1,3}", [(0, 1), (0, 2), (0, 3)]),
    "k9_minus_p4_sos": ("P_4", [(0, 1), (1, 2), (2, 3)]),
    "k9_minus_3k2_p3_sos": ("3K_2 + P_3", [(0, 1), (2, 3), (4, 5), (6, 7), (7, 8)]),
    "k9_minus_2p3_k2_sos": ("2P_3 + K_2", [(0, 1), (1, 2), (3, 4), (4, 5), (6, 7)]),
}

K3_BRIDGE_K3_COMPLEMENT: list[tuple[int, int]] = [
    (0, 1), (1, 2), (0, 2), (3, 4), (4, 5), (3, 5), (2, 3),
]


def graphs_isomorphic(
    n: int,
    edges_a: list[tuple[int, int]],
    edges_b: list[tuple[int, int]],
) -> bool:
    """Exact graph isomorphism test on n vertices via subgraph embedding in both directions."""
    if len(edges_a) != len(edges_b):
        return False
    return has_subgraph_embedding(n, edges_a, n, edges_b) is not None


def exact_rational_nullity(matrix: list[list[Fraction]]) -> int:
    """Compute exact nullity (dim ker M) over Q via zero-float rational Gaussian elimination."""
    nrows = len(matrix)
    if nrows == 0:
        return 0
    ncols = len(matrix[0])
    mat = [row[:] for row in matrix]
    rank = 0
    for col in range(ncols):
        pivot = -1
        for r in range(rank, nrows):
            if mat[r][col] != 0:
                pivot = r
                break
        if pivot < 0:
            continue
        if pivot != rank:
            mat[rank], mat[pivot] = mat[pivot], mat[rank]
        piv_val = mat[rank][col]
        piv_row = mat[rank]
        for r in range(rank + 1, nrows):
            factor = mat[r][col]
            if factor == 0:
                continue
            scale = factor / piv_val
            row_r = mat[r]
            row_r[col] = Fraction(0)
            for c in range(col + 1, ncols):
                if piv_row[c] != 0:
                    row_r[c] -= scale * piv_row[c]
        rank += 1
    return ncols - rank


def verify_hamiltonian_exact_nullity(
    n: int,
    edges: list[tuple[int, int]],
    u_cert: Fraction,
) -> int:
    """Return exact dim ker(u_cert * I - H_G) on W_{floor(n/2)} over Q."""
    states, idx = build_weight_space(n)
    d = len(states)
    h_mat = build_hamiltonian_sz(n, edges, states, idx)
    shifted = [
        [u_cert - h_mat[i][j] if i == j else Fraction(-h_mat[i][j]) for j in range(d)]
        for i in range(d)
    ]
    return exact_rational_nullity(shifted)


def enumerate_generator_one_edge_deletion_classes() -> list[dict[str, Any]]:
    """Independently enumerate all 10 isomorphism classes of 1-edge deletions from the 3 minimal generators."""
    all_k9_edges = [(i, j) for i in range(9) for j in range(i + 1, 9)]
    generators = [
        ("2K_3", [(0, 1), (1, 2), (0, 2), (3, 4), (4, 5), (3, 5)]),
        ("K_3 + 2K_2", [(0, 1), (1, 2), (0, 2), (3, 4), (5, 6)]),
        ("4K_2", [(0, 1), (2, 3), (4, 5), (6, 7)]),
    ]
    classes: list[dict[str, Any]] = []
    for gen_name, gen_comp in generators:
        gen_set = set(gen_comp)
        for e in all_k9_edges:
            if e in gen_set:
                continue
            new_comp = sorted(gen_set | {e})
            matched = False
            for cls in classes:
                if graphs_isomorphic(9, cls["complement_edges"], new_comp):
                    cls["labeled_count"] += 1
                    matched = True
                    break
            if not matched:
                classes.append(
                    {
                        "generator": gen_name,
                        "complement_edges": new_comp,
                        "labeled_count": 1,
                    }
                )
    return classes


def _no_dup_object_pairs_hook(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for key, val in pairs:
        if key in out:
            raise ValueError(f"Duplicate JSON key: {key!r}")
        out[key] = val
    return out


def _reject_non_finite_constant(val: str) -> Any:
    raise ValueError(f"Non-finite JSON constant forbidden: {val!r}")


def _reject_float_literal(val: str) -> Any:
    raise ValueError(f"Floating-point JSON literal forbidden: {val!r}")


def reject_symlinks_in_path(path: Path) -> None:
    """Reject symlinks anywhere along `path`, including leading relative symlink components."""
    # Check every prefix of the raw path (catches leading relative symlinks like `sym/file.json`)
    raw_parts = path.parts
    if raw_parts:
        cur = Path(raw_parts[0])
        if cur.is_symlink():
            raise ValueError(f"Refusing symlink component in path: {cur}")
        for part in raw_parts[1:]:
            cur = cur / part
            if cur.is_symlink():
                raise ValueError(f"Refusing symlink component in path: {cur}")
    # Also check all ancestors of the non-resolved absolute path
    abs_path = Path.cwd() / path if not path.is_absolute() else path
    if abs_path.is_symlink():
        raise ValueError(f"Refusing symlink path: {abs_path}")
    for anc in abs_path.parents:
        if anc.is_symlink():
            raise ValueError(f"Refusing symlink ancestor in path: {anc}")


def load_json_strict_phase2(path: Path) -> Any:
    """Load UTF-8 LF-only JSON rejecting symlinks, CRLF, duplicate keys, NaN/Inf, and floats."""
    reject_symlinks_in_path(path)
    raw = path.read_bytes()
    if b"\r" in raw:
        raise ValueError(f"CRLF/CR line endings forbidden in {path}")
    return json.loads(
        raw.decode("utf-8"),
        object_pairs_hook=_no_dup_object_pairs_hook,
        parse_constant=_reject_non_finite_constant,
        parse_float=_reject_float_literal,
    )


def load_json_strict_allow_decimal(path: Path) -> Any:
    """Load UTF-8 LF-only JSON for diagnostic/prior-art metadata (rejects symlinks/CRLF/dups/NaN/Inf)."""
    reject_symlinks_in_path(path)
    raw = path.read_bytes()
    if b"\r" in raw:
        raise ValueError(f"CRLF/CR line endings forbidden in {path}")
    return json.loads(
        raw.decode("utf-8"),
        object_pairs_hook=_no_dup_object_pairs_hook,
        parse_constant=_reject_non_finite_constant,
        parse_float=_reject_float_literal,
    )


def invert_perm(perm: tuple[int, ...]) -> tuple[int, ...]:
    """Exact inverse permutation in S_n."""
    inv = [0] * len(perm)
    for x, y in enumerate(perm):
        inv[y] = x
    return tuple(inv)


def build_b2_tilde_group_algebra_elements(n: int) -> list[list[tuple[int, tuple[int, ...]]]]:
    """Build exact group-algebra representations of every basis element e_a in B_2_tilde subseteq Z[S_n].

    Each element is represented as a list of `(coeff, perm)` pairs in Z[S_n], matching the exact
    ordering of `qc_lab.qmaxcut_swap_l2.build_b2_tilde_basis(n)`:
      - "I": [(+1, id)]
      - "S": [(+1, (i j))] for 0 <= i < j < n
      - "D": [(+1, (i j)(k l))] for 0 <= i < j < n, i < k < l < n, {i, j} disjoint from {k, l}
      - "C": [(+1, (i j) o (i k)), (-1, (i k) o (i j))] for 0 <= i < j < k < n
    """
    id_p = tuple(range(n))
    out: list[list[tuple[int, tuple[int, ...]]]] = [[(1, id_p)]]
    for i in range(n):
        for j in range(i + 1, n):
            out.append([(1, swap_perm(n, i, j))])
    for i in range(n):
        for j in range(i + 1, n):
            s_ij = swap_perm(n, i, j)
            for k in range(i + 1, n):
                if k == j:
                    continue
                for l_v in range(k + 1, n):
                    if l_v == j:
                        continue
                    out.append([(1, compose_perm(s_ij, swap_perm(n, k, l_v)))])
    for i in range(n):
        for j in range(i + 1, n):
            s_ij = swap_perm(n, i, j)
            for k in range(j + 1, n):
                s_ik = swap_perm(n, i, k)
                out.append([(1, compose_perm(s_ij, s_ik)), (-1, compose_perm(s_ik, s_ij))])
    return out


def verify_degree1_edge_deletion_identity(n: int) -> tuple[bool, str]:
    """Verify directly in Z[S_n] that (I - s_{ij})^2 = 2 * (I - s_{ij}) for all 0 <= i < j < n.

    Because (I - s_{ij}) is Hermitian in C[S_n], 2*(I - s_{ij}) = (I - s_{ij})(I - s_{ij})^* is a
    degree-1 swap-SOS in Q[S_n] (and therefore in A_n = C[S_n]/I_n). Hence for any spanning
    subgraph G subseteq H, H_H - H_G = sum_{e in E(H)\\E(G)} (I - s_e)^2 is a degree-1 swap-SOS,
    proving L_2^{swap}(G) <= L_2^{swap}(H) unconditionally.
    """
    id_p = tuple(range(n))
    for i in range(n):
        for j in range(i + 1, n):
            s_ij = swap_perm(n, i, j)
            terms = [(1, id_p), (-1, s_ij)]
            prod: dict[tuple[int, ...], int] = {}
            for ca, pa in terms:
                for cb, pb in terms:
                    p = compose_perm(pa, invert_perm(pb))
                    prod[p] = prod.get(p, 0) + ca * cb
            expected = {id_p: 2, s_ij: -2}
            cleaned = {k: v for k, v in prod.items() if v != 0}
            if cleaned != expected:
                return False, f"(I - s_{{{i},{j}}})^2 mismatch in Z[S_{n}]: got {cleaned}"
    return True, f"Verified (I - s_e)^2 = 2(I - s_e) directly in Z[S_{n}] for all {n * (n - 1) // 2} edges"


def _is_connected_4(edges: list[tuple[int, int]]) -> bool:
    adj: list[list[int]] = [[] for _ in range(4)]
    for u, v in edges:
        adj[u].append(v)
        adj[v].append(u)
    seen = {0}
    stack = [0]
    while stack:
        cur = stack.pop()
        for nxt in adj[cur]:
            if nxt not in seen:
                seen.add(nxt)
                stack.append(nxt)
    return len(seen) == 4


def has_subgraph_embedding(
    n_big: int,
    big_edges: list[tuple[int, int]],
    n_small: int,
    small_edges: list[tuple[int, int]],
) -> tuple[int, ...] | None:
    """Return an explicit injective vertex map phi: V(small) -> V(big) embedding small into big, or None."""
    if len(small_edges) > len(big_edges) or n_small > n_big:
        return None
    big_set = {(min(u, v), max(u, v)) for u, v in big_edges}
    big_deg = [0] * n_big
    for u, v in big_set:
        big_deg[u] += 1
        big_deg[v] += 1

    small_set = [(min(u, v), max(u, v)) for u, v in small_edges]
    small_deg = [0] * n_small
    small_adj: list[list[int]] = [[] for _ in range(n_small)]
    for u, v in small_set:
        small_deg[u] += 1
        small_deg[v] += 1
        small_adj[u].append(v)
        small_adj[v].append(u)

    # Order small vertices by descending degree for fast exact backtracking
    order = sorted(range(n_small), key=lambda x: (-small_deg[x], x))
    mapping = [-1] * n_small
    used = [False] * n_big

    def backtrack(pos: int) -> bool:
        if pos == n_small:
            return True
        v_s = order[pos]
        need_d = small_deg[v_s]
        nbrs_mapped = [mapping[u_s] for u_s in small_adj[v_s] if mapping[u_s] != -1]
        for v_b in range(n_big):
            if used[v_b] or big_deg[v_b] < need_d:
                continue
            ok = True
            for u_b in nbrs_mapped:
                pair = (v_b, u_b) if v_b < u_b else (u_b, v_b)
                if pair not in big_set:
                    ok = False
                    break
            if not ok:
                continue
            mapping[v_s] = v_b
            used[v_b] = True
            if backtrack(pos + 1):
                return True
            used[v_b] = False
            mapping[v_s] = -1
        return False

    if backtrack(0):
        return tuple(mapping)
    return None


def verify_n9_complement_classification() -> dict[str, Any]:
    """Prove and exhaustively verify the exact minimal forbidden complement antichain F_min at n = 9.

    Verifies:
      1. Exhaustively over all 2^6 = 64 labeled 4-vertex graphs: every connected 4-vertex graph
         contains an explicit subgraph copy of K_{1,3} or P_4 (so by spanning-tree leaf deletion,
         every connected graph on >= 4 vertices contains K_{1,3} or P_4).
      2. Exhaustively over all 23 component multisets (n_K2, n_P3, n_K3) with 2*n_K2 + 3*(n_P3 + n_K3) <= 9:
         - Exactly 14 embed into {2K_3, K_3 + 2K_2, 4K_2} (K_9 + the 13 non-complete graphs of Q21).
         - All 9 remaining multisets contain an explicit copy of 3K_2 + P_3 or 2P_3 + K_2
           (including 3P_3, which strictly contains 2P_3 + K_2).
      3. F_min = {K_{1,3}, P_4, 3K_2 + P_3, 2P_3 + K_2} is an exact antichain under subgraph containment.
      4. Every single 1-edge deletion of the 3 generators {K_9 - 2K_3, K_9 - (K_3 + 2K_2), K_9 - 4K_2}
         has complement explicitly embedding at least one F in F_min.
    """
    k13_edges = [(0, 1), (0, 2), (0, 3)]
    p4_edges = [(0, 1), (1, 2), (2, 3)]
    fmin_defs: list[tuple[str, int, list[tuple[int, int]]]] = [
        ("K_{1,3}", 4, k13_edges),
        ("P_4", 4, p4_edges),
        ("3K_2 + P_3", 9, [(0, 1), (2, 3), (4, 5), (6, 7), (7, 8)]),
        ("2P_3 + K_2", 8, [(0, 1), (1, 2), (3, 4), (4, 5), (6, 7)]),
    ]

    # 1. Exhaustive check over all 64 labeled graphs on 4 vertices
    all_pairs_4 = [(i, j) for i in range(4) for j in range(i + 1, 4)]
    connected_4_count = 0
    for mask in range(1 << 6):
        g_edges = [all_pairs_4[b] for b in range(6) if (mask >> b) & 1]
        if not _is_connected_4(g_edges):
            continue
        connected_4_count += 1
        emb_k13 = has_subgraph_embedding(4, g_edges, 4, k13_edges)
        emb_p4 = has_subgraph_embedding(4, g_edges, 4, p4_edges)
        if emb_k13 is None and emb_p4 is None:
            return {
                "ok": False,
                "stage": "connected_4_check",
                "message": f"Connected 4-vertex graph {g_edges} embeds neither K_{{1,3}} nor P_4",
            }
    if connected_4_count != 38:
        return {
            "ok": False,
            "stage": "connected_4_count",
            "message": f"Expected 38 connected labeled 4-vertex graphs, got {connected_4_count}",
        }

    # 2. Exhaustive enumeration of all 23 component multisets (n_K2, n_P3, n_K3) on <= 9 vertices
    def build_multiset_edges(n_k2: int, n_p3: int, n_k3: int) -> list[tuple[int, int]]:
        edges_out: list[tuple[int, int]] = []
        v = 0
        for _ in range(n_k3):
            edges_out.extend([(v, v + 1), (v + 1, v + 2), (v, v + 2)])
            v += 3
        for _ in range(n_p3):
            edges_out.extend([(v, v + 1), (v + 1, v + 2)])
            v += 3
        for _ in range(n_k2):
            edges_out.append((v, v + 1))
            v += 2
        return edges_out

    generators_3 = [
        ("2K_3", build_multiset_edges(0, 0, 2)),
        ("K_3 + 2K_2", build_multiset_edges(2, 0, 1)),
        ("4K_2", build_multiset_edges(4, 0, 0)),
    ]

    in_family_multisets: list[tuple[int, int, int]] = []
    outside_multisets: list[dict[str, Any]] = []
    for n_k3 in range(4):
        for n_p3 in range(4 - n_k3):
            for n_k2 in range(5):
                if 2 * n_k2 + 3 * (n_p3 + n_k3) > 9:
                    continue
                m_edges = build_multiset_edges(n_k2, n_p3, n_k3)
                in_gen = any(
                    has_subgraph_embedding(9, gen_e, 9, m_edges) is not None
                    for _, gen_e in generators_3
                )
                if in_gen:
                    in_family_multisets.append((n_k2, n_p3, n_k3))
                else:
                    matched_f = [
                        fname
                        for fname, fn, fe in fmin_defs[2:]
                        if has_subgraph_embedding(9, m_edges, fn, fe) is not None
                    ]
                    if not matched_f:
                        return {
                            "ok": False,
                            "stage": "outside_multiset_cover",
                            "message": f"Multiset {(n_k2, n_p3, n_k3)} embeds neither 3K_2+P_3 nor 2P_3+K_2",
                        }
                    outside_multisets.append(
                        {
                            "multiset_k2_p3_k3": [n_k2, n_p3, n_k3],
                            "covered_by_fmin": matched_f,
                        }
                    )

    if len(in_family_multisets) != 14 or len(outside_multisets) != 9:
        return {
            "ok": False,
            "stage": "multiset_counts",
            "message": f"Expected 14 in-family and 9 outside multisets, got {len(in_family_multisets)} and {len(outside_multisets)}",
        }

    # Explicit verification that 3P_3 strictly contains 2P_3 + K_2
    edges_3p3 = build_multiset_edges(0, 3, 0)
    emb_2p3_k2_in_3p3 = has_subgraph_embedding(9, edges_3p3, 8, fmin_defs[3][2])
    if emb_2p3_k2_in_3p3 is None:
        return {"ok": False, "stage": "3p3_redundancy", "message": "2P_3 + K_2 failed to embed in 3P_3"}

    # 3. Verify F_min is an exact pairwise antichain
    for i, (ni, vi, ei) in enumerate(fmin_defs):
        for j, (nj, vj, ej) in enumerate(fmin_defs):
            if i == j:
                continue
            if has_subgraph_embedding(vj, ej, vi, ei) is not None:
                return {
                    "ok": False,
                    "stage": "antichain",
                    "message": f"F_min is not an antichain: {ni} embeds into {nj}",
                }

    # 4. Verify EVERY single 1-edge addition to {2K_3, K_3 + 2K_2, 4K_2} embeds some F in F_min
    all_k9_edges = [(i, j) for i in range(9) for j in range(i + 1, 9)]
    deletions_checked = 0
    for gname, gen_e in generators_3:
        gen_set = set(gen_e)
        for e in all_k9_edges:
            if e in gen_set:
                continue
            aug = gen_e + [e]
            deletions_checked += 1
            if not any(has_subgraph_embedding(9, aug, fn, fe) is not None for _, fn, fe in fmin_defs):
                return {
                    "ok": False,
                    "stage": "generator_deletion_cover",
                    "message": f"1-edge deletion {gname} + {e} does not embed any F in F_min",
                }

    return {
        "ok": True,
        "connected_labeled_4_graphs_verified": connected_4_count,
        "in_family_count": len(in_family_multisets),
        "outside_small_component_count": len(outside_multisets),
        "fmin_names": [x[0] for x in fmin_defs],
        "fmin_is_exact_antichain": True,
        "three_p3_contains_2p3_k2_embedding": list(emb_2p3_k2_in_3p3),
        "generator_one_edge_deletions_checked": deletions_checked,
        "outside_multisets": outside_multisets,
    }


def _expand_q_full_in_group_algebra_int(
    n: int,
    b2_alg: list[list[tuple[int, tuple[int, ...]]]],
    q_full_int: list[list[int]],
) -> dict[tuple[int, ...], int]:
    """Compute exact symbolic sum_{a, b} Q[a][b] * e_a * e_b^* directly in Z[S_n].

    Multiplies basis permutations directly via `compose_perm(p_a, invert_perm(p_b))` with zero
    precomputed unverified multiplication tables.
    """
    n_b2 = len(b2_alg)
    # Precompute e_b^* = sum c * inv(p) directly from b2_alg
    b2_adj: list[list[tuple[int, tuple[int, ...]]]] = [
        [(c, invert_perm(p)) for c, p in terms] for terms in b2_alg
    ]
    poly: dict[tuple[int, ...], int] = {}
    for a in range(n_b2):
        row_a = q_full_int[a]
        terms_a = b2_alg[a]
        for b in range(n_b2):
            q_ab = row_a[b]
            if q_ab == 0:
                continue
            terms_b_adj = b2_adj[b]
            for ca, pa in terms_a:
                for cb, pb_inv in terms_b_adj:
                    prod_p = compose_perm(pa, pb_inv)
                    val = q_ab * ca * cb
                    new_v = poly.get(prod_p, 0) + val
                    if new_v == 0:
                        if prod_p in poly:
                            del poly[prod_p]
                    else:
                        poly[prod_p] = new_v
    return poly


def _eval_group_algebra_on_weight_space_int(
    states: list[tuple[int, ...]],
    idx: dict[tuple[int, ...], int],
    poly: dict[tuple[int, ...], int],
) -> list[list[int]]:
    """Evaluate rho_0(sum_p c_p * p) directly on W_{floor(n/2)} over exact integers."""
    d = len(states)
    mat = [[0] * d for _ in range(d)]
    for perm, coeff in poly.items():
        if coeff == 0:
            continue
        act = perm_action_on_weight_space(states, idx, perm)
        for u in range(d):
            mat[act[u]][u] += coeff
    return mat


def verify_degree2_swap_sos_certificate(cert: dict[str, Any]) -> dict[str, Any]:
    """Run 100% zero-float, pure-stdlib exact rational verification of a degree-2 swap-SOS certificate.

    Certifies:
      1. Exact spectral bound lambda_max(H_G) = u_cert via exact rational LDL^T on (u_cert*I - H_G)
         and exact integer eigenvector check.
      2. For every block b:
           - Exact rational Gershgorin bound sum_j |Delta_{b,ij}| <= eps_b (so Delta_b + eps_b I >= 0).
           - Exact pivoted rational LDL^T on (Q_{main,b} - eps_b I) >= 0.
           - Together proving Q_b = Q_{main,b} + Delta_b >= 0 unconditionally over Q.
      3. Direct symbolic expansion of sum_b sum_{i,j} Q_{b,ij} f_{b,i} f_{b,j}^* in Q[S_n] using
         exact permutation composition (zero precomputed unverified tables).
      4. Faithful evaluation on W_{floor(n/2)} and exact Aut(G)-Reynolds average verification
         matching u_cert * I - H_G entry-by-entry over Q across every pair-orbit.
    """
    if not isinstance(cert, dict):
        return {"ok": False, "stage": "schema", "message": "certificate must be a JSON object"}

    cert_id = str(cert.get("id", "<unknown>"))
    n = cert.get("n")
    if isinstance(n, bool) or not isinstance(n, int) or n < 2:
        return {"ok": False, "stage": "schema", "message": f"invalid n={n!r}"}

    try:
        edges = normalize_edges(n, cert["edges"])
        u_cert = parse_fraction(cert["u_cert"])
    except (KeyError, ValueError, TypeError) as exc:
        return {"ok": False, "stage": "schema", "message": str(exc)}

    # 1. Exact spectral upper bound + exact integer eigenvector
    eigvec = cert.get("eigenvector")
    ok_u, msg_u, rayleigh = verify_hamiltonian_upper_bound(n, edges, u_cert, eigvec)
    if not ok_u:
        return {"ok": False, "stage": "upper_bound", "message": msg_u}
    if eigvec is not None and rayleigh != u_cert:
        return {
            "ok": False,
            "stage": "eigenvector",
            "message": f"Rayleigh quotient {rayleigh} != u_cert {u_cert}",
        }

    # 2. Validate Reynolds symmetry generators are genuine automorphisms of G
    raw_gens = cert.get("reynolds_group_generators")
    if not isinstance(raw_gens, list):
        return {"ok": False, "stage": "reynolds_group", "message": "missing reynolds_group_generators"}
    reynolds_gens: list[tuple[int, ...]] = []
    for r_i, g_raw in enumerate(raw_gens):
        if not isinstance(g_raw, list) or len(g_raw) != n or any(isinstance(x, bool) or not isinstance(x, int) for x in g_raw):
            return {"ok": False, "stage": "reynolds_group", "message": f"invalid generator at index {r_i}"}
        g = tuple(g_raw)
        if not is_automorphism(n, edges, g):
            return {"ok": False, "stage": "reynolds_group", "message": f"generator {r_i} is not an automorphism of G"}
        reynolds_gens.append(g)

    # 3. Validate denominator and blocks, verify Gershgorin + exact rational LDL^T PSD per block
    q_den = cert.get("q_main_denominator")
    if isinstance(q_den, bool) or not isinstance(q_den, int) or q_den <= 0:
        return {"ok": False, "stage": "schema", "message": f"invalid q_main_denominator={q_den!r}"}

    blocks = cert.get("blocks")
    if not isinstance(blocks, list) or not blocks:
        return {"ok": False, "stage": "schema", "message": "blocks must be a non-empty list"}

    b2_alg = build_b2_tilde_group_algebra_elements(n)
    n_b2 = len(b2_alg)

    q_main_full = [[0] * n_b2 for _ in range(n_b2)]
    all_delta_blocks: list[tuple[list[list[tuple[int, int]]], list[tuple[int, int, Fraction]]]] = []
    block_dims: list[int] = []
    total_delta_entries = 0

    for b_idx, blk in enumerate(blocks):
        if not isinstance(blk, dict):
            return {"ok": False, "stage": "block_schema", "message": f"block {b_idx} not an object"}
        kb = blk.get("dim")
        eps_num = blk.get("gershgorin_eps_num")
        basis_sparse = blk.get("basis_sparse")
        q_upper = blk.get("q_main_upper")
        delta_sparse = blk.get("delta_sparse")
        if isinstance(kb, bool) or not isinstance(kb, int) or kb <= 0:
            return {"ok": False, "stage": "block_schema", "message": f"block {b_idx} invalid dim={kb!r}"}
        if isinstance(eps_num, bool) or not isinstance(eps_num, int) or eps_num < 0:
            return {"ok": False, "stage": "block_schema", "message": f"block {b_idx} invalid gershgorin_eps_num"}
        if not isinstance(basis_sparse, list) or len(basis_sparse) != kb:
            return {"ok": False, "stage": "block_schema", "message": f"block {b_idx} basis_sparse length != {kb}"}
        if not isinstance(q_upper, list) or len(q_upper) != kb * (kb + 1) // 2:
            return {"ok": False, "stage": "block_schema", "message": f"block {b_idx} q_main_upper length mismatch"}
        if not isinstance(delta_sparse, list):
            return {"ok": False, "stage": "block_schema", "message": f"block {b_idx} delta_sparse must be a list"}

        # Parse and validate sparse integer basis columns
        cols_b: list[list[tuple[int, int]]] = []
        for c_i, col_raw in enumerate(basis_sparse):
            if not isinstance(col_raw, list):
                return {"ok": False, "stage": "block_schema", "message": f"block {b_idx} col {c_i} not a list"}
            col_clean: list[tuple[int, int]] = []
            seen_a: set[int] = set()
            for pair in col_raw:
                if not isinstance(pair, list) or len(pair) != 2:
                    return {"ok": False, "stage": "block_schema", "message": f"block {b_idx} col {c_i} bad entry"}
                a_idx, coef = pair[0], pair[1]
                if isinstance(a_idx, bool) or not isinstance(a_idx, int) or a_idx < 0 or a_idx >= n_b2:
                    return {"ok": False, "stage": "block_schema", "message": f"block {b_idx} bad basis idx {a_idx!r}"}
                if isinstance(coef, bool) or not isinstance(coef, int):
                    return {"ok": False, "stage": "block_schema", "message": f"block {b_idx} non-integer basis coeff"}
                if a_idx in seen_a:
                    return {"ok": False, "stage": "block_schema", "message": f"block {b_idx} duplicate basis idx {a_idx}"}
                seen_a.add(a_idx)
                if coef != 0:
                    col_clean.append((a_idx, coef))
            cols_b.append(col_clean)

        # Unpack symmetric integer matrix Q_main_int[b]
        q_mat_int = [[0] * kb for _ in range(kb)]
        pos = 0
        for i in range(kb):
            for j in range(i, kb):
                val = q_upper[pos]
                if isinstance(val, bool) or not isinstance(val, int):
                    return {"ok": False, "stage": "block_schema", "message": f"block {b_idx} non-integer q_main entry"}
                q_mat_int[i][j] = val
                q_mat_int[j][i] = val
                pos += 1

        # Parse sparse exact rational Delta_b and check exact rational Gershgorin dominance
        row_abs_sum = [Fraction(0)] * kb
        delta_parsed: list[tuple[int, int, Fraction]] = []
        seen_delta: set[tuple[int, int]] = set()
        for entry in delta_sparse:
            if not isinstance(entry, list) or len(entry) != 3:
                return {"ok": False, "stage": "block_schema", "message": f"block {b_idx} invalid delta entry"}
            di, dj, dval_raw = entry[0], entry[1], entry[2]
            if isinstance(di, bool) or not isinstance(di, int) or isinstance(dj, bool) or not isinstance(dj, int):
                return {"ok": False, "stage": "block_schema", "message": f"block {b_idx} invalid delta indices"}
            if di < 0 or dj < 0 or di >= kb or dj >= kb or di > dj:
                return {"ok": False, "stage": "block_schema", "message": f"block {b_idx} out-of-range delta ({di},{dj})"}
            if (di, dj) in seen_delta:
                return {"ok": False, "stage": "block_schema", "message": f"block {b_idx} duplicate delta ({di},{dj})"}
            seen_delta.add((di, dj))
            try:
                dv = parse_fraction(dval_raw)
            except (ValueError, TypeError) as exc:
                return {"ok": False, "stage": "block_schema", "message": f"block {b_idx} bad delta fraction: {exc}"}
            delta_parsed.append((di, dj, dv))
            row_abs_sum[di] += abs(dv)
            if di != dj:
                row_abs_sum[dj] += abs(dv)

        eps_frac = Fraction(eps_num, q_den)
        for i in range(kb):
            if row_abs_sum[i] > eps_frac:
                return {
                    "ok": False,
                    "stage": "gershgorin",
                    "message": f"block {b_idx} row {i}: sum|Delta|={row_abs_sum[i]} > eps={eps_frac}",
                }

        # Exact pivoted rational LDL^T on (Q_main_int[b] - eps_num * I) >= 0
        shifted = [
            [q_mat_int[i][j] - (eps_num if i == j else 0) for j in range(kb)]
            for i in range(kb)
        ]
        ok_psd, msg_psd = verify_exact_rational_psd(shifted)
        if not ok_psd:
            return {
                "ok": False,
                "stage": "gram_psd",
                "message": f"block {b_idx} (dim={kb}) failed LDL^T: {msg_psd}",
            }

        block_dims.append(kb)
        total_delta_entries += len(delta_parsed)

        # Lift Q_main_int[b] to Q_main_full (n_b2 x n_b2) over exact integers: B_b * Q_main_int[b] * B_b^T
        # Compute T[i][b_basis] = sum_j Q_main_int[i][j] * B[j][b_basis] (sparse-accelerated)
        t_rows: list[dict[int, int]] = []
        for i in range(kb):
            row_q = q_mat_int[i]
            acc: dict[int, int] = {}
            for j in range(kb):
                qij = row_q[j]
                if qij == 0:
                    continue
                for a_idx, coef in cols_b[j]:
                    acc[a_idx] = acc.get(a_idx, 0) + qij * coef
            t_rows.append(acc)
        for i in range(kb):
            acc_i = t_rows[i]
            for a_idx, c_a in cols_b[i]:
                row_out = q_main_full[a_idx]
                for b_idx_elem, val_b in acc_i.items():
                    row_out[b_idx_elem] += c_a * val_b

        all_delta_blocks.append((cols_b, delta_parsed))

    # 4. Exact symbolic expansion in Q[S_n] directly via exact permutation composition!
    poly_main = _expand_q_full_in_group_algebra_int(n, b2_alg, q_main_full)

    # Clear common denominator across the sparse delta entries BEFORE lifting to n_b2 x n_b2
    # so the entire lifting + S_n expansion uses pure exact integer arithmetic (zero Fraction GCD loops!)
    d_delta = 1
    for _, delta_parsed in all_delta_blocks:
        for _, _, dv in delta_parsed:
            if dv != 0:
                d_delta = lcm(d_delta, dv.denominator)
    delta_full_int = [[0] * n_b2 for _ in range(n_b2)]
    for cols_b, delta_parsed in all_delta_blocks:
        for di, dj, dv in delta_parsed:
            if dv == 0:
                continue
            dv_int = int(dv * d_delta)
            col_i = cols_b[di]
            col_j = cols_b[dj]
            if di == dj:
                for a_idx, ca in col_i:
                    row_a = delta_full_int[a_idx]
                    prod_a = dv_int * ca
                    for b_idx_elem, cb in col_j:
                        row_a[b_idx_elem] += prod_a * cb
            else:
                for a_idx, ca in col_i:
                    row_a = delta_full_int[a_idx]
                    prod_a = dv_int * ca
                    for b_idx_elem, cb in col_j:
                        val = prod_a * cb
                        row_a[b_idx_elem] += val
                        delta_full_int[b_idx_elem][a_idx] += val
    poly_delta = _expand_q_full_in_group_algebra_int(n, b2_alg, delta_full_int)

    # 5. Evaluate rho_0(poly_main / q_den + poly_delta / d_delta) on W_{floor(n/2)}
    states, idx = build_weight_space(n)
    d = len(states)
    s_main_int = _eval_group_algebra_on_weight_space_int(states, idx, poly_main)
    s_delta_int = _eval_group_algebra_on_weight_space_int(states, idx, poly_delta)

    # Verify exact symmetry of S = s_main_int / q_den + s_delta_int / d_delta
    for u in range(d):
        for v in range(u + 1, d):
            if s_main_int[u][v] != s_main_int[v][u] or s_delta_int[u][v] != s_delta_int[v][u]:
                return {
                    "ok": False,
                    "stage": "sos_symmetry",
                    "message": f"Evaluated SOS matrix not symmetric at ({u},{v})",
                }

    # 6. Verify Aut(G)-Reynolds average matches (u_cert * I - H_G) IDENTICALLY over Q!
    gen_actions = [perm_action_on_weight_space(states, idx, g) for g in reynolds_gens]
    orbits = compute_pair_orbits(d, gen_actions)
    h_mat = build_hamiltonian_sz(n, edges, states, idx)

    for o_i, orb in enumerate(orbits):
        u0, v0 = orb[0]
        target_val = (u_cert if u0 == v0 else Fraction(0)) - h_mat[u0][v0]
        dir_size = 0
        sum_main = 0
        sum_delta = 0
        for u, v in orb:
            t_uv = (u_cert if u == v else Fraction(0)) - h_mat[u][v]
            if t_uv != target_val:
                return {
                    "ok": False,
                    "stage": "orbit_invariance",
                    "message": f"Target u*I - H_G not constant on orbit {o_i}",
                }
            mult = 1 if u == v else 2
            dir_size += mult
            sum_main += mult * s_main_int[u][v]
            sum_delta += mult * s_delta_int[u][v]
        lhs_val = Fraction(sum_main, q_den) + Fraction(sum_delta, d_delta)
        rhs_val = target_val * dir_size
        if lhs_val != rhs_val:
            return {
                "ok": False,
                "stage": "sos_identity",
                "message": f"SOS identity mismatch on orbit {o_i} (size {dir_size}): got {lhs_val} != expected {rhs_val}",
            }

    return {
        "ok": True,
        "id": cert_id,
        "name": str(cert.get("name", cert_id)),
        "complement_name": str(cert.get("complement_name", "")),
        "n": n,
        "num_edges": len(edges),
        "u_cert": str(u_cert),
        "num_blocks": len(block_dims),
        "block_dims": sorted(block_dims, reverse=True),
        "total_facial_dim": sum(block_dims),
        "num_pair_orbits": len(orbits),
        "q_main_denominator": q_den,
        "delta_entries": total_delta_entries,
        "sn_support_main": len(poly_main),
        "sn_support_delta": len(poly_delta),
        "upper_bound_msg": msg_u,
    }


def _check_portfolio_ids(entries: Any, expected: tuple[str, ...], section: str) -> tuple[bool, str]:
    if not isinstance(entries, list) or not entries:
        return False, f"{section} must be a non-empty list"
    ids = [str(e.get("id", "")) for e in entries if isinstance(e, dict)]
    if len(ids) != len(entries):
        return False, f"{section} contains non-object entry"
    if len(set(ids)) != len(ids):
        return False, f"{section} contains duplicate IDs: {ids}"
    if set(ids) != set(expected):
        return False, f"{section} IDs {sorted(ids)} do not match expected {sorted(expected)}"
    return True, "ok"


def verify_phase2_sos_bundle(path: Path) -> dict[str, Any]:
    """Load and verify the complete Phase 2 SOS certificate bundle with zero floats."""
    try:
        data = load_json_strict_phase2(path)
    except (ValueError, OSError) as exc:
        return {"ok": False, "stage": "load_json_strict", "message": str(exc)}

    if not isinstance(data, dict):
        return {"ok": False, "stage": "schema", "message": "SOS bundle root must be a JSON object"}

    ok_ids, msg_ids = _check_portfolio_ids(
        data.get("minimal_forbidden_complements_4"),
        EXPECTED_MINIMAL_FORBIDDEN_IDS,
        "minimal_forbidden_complements_4",
    )
    if not ok_ids:
        return {"ok": False, "stage": "portfolio_completeness", "message": msg_ids}

    ok_mono, msg_mono = verify_degree1_edge_deletion_identity(9)
    if not ok_mono:
        return {"ok": False, "stage": "anti_monotonicity", "message": msg_mono}

    comb_report = verify_n9_complement_classification()
    if not comb_report["ok"]:
        return {"ok": False, "stage": "combinatorial_classification", "message": comb_report["message"]}

    all_k9_edges = {(i, j) for i in range(9) for j in range(i + 1, 9)}
    cert_results: list[dict[str, Any]] = []
    for entry in data["minimal_forbidden_complements_4"]:
        cid = str(entry.get("id", ""))
        exp_comp_name, exp_comp_edges = EXPECTED_BOUNDARY_SPECS[cid]
        if int(entry.get("n", -1)) != 9:
            return {"ok": False, "stage": "boundary_binding", "message": f"{cid}: expected n == 9"}
        try:
            u_entry = parse_fraction(entry.get("u_cert"))
        except (ValueError, TypeError) as exc:
            return {"ok": False, "stage": "boundary_binding", "message": f"{cid}: invalid u_cert: {exc}"}
        if u_entry != Fraction(48):
            return {"ok": False, "stage": "boundary_binding", "message": f"{cid}: expected u_cert == 48, got {u_entry}"}
        try:
            g_edges = normalize_edges(9, entry["edges"])
            c_edges = normalize_edges(9, entry["complement_edges"])
        except (KeyError, ValueError, TypeError) as exc:
            return {"ok": False, "stage": "boundary_binding", "message": f"{cid}: invalid edges/complement: {exc}"}
        if set(g_edges) | set(c_edges) != all_k9_edges or not set(g_edges).isdisjoint(set(c_edges)):
            return {
                "ok": False,
                "stage": "boundary_binding",
                "message": f"{cid}: edges and complement_edges do not partition K_9",
            }
        if str(entry.get("complement_name", "")) != exp_comp_name:
            return {
                "ok": False,
                "stage": "boundary_binding",
                "message": f"{cid}: complement_name {entry.get('complement_name')!r} != {exp_comp_name!r}",
            }
        if not graphs_isomorphic(9, c_edges, exp_comp_edges):
            return {
                "ok": False,
                "stage": "boundary_binding",
                "message": f"{cid}: complement_edges not isomorphic to required forbidden class {exp_comp_name}",
            }
        res = verify_degree2_swap_sos_certificate(entry)
        if not res["ok"]:
            cert_results.append(res)
            continue
        nullity = verify_hamiltonian_exact_nullity(9, g_edges, Fraction(48))
        if nullity < 1:
            cert_results.append(
                {
                    "ok": False,
                    "id": cid,
                    "stage": "tight_48_witness",
                    "message": f"{cid}: 48I - H has nullity 0 (does not attain lambda_max = 48)",
                }
            )
            continue
        raw_e48_dim = entry.get("e48_dim")
        if isinstance(raw_e48_dim, bool) or not isinstance(raw_e48_dim, int) or raw_e48_dim != nullity:
            cert_results.append(
                {
                    "ok": False,
                    "id": cid,
                    "stage": "tight_48_witness",
                    "message": f"{cid}: required integer e48_dim {raw_e48_dim!r} != exact nullity {nullity}",
                }
            )
            continue
        res["exact_e48_nullity"] = nullity
        cert_results.append(res)
    all_ok = all(r["ok"] for r in cert_results)

    # Also verify optional primal non-exactness witnesses if present
    primal_results: list[dict[str, Any]] = []
    if "primal_nonexact_witnesses" in data and data["primal_nonexact_witnesses"]:
        for pw in data["primal_nonexact_witnesses"]:
            pr = verify_nonexactness_certificate(pw)
            primal_results.append(pr)
            if not pr["ok"]:
                all_ok = False

    return {
        "ok": all_ok,
        "anti_monotonicity_msg": msg_mono,
        "combinatorial_classification": comb_report,
        "minimal_forbidden_complements_4": cert_results,
        "primal_nonexact_witnesses": primal_results,
    }
