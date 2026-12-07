"""Pure-stdlib, zero-float exact rational verifier for Level-2 Swap-Hierarchy QMC certificates.

Conventions (matching Bene Watts, Chowdhury, Epperly, Helton, & Klep, Quantum 8, 1352, 2024):
- For an unweighted graph G = (V, E) on n vertices V = {0, ..., n - 1}, the Quantum MaxCut
  Hamiltonian is:
      H_G = sum_{(i, j) in E} (I - X_i X_j - Y_i Y_j - Z_i Z_j)
          = sum_{(i, j) in E} 2 * (I - SWAP_{ij})
          = 4 * sum_{(i, j) in E} P^-_{ij}.
- Every eigenvalue of H_G on (C^2)^{otimes n} appears in the single Hamming-weight-floor(n/2)
  sector W_{floor(n/2)} (dimension C(n, floor(n/2))), which carries every two-row Specht
  irrep S^{(n-k, k)} with multiplicity 1.
- Therefore:
    (1) Exact rational PSD of (u_cert * I - H_{S_z}) on W_{floor(n/2)} via exact LDL^T
        unconditionally proves lambda_max(H_G) <= u_cert.
    (2) Any symmetric integer matrix X_tilde on W_{floor(n/2)} with trace D = Tr(X_tilde) > 0
        defines a unital real *-linear functional L(A) = Tr(X_tilde * rho_0(A)) / D on the
        entire qubit swap matrix algebra A_n = C[S_n] / I_n (automatically vanishing on every
        symmetric-group, 3-qubit antisymmetrizer, and higher-degree Temperley-Lieb relation).
        If the resulting Level-2 moment matrix M_{a, b} = L(a b^*) on the Bene Watts et al.
        degree-<=2 swap basis B_2_tilde is certified PSD via exact rational LDL^T (directly or
        across a complete exact integer orthogonal symmetry block decomposition), then L is
        feasible for L_2^{swap}(G), proving L_2^{swap}(G) >= L(H_G) = l_cert.
    (3) Combined with l_cert > u_cert, this yields a zero-float proof of
        lambda_max(H_G) <= u_cert < l_cert <= L_2^{swap}(G).
"""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
import itertools
import json
from pathlib import Path
from typing import Any

from qc_lab.oracles import verify_exact_rational_psd


@dataclass(frozen=True)
class SwapBasisElement:
    """One element of the orthogonalized degree-<=2 swap basis B_2_tilde.

    Types:
    - "I": identity permutation
    - "S": transposition s_{ij} (i < j)
    - "D": disjoint swap product s_{ij} s_{kl} (i < j, i < k < l, all four distinct)
    - "C": anti-Hermitian 3-cycle commutator s_{ij} s_{ik} - s_{ik} s_{ij} (i < j < k)
    """

    kind: str
    key: tuple[int, ...]
    act1: tuple[int, ...]
    act2: tuple[int, ...] | None


def parse_fraction(value: int | str | Fraction) -> Fraction:
    """Parse an exact rational value without touching floating point."""
    if isinstance(value, Fraction):
        return value
    if isinstance(value, bool):
        raise ValueError("Boolean is not a valid rational number")
    if isinstance(value, int):
        return Fraction(value, 1)
    if isinstance(value, str):
        if "." in value or "e" in value or "E" in value:
            raise ValueError(f"Decimal/scientific literal not allowed: {value!r}")
        return Fraction(value)
    raise TypeError(f"Unsupported rational encoding: {type(value).__name__}")


def normalize_edges(n: int, edges: list[list[int]] | list[tuple[int, int]]) -> list[tuple[int, int]]:
    """Validate and canonically sort an undirected simple graph edge list on 0..n-1."""
    if n < 2:
        raise ValueError("Graph must have at least 2 vertices")
    seen: set[tuple[int, int]] = set()
    out: list[tuple[int, int]] = []
    for edge in edges:
        if len(edge) != 2:
            raise ValueError(f"Invalid edge {edge!r}")
        u, v = int(edge[0]), int(edge[1])
        if u < 0 or v < 0 or u >= n or v >= n or u == v:
            raise ValueError(f"Invalid endpoints ({u}, {v}) for n={n}")
        pair = (u, v) if u < v else (v, u)
        if pair in seen:
            raise ValueError(f"Duplicate edge {pair}")
        seen.add(pair)
        out.append(pair)
    out.sort()
    return out


def compose_perm(p1: tuple[int, ...], p2: tuple[int, ...]) -> tuple[int, ...]:
    """Return composition (p1 o p2)(x) = p1[p2[x]]."""
    return tuple(p1[x] for x in p2)


def swap_perm(n: int, i: int, j: int) -> tuple[int, ...]:
    """Return the transposition (i j) on {0, ..., n - 1}."""
    p = list(range(n))
    p[i], p[j] = p[j], p[i]
    return tuple(p)


def is_valid_perm(n: int, perm: tuple[int, ...]) -> bool:
    return len(perm) == n and sorted(perm) == list(range(n))


def is_automorphism(n: int, edges: list[tuple[int, int]], perm: tuple[int, ...]) -> bool:
    if not is_valid_perm(n, perm):
        return False
    edge_set = set(edges)
    for u, v in edges:
        a, b = perm[u], perm[v]
        pair = (a, b) if a < b else (b, a)
        if pair not in edge_set:
            return False
    return True


def build_weight_space(n: int) -> tuple[list[tuple[int, ...]], dict[tuple[int, ...], int]]:
    """Build computational basis of W_{floor(n/2)} (Hamming weight floor(n/2))."""
    k = n // 2
    states = list(itertools.combinations(range(n), k))
    idx = {s: i for i, s in enumerate(states)}
    return states, idx


def perm_action_on_weight_space(
    states: list[tuple[int, ...]],
    idx: dict[tuple[int, ...], int],
    perm: tuple[int, ...],
) -> tuple[int, ...]:
    """Permutation action u -> pi(u) on W_{floor(n/2)}."""
    return tuple(idx[tuple(sorted(perm[v] for v in s))] for s in states)


def build_hamiltonian_sz(
    n: int,
    edges: list[tuple[int, int]],
    states: list[tuple[int, ...]] | None = None,
    idx: dict[tuple[int, ...], int] | None = None,
) -> list[list[int]]:
    """Build exact integer matrix H_{S_z} = sum_{(i,j) in E} 2*(I - SWAP_{ij}) on W_{floor(n/2)}."""
    if states is None or idx is None:
        states, idx = build_weight_space(n)
    d = len(states)
    h_mat = [[0] * d for _ in range(d)]
    for i, j in edges:
        act = perm_action_on_weight_space(states, idx, swap_perm(n, i, j))
        for u in range(d):
            h_mat[u][u] += 2
            h_mat[act[u]][u] -= 2
    return h_mat


def verify_swap_algebra_relations(n: int) -> tuple[bool, str]:
    """Explicitly check Bene Watts et al. Definition 2.9 relations on W_{floor(n/2)}.

    Verifies for all distinct i, j, k, l in {0, ..., n - 1}:
      (1) s_{ij}^2 = I
      (2) s_{ij} s_{jk} = s_{ik} s_{ij}
      (3) s_{ij} s_{kl} = s_{kl} s_{ij}
      (4) s_{ij} s_{jk} + s_{jk} s_{ij} = s_{ij} + s_{jk} + s_{ik} - I  (3-qubit antisymmetrizer)
    """
    states, idx = build_weight_space(n)
    d = len(states)
    swaps: dict[tuple[int, int], tuple[int, ...]] = {}
    for i in range(n):
        for j in range(i + 1, n):
            act = perm_action_on_weight_space(states, idx, swap_perm(n, i, j))
            swaps[(i, j)] = act
            swaps[(j, i)] = act
            # (1) s_{ij}^2 = I
            for u in range(d):
                if act[act[u]] != u:
                    return False, f"s_{i},{j}^2 != I at state {u}"
    # (2) and (4) on every triple i < j < k
    for i in range(n):
        for j in range(i + 1, n):
            s_ij = swaps[(i, j)]
            for k in range(j + 1, n):
                s_jk = swaps[(j, k)]
                s_ik = swaps[(i, k)]
                for u in range(d):
                    # (2) s_{ij} s_{jk} e_u == s_{ik} s_{ij} e_u
                    if s_ij[s_jk[u]] != s_ik[s_ij[u]]:
                        return False, f"Braid relation failed on ({i},{j},{k}) at state {u}"
                    # (4) (s_ij s_jk + s_jk s_ij - s_ij - s_jk - s_ik + I) e_u == 0
                    counts: dict[int, int] = {}
                    for v, coeff in (
                        (s_ij[s_jk[u]], 1),
                        (s_jk[s_ij[u]], 1),
                        (s_ij[u], -1),
                        (s_jk[u], -1),
                        (s_ik[u], -1),
                        (u, 1),
                    ):
                        counts[v] = counts.get(v, 0) + coeff
                    for v, c in counts.items():
                        if c != 0:
                            return False, f"Antisymmetrizer relation failed on ({i},{j},{k}) at ({u},{v})"
    # (3) disjoint commutation on every quadruple
    for i in range(n):
        for j in range(i + 1, n):
            s_ij = swaps[(i, j)]
            for k in range(i + 1, n):
                if k == j:
                    continue
                for l in range(k + 1, n):
                    if l == j:
                        continue
                    s_kl = swaps[(k, l)]
                    for u in range(d):
                        if s_ij[s_kl[u]] != s_kl[s_ij[u]]:
                            return False, f"Disjoint commutation failed on ({i},{j}),({k},{l})"
    return True, f"All swap and 3-qubit antisymmetrizer relations verified for n={n}"


def build_b2_tilde_basis(
    n: int,
    states: list[tuple[int, ...]] | None = None,
    idx: dict[tuple[int, ...], int] | None = None,
) -> list[SwapBasisElement]:
    """Build the orthogonalized Bene Watts et al. degree-<=2 swap basis B_2_tilde.

    Replaces the 3-cycle basis element s_{ij} s_{ik} (i < j < k) by the invertible rational
    combination c_tilde_{ijk} = s_{ij} s_{ik} - s_{ik} s_{ij} = 2 s_{ij} s_{ik} + I - s_{ij} - s_{ik} - s_{jk},
    preserving span(B_2) identically while making every S_n conjugation act as a signed permutation.
    """
    if states is None or idx is None:
        states, idx = build_weight_space(n)
    elems: list[SwapBasisElement] = []
    id_p = tuple(range(n))
    elems.append(SwapBasisElement("I", (), perm_action_on_weight_space(states, idx, id_p), None))
    for i in range(n):
        for j in range(i + 1, n):
            p = swap_perm(n, i, j)
            elems.append(SwapBasisElement("S", (i, j), perm_action_on_weight_space(states, idx, p), None))
    for i in range(n):
        for j in range(i + 1, n):
            for k in range(i + 1, n):
                if k == j:
                    continue
                for l in range(k + 1, n):
                    if l == j:
                        continue
                    p = compose_perm(swap_perm(n, i, j), swap_perm(n, k, l))
                    elems.append(
                        SwapBasisElement("D", (i, j, k, l), perm_action_on_weight_space(states, idx, p), None)
                    )
    for i in range(n):
        for j in range(i + 1, n):
            for k in range(j + 1, n):
                p1 = compose_perm(swap_perm(n, i, j), swap_perm(n, i, k))
                p2 = compose_perm(swap_perm(n, i, k), swap_perm(n, i, j))
                elems.append(
                    SwapBasisElement(
                        "C",
                        (i, j, k),
                        perm_action_on_weight_space(states, idx, p1),
                        perm_action_on_weight_space(states, idx, p2),
                    )
                )
    return elems


def b2_signed_perm_action(
    elems: list[SwapBasisElement],
    perm: tuple[int, ...],
) -> tuple[list[int], list[int]]:
    """Signed permutation action Pi_g e_a = sgn[a] * e_{p_idx[a]} of g in S_n on B_2_tilde."""
    key_to_idx = {(e.kind, e.key): i for i, e in enumerate(elems)}
    p_idx: list[int] = []
    signs: list[int] = []
    for elem in elems:
        k = elem.key
        if elem.kind == "I":
            p_idx.append(0)
            signs.append(1)
        elif elem.kind == "S":
            a, b = perm[k[0]], perm[k[1]]
            pair = (a, b) if a < b else (b, a)
            p_idx.append(key_to_idx[("S", pair)])
            signs.append(1)
        elif elem.kind == "D":
            a, b = perm[k[0]], perm[k[1]]
            c, d_v = perm[k[2]], perm[k[3]]
            p1 = (a, b) if a < b else (b, a)
            p2 = (c, d_v) if c < d_v else (d_v, c)
            if p1[0] > p2[0]:
                p1, p2 = p2, p1
            p_idx.append(key_to_idx[("D", (p1[0], p1[1], p2[0], p2[1]))])
            signs.append(1)
        elif elem.kind == "C":
            vals = [perm[k[0]], perm[k[1]], perm[k[2]]]
            inv = 0
            for x in range(3):
                for y in range(x + 1, 3):
                    if vals[x] > vals[y]:
                        inv += 1
            svals = tuple(sorted(vals))
            p_idx.append(key_to_idx[("C", svals)])
            signs.append(-1 if (inv & 1) else 1)
        else:
            raise ValueError(f"Unknown basis kind {elem.kind!r}")
    return p_idx, signs


def compute_pair_orbits(
    d: int,
    gen_actions: list[tuple[int, ...]],
) -> list[list[tuple[int, int]]]:
    """Deterministically partition unordered pairs {u, v} (0 <= u <= v < d) into orbits."""
    visited = [[False] * d for _ in range(d)]
    orbits: list[list[tuple[int, int]]] = []
    for u in range(d):
        for v in range(u, d):
            if visited[u][v]:
                continue
            orb = [(u, v)]
            visited[u][v] = True
            head = 0
            while head < len(orb):
                cu, cv = orb[head]
                head += 1
                for act in gen_actions:
                    a, b = act[cu], act[cv]
                    if a > b:
                        a, b = b, a
                    if not visited[a][b]:
                        visited[a][b] = True
                        orb.append((a, b))
            orbits.append(orb)
    return orbits


def reconstruct_x_tilde_from_orbits(
    n: int,
    edges: list[tuple[int, int]],
    orbit_generators: list[tuple[int, ...]],
    orbit_weights: list[int],
    states: list[tuple[int, ...]] | None = None,
    idx: dict[tuple[int, ...], int] | None = None,
) -> tuple[list[list[int]], int]:
    """Reconstruct exact integer symmetric matrix X_tilde from Aut(G) pair-orbit weights."""
    if states is None or idx is None:
        states, idx = build_weight_space(n)
    d = len(states)
    for g in orbit_generators:
        if not is_automorphism(n, edges, g):
            raise ValueError(f"Orbit generator {g} is not an automorphism of G")
    gen_actions = [perm_action_on_weight_space(states, idx, g) for g in orbit_generators]
    orbits = compute_pair_orbits(d, gen_actions)
    if len(orbit_weights) != len(orbits):
        raise ValueError(
            f"Orbit weight count mismatch: got {len(orbit_weights)}, expected {len(orbits)}"
        )
    x_tilde = [[0] * d for _ in range(d)]
    for orb, w in zip(orbits, orbit_weights, strict=True):
        if isinstance(w, bool) or not isinstance(w, int):
            raise ValueError(f"Orbit weight must be exact int, got {type(w).__name__}")
        for a, b in orb:
            x_tilde[a][b] = w
            x_tilde[b][a] = w
    trace = sum(x_tilde[i][i] for i in range(d))
    return x_tilde, trace


def check_x_invariance(
    x_tilde: list[list[int]],
    states: list[tuple[int, ...]],
    idx: dict[tuple[int, ...], int],
    perm: tuple[int, ...],
) -> bool:
    """Verify P_perm * X_tilde * P_perm^T == X_tilde identically over Z."""
    d = len(x_tilde)
    act = perm_action_on_weight_space(states, idx, perm)
    for u in range(d):
        au = act[u]
        row_u = x_tilde[u]
        row_au = x_tilde[au]
        for v in range(u, d):
            if row_u[v] != row_au[act[v]]:
                return False
    return True


def verify_hamiltonian_upper_bound(
    n: int,
    edges: list[tuple[int, int]],
    u_cert: Fraction,
    eigenvector: list[int] | None = None,
) -> tuple[bool, str, Fraction | None]:
    """Certify lambda_max(H_G) <= u_cert via exact rational LDL^T on (u_cert * I - H_{S_z}).

    If an exact integer eigenvector v is provided, also verifies H_{S_z} v = r * v (or exact
    Rayleigh quotient r = (v^T H_{S_z} v) / (v^T v)) to confirm tightness.
    """
    states, idx = build_weight_space(n)
    d = len(states)
    h_mat = build_hamiltonian_sz(n, edges, states, idx)
    shifted: list[list[Fraction | int]] = [
        [u_cert - h_mat[i][j] if i == j else Fraction(-h_mat[i][j]) for j in range(d)]
        for i in range(d)
    ]
    ok, msg = verify_exact_rational_psd(shifted)
    if not ok:
        return False, f"Upper bound LDL^T failed for u_cert={u_cert}: {msg}", None

    rayleigh: Fraction | None = None
    if eigenvector is not None:
        if len(eigenvector) != d:
            return False, f"Eigenvector length {len(eigenvector)} != {d}", None
        if any(isinstance(val, bool) or not isinstance(val, int) for val in eigenvector):
            return False, "Eigenvector entries must be exact integers", None
        norm_sq = sum(val * val for val in eigenvector)
        if norm_sq <= 0:
            return False, "Eigenvector must be nonzero", None
        hv = [sum(h_mat[i][j] * eigenvector[j] for j in range(d)) for i in range(d)]
        num = sum(eigenvector[i] * hv[i] for i in range(d))
        rayleigh = Fraction(num, norm_sq)
        if rayleigh > u_cert:
            return False, f"Inconsistent Rayleigh quotient {rayleigh} > {u_cert}", rayleigh
    return True, msg, rayleigh


def verify_level2_polynomial_sos(
    n: int,
    edges: list[tuple[int, int]],
    u_cert: Fraction,
    poly_terms: list[dict[str, Any]],
) -> tuple[bool, str]:
    """Verify an exact Level-2 SOS identity u_cert * I - H_G = sum_r c_r * (p_r(H_G))^2 on W_{floor(n/2)}.

    Each term specifies positive rational weight c_r > 0 and polynomial coefficients
    [a_0, a_1, a_2] (degree <= 2 in H_G, hence p_r(H_G) lies in span(B_2)).
    Because rho_0: A_n -> End(W_{floor(n/2)}) is a faithful *-representation of the qubit
    swap algebra, equality of matrices on W_{floor(n/2)} proves exact equality in A_n.
    """
    states, idx = build_weight_space(n)
    d = len(states)
    h_mat = build_hamiltonian_sz(n, edges, states, idx)
    # Compute H^2 over Z
    h2_mat = [[0] * d for _ in range(d)]
    for i in range(d):
        row_i = h_mat[i]
        for k in range(d):
            rik = row_i[k]
            if rik == 0:
                continue
            row_k = h_mat[k]
            out_i = h2_mat[i]
            for j in range(d):
                out_i[j] += rik * row_k[j]

    rhs = [[Fraction(0) for _ in range(d)] for _ in range(d)]
    for term in poly_terms:
        weight = parse_fraction(term["weight"])
        if weight <= 0:
            return False, f"SOS weight must be positive, got {weight}"
        coeffs = [parse_fraction(c) for c in term["poly_coeffs"]]
        if len(coeffs) > 3:
            return False, f"Polynomial degree {len(coeffs) - 1} exceeds Level-2 limit 2"
        a0 = coeffs[0] if len(coeffs) > 0 else Fraction(0)
        a1 = coeffs[1] if len(coeffs) > 1 else Fraction(0)
        a2 = coeffs[2] if len(coeffs) > 2 else Fraction(0)
        # Build P = a0*I + a1*H + a2*H^2 (symmetric)
        p_mat = [
            [
                (a0 if i == j else Fraction(0)) + a1 * h_mat[i][j] + a2 * h2_mat[i][j]
                for j in range(d)
            ]
            for i in range(d)
        ]
        # Add weight * P^2 to rhs
        for i in range(d):
            pi = p_mat[i]
            for j in range(i, d):
                pj = p_mat[j]
                val = weight * sum(pi[k] * pj[k] for k in range(d))
                rhs[i][j] += val
                if i != j:
                    rhs[j][i] += val

    for i in range(d):
        for j in range(d):
            lhs_ij = (u_cert if i == j else Fraction(0)) - h_mat[i][j]
            if rhs[i][j] != lhs_ij:
                return False, f"SOS mismatch at ({i},{j}): rhs={rhs[i][j]} != lhs={lhs_ij}"
    return True, f"Exact Level-2 polynomial SOS identity verified for n={n} (u_cert={u_cert})"


def _moment_entry_int(
    x_tilde: list[list[int]],
    elems: list[SwapBasisElement],
    a: int,
    b: int,
) -> int:
    """Compute exact integer Tr(X_tilde * rho_0(e_a) * rho_0(e_b)^T)."""
    d = len(x_tilde)
    ea = elems[a]
    eb = elems[b]
    a1, a2 = ea.act1, ea.act2
    b1, b2 = eb.act1, eb.act2
    total = 0
    if a2 is None and b2 is None:
        for u in range(d):
            total += x_tilde[b1[u]][a1[u]]
    elif a2 is None and b2 is not None:
        for u in range(d):
            total += x_tilde[b1[u]][a1[u]] - x_tilde[b2[u]][a1[u]]
    elif a2 is not None and b2 is None:
        for u in range(d):
            total += x_tilde[b1[u]][a1[u]] - x_tilde[b1[u]][a2[u]]
    else:
        if a2 is None or b2 is None:
            raise RuntimeError("expected both a2 and b2 to be set")
        for u in range(d):
            total += (
                x_tilde[b1[u]][a1[u]]
                - x_tilde[b2[u]][a1[u]]
                - x_tilde[b1[u]][a2[u]]
                + x_tilde[b2[u]][a2[u]]
            )
    return total


def verify_moment_matrix_psd_blocks(
    n: int,
    edges: list[tuple[int, int]],
    x_tilde: list[list[int]],
    block_involutions: list[tuple[int, ...]],
    normalizing_involution: tuple[int, ...] | None = None,
) -> tuple[bool, str, list[int]]:
    """Certify M(X_tilde) >= 0 on B_2_tilde via exact integer orthogonal symmetry blocks and LDL^T.

    Steps:
    1. Verify symmetry of X_tilde and Tr(X_tilde) > 0.
    2. Verify every g in block_involutions is in Aut(G), satisfies g^2 = id, commutes pairwise,
       and preserves X_tilde (P_g X_tilde P_g^T = X_tilde).
    3. If normalizing_involution s is provided, verify s in Aut(G), s^2 = id, s H s^{-1} = H,
       and P_s X_tilde P_s^T = X_tilde.
    4. Construct the complete exact integer orthogonal character-block decomposition of B_2_tilde
       under H = <block_involutions> (and split s-invariant character spaces further into +/-1
       eigenspaces of s, explicitly checking W_+^T M_chi W_- = 0).
    5. Verify sum(block_dims) == |B_2_tilde| and run qc_lab.oracles.verify_exact_rational_psd on
       every single block.
    """
    states, idx = build_weight_space(n)
    d = len(states)
    if len(x_tilde) != d or any(len(row) != d for row in x_tilde):
        return False, f"X_tilde shape mismatch, expected {d}x{d}", []
    for i in range(d):
        for j in range(i + 1, d):
            if x_tilde[i][j] != x_tilde[j][i]:
                return False, f"X_tilde not symmetric at ({i},{j})", []
    trace = sum(x_tilde[i][i] for i in range(d))
    if trace <= 0:
        return False, f"Tr(X_tilde) must be strictly positive, got {trace}", []

    id_p = tuple(range(n))
    for r, g in enumerate(block_involutions):
        if not is_automorphism(n, edges, g):
            return False, f"block_involutions[{r}] is not an automorphism of G", []
        if compose_perm(g, g) != id_p:
            return False, f"block_involutions[{r}] is not an involution", []
        if not check_x_invariance(x_tilde, states, idx, g):
            return False, f"X_tilde is not invariant under block_involutions[{r}]", []
    for r in range(len(block_involutions)):
        for c in range(r + 1, len(block_involutions)):
            if compose_perm(block_involutions[r], block_involutions[c]) != compose_perm(
                block_involutions[c], block_involutions[r]
            ):
                return False, f"block_involutions[{r}] and [{c}] do not commute", []

    # Enumerate H = <block_involutions>
    k_gen = len(block_involutions)
    h_elems: list[tuple[tuple[int, ...], tuple[int, ...]]] = []
    h_perm_to_bits: dict[tuple[int, ...], tuple[int, ...]] = {}
    for bits in itertools.product((0, 1), repeat=k_gen):
        p = id_p
        for bit, g in zip(bits, block_involutions, strict=True):
            if bit:
                p = compose_perm(g, p)
        if p in h_perm_to_bits:
            return False, "block_involutions are not independent (duplicate group element)", []
        h_perm_to_bits[p] = bits
        h_elems.append((bits, p))

    # Validate optional normalizing involution s
    s_conj_bits: list[tuple[int, ...]] | None = None
    if normalizing_involution is not None:
        s_perm = normalizing_involution
        if not is_automorphism(n, edges, s_perm):
            return False, "normalizing_involution is not an automorphism of G", []
        if compose_perm(s_perm, s_perm) != id_p:
            return False, "normalizing_involution is not an involution", []
        if not check_x_invariance(x_tilde, states, idx, s_perm):
            return False, "X_tilde is not invariant under normalizing_involution", []
        s_conj_bits = []
        for g in block_involutions:
            conj = compose_perm(s_perm, compose_perm(g, s_perm))
            if conj not in h_perm_to_bits:
                return False, "normalizing_involution does not normalize H", []
            s_conj_bits.append(h_perm_to_bits[conj])

    elems = build_b2_tilde_basis(n, states, idx)
    n_b2 = len(elems)
    h_actions: list[tuple[tuple[int, ...], list[int], list[int]]] = []
    for bits, p in h_elems:
        p_idx, sgn = b2_signed_perm_action(elems, p)
        h_actions.append((bits, p_idx, sgn))

    s_action: tuple[list[int], list[int]] | None = None
    if normalizing_involution is not None:
        s_action = b2_signed_perm_action(elems, normalizing_involution)

    # Partition B_2_tilde into H-orbits
    seen_b2 = [False] * n_b2
    b2_orbit_reps: list[int] = []
    elem_to_rep: dict[int, tuple[int, tuple[int, ...], int]] = {}
    for a in range(n_b2):
        if seen_b2[a]:
            continue
        b2_orbit_reps.append(a)
        for bits, p_idx, sgn in h_actions:
            img = p_idx[a]
            if not seen_b2[img]:
                seen_b2[img] = True
                # Pi_h e_a = sgn[a] * e_{img}
                elem_to_rep[img] = (a, bits, sgn[a])

    # Build character-space orbit representatives
    char_reps: dict[tuple[int, ...], list[int]] = {}
    total_dim = 0
    for chi in itertools.product((0, 1), repeat=k_gen):
        reps: list[int] = []
        for a in b2_orbit_reps:
            valid = True
            for bits, p_idx, sgn in h_actions:
                if p_idx[a] == a:
                    parity = sum(c & b for c, b in zip(chi, bits, strict=True)) & 1
                    chi_val = -1 if parity else 1
                    if chi_val * sgn[a] != 1:
                        valid = False
                        break
            if valid:
                reps.append(a)
        char_reps[chi] = reps
        total_dim += len(reps)

    if total_dim != n_b2:
        return False, f"Character block dimensions sum to {total_dim} != {n_b2}", []

    # Memoized exact integer moment entries M_tilde[a, b]
    m_cache: dict[tuple[int, int], int] = {}

    def get_m(a: int, b: int) -> int:
        key = (a, b) if a <= b else (b, a)
        val = m_cache.get(key)
        if val is None:
            val = _moment_entry_int(x_tilde, elems, a, b)
            m_cache[key] = val
        return val

    block_sizes: list[int] = []
    for chi, reps in char_reps.items():
        sz = len(reps)
        if sz == 0:
            continue
        chi_signs = [
            -1 if (sum(c & b for c, b in zip(chi, bits, strict=True)) & 1) else 1
            for bits, _, _ in h_actions
        ]
        # Build exact integer block B_chi^T M_tilde B_chi / |H|
        # (Since |H| > 0, scaling by 1/|H| preserves PSD identically.)
        m_chi = [[0] * sz for _ in range(sz)]
        for i_a, a in enumerate(reps):
            for i_b in range(i_a, sz):
                b = reps[i_b]
                acc = 0
                for h_i, (_, p_idx, sgn) in enumerate(h_actions):
                    acc += chi_signs[h_i] * sgn[b] * get_m(a, p_idx[b])
                m_chi[i_a][i_b] = acc
                m_chi[i_b][i_a] = acc

        # Check if normalizing_involution s preserves V_chi
        can_split_s = False
        if s_conj_bits is not None and s_action is not None:
            can_split_s = True
            for r in range(k_gen):
                parity = sum(c & b for c, b in zip(chi, s_conj_bits[r], strict=True)) & 1
                if parity != chi[r]:
                    can_split_s = False
                    break

        if not can_split_s:
            ok, msg = verify_exact_rational_psd(m_chi)
            if not ok:
                return False, f"Block chi={chi} (size {sz}) failed LDL^T: {msg}", block_sizes
            block_sizes.append(sz)
        else:
            if s_action is None:
                raise RuntimeError("expected s_action when can_split_s is True")
            s_pidx, s_sgn = s_action
            rep_to_local = {a: i for i, a in enumerate(reps)}
            # Compute signed permutation action of s on basis {v_{a, chi} : a in reps}
            # v_{a, chi} = sum_h chi(h) Pi_h e_a.
            # Pi_s e_a = s_sgn[a] * e_{s_pidx[a]}.
            # Write e_{s_pidx[a]} = sign_h0 * Pi_{h0} e_b where (b, bits_h0, sign_h0) = elem_to_rep[s_pidx[a]].
            # Then Pi_s v_{a, chi} = s_sgn[a] * sign_h0 * chi(bits_h0) * v_{b, chi}!
            s_map_idx = [0] * sz
            s_map_sgn = [0] * sz
            for i_a, a in enumerate(reps):
                img = s_pidx[a]
                b, bits_h0, sign_h0 = elem_to_rep[img]
                if b not in rep_to_local:
                    return False, f"s did not preserve V_chi for chi={chi}", block_sizes
                parity_h0 = sum(c & bit for c, bit in zip(chi, bits_h0, strict=True)) & 1
                chi_h0 = -1 if parity_h0 else 1
                s_map_idx[i_a] = rep_to_local[b]
                s_map_sgn[i_a] = s_sgn[a] * sign_h0 * chi_h0

            # Verify involution property on V_chi and build exact integer orthogonal bases W_+, W_-
            # Each column is a sparse list of (local_idx, coeff in {-1, +1})
            w_plus: list[list[tuple[int, int]]] = []
            w_minus: list[list[tuple[int, int]]] = []
            used = [False] * sz
            for i_a in range(sz):
                if used[i_a]:
                    continue
                j_b = s_map_idx[i_a]
                sig = s_map_sgn[i_a]
                if s_map_idx[j_b] != i_a or s_map_sgn[j_b] * sig != 1:
                    return False, f"s action on V_chi failed involution check for chi={chi}", block_sizes
                if j_b == i_a:
                    used[i_a] = True
                    if sig == 1:
                        w_plus.append([(i_a, 1)])
                    else:
                        w_minus.append([(i_a, 1)])
                else:
                    used[i_a] = True
                    used[j_b] = True
                    w_plus.append([(i_a, 1), (j_b, sig)])
                    w_minus.append([(i_a, 1), (j_b, -sig)])

            if len(w_plus) + len(w_minus) != sz:
                return False, f"s-splitting dimension mismatch on chi={chi}", block_sizes

            def project_sparse(
                basis_l: list[list[tuple[int, int]]],
                basis_r: list[list[tuple[int, int]]],
            ) -> list[list[int]]:
                out = [[0] * len(basis_r) for _ in range(len(basis_l))]
                for r_i, col_l in enumerate(basis_l):
                    for c_i, col_r in enumerate(basis_r):
                        tot = 0
                        for idx_l, coef_l in col_l:
                            row_l = m_chi[idx_l]
                            for idx_r, coef_r in col_r:
                                tot += coef_l * coef_r * row_l[idx_r]
                        out[r_i][c_i] = tot
                return out

            # Explicitly verify exact zero cross-block W_+^T M_chi W_- == 0
            if w_plus and w_minus:
                cross = project_sparse(w_plus, w_minus)
                for r_i, row in enumerate(cross):
                    for c_i, val in enumerate(row):
                        if val != 0:
                            return (
                                False,
                                f"Nonzero s-cross-block ({r_i},{c_i})={val} on chi={chi}",
                                block_sizes,
                            )

            for tag, basis in (("+", w_plus), ("-", w_minus)):
                if not basis:
                    continue
                sub = project_sparse(basis, basis)
                ok, msg = verify_exact_rational_psd(sub)
                if not ok:
                    return False, f"Block chi={chi}{tag} (size {len(basis)}) failed LDL^T: {msg}", block_sizes
                block_sizes.append(len(basis))

    block_sizes.sort(reverse=True)
    return True, f"All {len(block_sizes)} exact rational moment blocks verified PSD", block_sizes


def verify_nonexactness_certificate(cert: dict[str, Any]) -> dict[str, Any]:
    """Run full 100% zero-float verification of a Level-2 swap non-exactness certificate.

    Returns a structured verification report dict with `ok: bool` and exact rational bounds.
    """
    n = int(cert["n"])
    edges = normalize_edges(n, cert["edges"])
    u_cert = parse_fraction(cert["u_cert"])
    expected_l_cert = parse_fraction(cert["l_cert"])

    # 1. Exact upper bound lambda_max(H_G) <= u_cert (+ optional tight eigenvector)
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

    # 2. Reconstruct X_tilde from Aut(G) pair-orbits and compute exact rational objective l_cert
    states, idx = build_weight_space(n)
    d = len(states)
    orbit_gens = [tuple(int(x) for x in g) for g in cert["orbit_generators"]]
    orbit_weights = cert["orbit_weights"]
    try:
        x_tilde, trace = reconstruct_x_tilde_from_orbits(n, edges, orbit_gens, orbit_weights, states, idx)
    except (ValueError, TypeError) as exc:
        return {"ok": False, "stage": "reconstruct_x", "message": str(exc)}
    if trace <= 0:
        return {"ok": False, "stage": "trace", "message": f"Non-positive trace {trace}"}

    h_mat = build_hamiltonian_sz(n, edges, states, idx)
    obj_num = 0
    for i in range(d):
        xi = x_tilde[i]
        hi = h_mat[i]
        for j in range(d):
            obj_num += xi[j] * hi[j]
    l_cert = Fraction(obj_num, trace)
    if l_cert != expected_l_cert:
        return {
            "ok": False,
            "stage": "objective_match",
            "message": f"Computed l_cert={l_cert} != recorded {expected_l_cert}",
        }
    if l_cert <= u_cert:
        return {
            "ok": False,
            "stage": "strict_gap",
            "message": f"Not strictly non-exact: l_cert={l_cert} <= u_cert={u_cert}",
        }

    # 3. Exact rational PSD certification of M(X_tilde) across complete orthogonal symmetry blocks
    block_invs = [tuple(int(x) for x in g) for g in cert["block_involutions"]]
    norm_raw = cert.get("normalizing_involution")
    norm_inv = tuple(int(x) for x in norm_raw) if norm_raw is not None else None
    ok_m, msg_m, block_sizes = verify_moment_matrix_psd_blocks(
        n, edges, x_tilde, block_invs, norm_inv
    )
    if not ok_m:
        return {"ok": False, "stage": "moment_psd", "message": msg_m}

    gap = l_cert - u_cert
    return {
        "ok": True,
        "id": cert["id"],
        "n": n,
        "num_edges": len(edges),
        "u_cert": str(u_cert),
        "l_cert": str(l_cert),
        "gap": str(gap),
        "trace": trace,
        "num_orbits": len(orbit_weights),
        "block_sizes": block_sizes,
        "num_blocks": len(block_sizes),
        "moment_dim": sum(block_sizes),
        "upper_bound_msg": msg_u,
        "moment_psd_msg": msg_m,
    }


EXPECTED_EXACT_BASELINE_IDS: tuple[str, ...] = (
    "k3_complete",
    "k4_complete",
    "k5_complete",
    "k8_complete",
)
EXPECTED_K9_BASELINE_ID: str = "k9_complete"
EXPECTED_FLAGSHIP_NON_COMPLETE_IDS: tuple[str, ...] = (
    "k9_minus_2k3",
    "k9_minus_k3_2k2",
    "k9_minus_4k2",
    "k9_minus_k3_k2",
    "k9_minus_k3",
    "k9_minus_3k2",
    "k9_minus_2k2",
    "k9_minus_e",
)


def _unique_object_pairs(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for key, val in pairs:
        if key in out:
            raise ValueError(f"duplicate JSON key: {key!r}")
        out[key] = val
    return out


def load_json_strict(path: Path) -> Any:
    """Load UTF-8 LF-only JSON while rejecting CRLF and duplicate object keys at every nesting level."""
    raw = path.read_bytes()
    if b"\r" in raw:
        raise ValueError(f"CRLF/CR line endings are not permitted in {path}")
    return json.loads(raw.decode("utf-8"), object_pairs_hook=_unique_object_pairs)


def verify_complete_graph_degree1_swap_sos(n: int) -> tuple[bool, str, Fraction]:
    """Verify the exact degree-1 swap-SOS upper certificate for K_n on W_{floor(n/2)}:

        (n(n+2)/2) I - H_{K_n} = (2/(n+2)) sum_{i=0}^{n-1} (sum_{j != i} S_{ij} - ((n-4)/2) I)^2.

    Because each summand is a degree-1 Hermitian square in the swap algebra A_n and rho_0 on
    W_{floor(n/2)} is a faithful *-representation, this proves L_2^{swap}(K_n) <= n(n+2)/2
    with zero floating-point arithmetic (giving exact 40 for K_8 and 99/2 for K_9).
    """
    if n < 2:
        return False, f"invalid n={n}", Fraction(0)
    bound = Fraction(n * (n + 2), 2)
    states, idx = build_weight_space(n)
    d = len(states)
    edges = [(i, j) for i in range(n) for j in range(i + 1, n)]
    h_mat = build_hamiltonian_sz(n, edges, states, idx)
    scale = 2 * (n + 2)
    lhs_diag = int(bound * scale)
    rhs = [[0] * d for _ in range(d)]

    for i in range(n):
        rows_i: list[dict[int, int]] = []
        for r, s in enumerate(states):
            row_dict: dict[int, int] = {r: -(n - 4)}
            has_i = i in s
            for j in range(n):
                if j == i:
                    continue
                has_j = j in s
                if has_i == has_j:
                    c = r
                elif has_i:
                    c = idx[tuple(sorted(j if x == i else x for x in s))]
                else:
                    c = idx[tuple(sorted(i if x == j else x for x in s))]
                row_dict[c] = row_dict.get(c, 0) + 2
            rows_i.append(row_dict)
        for a in range(d):
            for k_mid, vak in rows_i[a].items():
                for b, vkb in rows_i[k_mid].items():
                    rhs[a][b] += vak * vkb

    for a in range(d):
        for b in range(d):
            lhs = (lhs_diag if a == b else 0) - scale * h_mat[a][b]
            if lhs != rhs[a][b]:
                return False, f"degree-1 swap SOS mismatch on K_{n} at ({a},{b}): {lhs} != {rhs[a][b]}", bound
    return True, f"Verified exact degree-1 swap SOS: L_2^swap(K_{n}) <= {bound}", bound


def verify_exact_baseline(entry: dict[str, Any]) -> dict[str, Any]:
    """Verify an exact baseline graph (K_3, K_4, K_5, K_8) with zero floats."""
    n = int(entry["n"])
    edges = normalize_edges(n, entry["edges"])
    u_cert = parse_fraction(entry["lambda_max"])
    eigvec = entry["eigenvector"]
    ok_u, msg_u, rayleigh = verify_hamiltonian_upper_bound(n, edges, u_cert, eigvec)
    if not ok_u:
        return {"ok": False, "stage": "upper_bound", "message": msg_u}
    if rayleigh != u_cert:
        return {
            "ok": False,
            "stage": "eigenvector",
            "message": f"Rayleigh quotient {rayleigh} != lambda_max {u_cert}",
        }
    sos_msg = "not_provided"
    if "sos_poly_terms" in entry and entry["sos_poly_terms"] is not None:
        ok_sos, sos_msg = verify_level2_polynomial_sos(n, edges, u_cert, entry["sos_poly_terms"])
        if not ok_sos:
            return {"ok": False, "stage": "level2_sos", "message": sos_msg}
    elif entry["id"] == "k8_complete":
        ok_sos, sos_msg, sos_bound = verify_complete_graph_degree1_swap_sos(8)
        if not ok_sos or sos_bound != u_cert:
            return {"ok": False, "stage": "level2_sos", "message": sos_msg}
    return {
        "ok": True,
        "id": entry["id"],
        "n": n,
        "num_edges": len(edges),
        "lambda_max": str(u_cert),
        "upper_bound_msg": msg_u,
        "sos_msg": sos_msg,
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


def verify_certificate_bundle(path: Path) -> dict[str, Any]:
    """Load and verify the entire certificates.json bundle with zero floating point."""
    try:
        data = load_json_strict(path)
    except (ValueError, OSError) as exc:
        return {"ok": False, "stage": "load_json_strict", "message": str(exc)}

    if not isinstance(data, dict):
        return {"ok": False, "stage": "schema", "message": "certificate bundle root must be a JSON object"}

    ok_b_ids, msg_b_ids = _check_portfolio_ids(data.get("exact_baselines"), EXPECTED_EXACT_BASELINE_IDS, "exact_baselines")
    if not ok_b_ids:
        return {"ok": False, "stage": "portfolio_completeness", "message": msg_b_ids}

    k9_entry = data.get("complete_baseline_k9")
    if not isinstance(k9_entry, dict) or k9_entry.get("id") != EXPECTED_K9_BASELINE_ID:
        return {"ok": False, "stage": "portfolio_completeness", "message": "missing or invalid complete_baseline_k9"}

    ok_f_ids, msg_f_ids = _check_portfolio_ids(
        data.get("flagship_non_complete"), EXPECTED_FLAGSHIP_NON_COMPLETE_IDS, "flagship_non_complete"
    )
    if not ok_f_ids:
        return {"ok": False, "stage": "portfolio_completeness", "message": msg_f_ids}

    baseline_results = [verify_exact_baseline(b) for b in data["exact_baselines"]]
    k9_result = verify_nonexactness_certificate(k9_entry)
    ok_k9_sos, msg_k9_sos, k9_sos_bound = verify_complete_graph_degree1_swap_sos(9)
    if k9_result["ok"] and (not ok_k9_sos or k9_sos_bound != parse_fraction(k9_result["l_cert"])):
        k9_result = {"ok": False, "stage": "k9_degree1_sos", "message": msg_k9_sos}
    elif k9_result["ok"]:
        k9_result["degree1_sos_upper_msg"] = msg_k9_sos

    flagship_results = [verify_nonexactness_certificate(c) for c in data["flagship_non_complete"]]
    all_ok = (
        all(r["ok"] for r in baseline_results)
        and k9_result["ok"]
        and all(r["ok"] for r in flagship_results)
    )
    return {
        "ok": all_ok,
        "exact_baselines": baseline_results,
        "complete_baseline_k9": k9_result,
        "flagship_non_complete": flagship_results,
    }
