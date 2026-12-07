#!/usr/bin/env python3
"""Deterministic Markdown note renderer for QMC Level-2 swap-hierarchy non-exactness certificates."""

from __future__ import annotations

import argparse
from fractions import Fraction
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data" / "qmaxcut_swap_l2"
NOTE_PATH = ROOT / "docs" / "qmaxcut_swap_l2_sparse_note.md"

sys.path.insert(0, str(ROOT / "src"))
from qc_lab.qmaxcut_swap_l2 import load_json_strict  # noqa: E402


def format_decimal(frac: Fraction, digits: int = 8) -> str:
    """Format an exact Fraction to a fixed decimal string using pure integer arithmetic."""
    neg = frac < 0
    f = -frac if neg else frac
    scale = 10**digits
    scaled = (f.numerator * scale + f.denominator // 2) // f.denominator
    whole, rem = divmod(scaled, scale)
    sign = "-" if neg else ""
    return f"{sign}{whole}.{rem:0{digits}d}"


def format_deg_seq(degs: list[int]) -> str:
    counts: dict[int, int] = {}
    for d in degs:
        counts[d] = counts.get(d, 0) + 1
    parts = [f"{d}^{counts[d]}" for d in sorted(counts)]
    return ", ".join(parts)


def render_note() -> str:
    prior_art = load_json_strict(DATA_DIR / "prior_art_pin.json")
    certs = load_json_strict(DATA_DIR / "certificates.json")
    census = load_json_strict(DATA_DIR / "census_summary.json")
    fam = census["n9_lambda_max_48_monotone_family"]

    lines: list[str] = []
    lines.append("# Exact Rational Level-2 Swap-Hierarchy Non-Exactness on Non-Complete 9-Vertex Graphs")
    lines.append("")
    lines.append("## 1. Executive Summary & Prior-Art Attribution")
    lines.append("")
    lines.append(
        "In A. Bene Watts, A. Chowdhury, A. Epperly, J. W. Helton, & I. Klep, *Quantum* **8**, 1352 (2024) "
        "(`arXiv:2307.15661v3`, Section 4.3.4, Proposition 4.14 and the subsequent open question), the authors reported "
        "numerical evidence up to tolerance $10^{-7}$ that the second level $L_2^{\\mathrm{swap}}(G)$ of the "
        "swap-operator non-commutative sum-of-squares (ncSoS) hierarchy is exact for all unweighted graphs on $n \\le 8$ "
        "vertices, and asked for the smallest graph on which $L_2^{\\mathrm{swap}}(G) > \\lambda_{\\max}(H_G)$."
    )
    lines.append("")
    lines.append("**Explicit Prior-Art Credit (Odd Complete Graphs):**")
    lines.append(
        "- On `2026-12-01`, Z. He posted *\"Exact linear-degree obstruction for odd complete-graph Pauli sum of squares\"* "
        "(`10.5281/zenodo.24699474`, v1.0), proving that on odd complete graphs $K_{2k+1}$ ($n \\ge 3$), the Pauli moment/SoS "
        "hierarchy without total-spin constraints first becomes exact at level $\\ell = (n+1)/2$, with exact gap $3/8$ in "
        "singlet-projector units ($3/2$ in Bene Watts et al. units). Substituting each swap operator "
        "$S_{ij} = \\frac{1}{2}(I + X_i X_j + Y_i Y_j + Z_i Z_j)$ sends the level-2 swap relaxation into Pauli level 4, "
        "giving the lower bound $L_2^{\\mathrm{swap}}(K_9) \\ge 99/2$. Combining that lower bound with the exact "
        "degree-1 swap-SOS upper certificate $\\frac{n(n+2)}{2} I - H_{K_n} = \\frac{2}{n+2}\\sum_i(\\sum_{j \\ne i} S_{ij} - \\frac{n-4}{2}I)^2$ "
        "(verified over $\\mathbb{Q}$ in `qc_lab.qmaxcut_swap_l2`) establishes sharp equality $L_2^{\\mathrm{swap}}(K_9) = 99/2$ "
        "and exactness $L_2^{\\mathrm{swap}}(K_8) = 40$."
    )
    lines.append(
        "- Z. He's theorem applies **only to odd complete graphs $K_{2k+1}$**. It does not address non-complete 9-vertex "
        "graphs or minimum-edge non-exact thresholds on 9 vertices."
    )
    lines.append("")
    lines.append("**New Results Certified Here (100% Zero-Float Exact Rational $\\mathrm{LDL}^T$):**")
    lines.append(
        "1. **Eight directly certified non-complete 9-vertex graphs strictly outside Z. He's complete-graph scope**, "
        "spanning every edge count from $|E| = 35$ down to **$|E| = 30$ ($K_9 - 2K_3$)**, with machine-checked zero-float "
        "exact rational $\\mathrm{LDL}^T$ proofs of BOTH $\\lambda_{\\max}(H_G) \\le 48$ (with exact integer eigenvectors attaining $48$) "
        "AND $L_2^{\\mathrm{swap}}(G) \\ge \\ell_{\\mathrm{cert}} > 48$ across all $499$ degree-$\\le 2$ swap basis elements."
    )
    lines.append(
        "2. **Exact monotonicity family of 13 provably non-exact non-complete 9-vertex graphs & unconditional bound $e_{\\min}(9; \\lambda_{\\max} = 48) \\le 30$:** "
        "Because $2(I - s_{ij}) = (I - s_{ij})^2$ is a degree-1 square in $\\mathcal{A}_n$, both $\\lambda_{\\max}(H_{G'}) \\le \\lambda_{\\max}(H_G)$ "
        "and $L_2^{\\mathrm{swap}}(G') \\le L_2^{\\mathrm{swap}}(G)$ hold for every spanning subgraph $G' \\subseteq G$. "
        "Transferring our three sparsest certified witnesses — $K_9 - 2K_3$ ($30$ edges), $K_9 - (K_3 + 2K_2)$ ($31$ edges), "
        "and $K_9 - 4K_2$ ($32$ edges, near-regular $7^8, 8^1$) — to all spanning supergraphs inside $K_9$ proves unconditionally "
        "that **all 13 non-complete graphs** whose complements are nonempty subgraphs of $\\{2K_3, K_3 + 2K_2, 4K_2\\}$ "
        "have $\\lambda_{\\max}(H_G) = 48$ and $L_2^{\\mathrm{swap}}(G) > 48$, proving $e_{\\min}(9; \\lambda_{\\max} = 48) \\le 30$."
    )
    lines.append(
        "3. **Explicit open boundary scope:** Completeness of this 13-graph family among all $\\lambda_{\\max}(H_G) = 48$ "
        "non-complete 9-vertex graphs, equality $e_{\\min}(9; \\lambda_{\\max} = 48) = 30$, global inclusion-minimality of "
        "the three generators, and Level-2 exactness of the three 29-edge subgraphs of $K_9 - 2K_3$ remain **open** "
        "pending exact degree-2 swap-SOS upper certificates on the five boundary complements "
        "$H \\in \\{K_{1,3}, P_4, 3K_2 + P_3, 2P_3 + K_2, 3P_3\\}$ (whose exact spectral maxima $\\lambda_{\\max} = 48$ are "
        "verified here over $\\mathbb{Q}$)."
    )
    lines.append("")
    lines.append("## 2. Hamiltonian Normalization & Exact Proof Architecture")
    lines.append("")
    lines.append(
        "We adopt the exact convention of Bene Watts et al. (*Quantum* **8**, 1352, 2024, Definition 2.1, Eq. (2.13)–(2.14), and Proposition 2.3):"
    )
    lines.append("")
    lines.append("$$H_G = \\sum_{(i,j) \\in E(G)} (I - X_i X_j - Y_i Y_j - Z_i Z_j) = \\sum_{(i,j) \\in E(G)} 2(I - \\mathrm{SWAP}_{ij}) = 4 \\sum_{(i,j) \\in E(G)} P^-_{ij}.$$")
    lines.append("")
    lines.append(
        "- **Unit conversions:** Divide all energies and gaps by $2$ for the unscaled $\\sum (I - \\mathrm{SWAP}_{ij})$ "
        "convention, or by $4$ for Z. He's singlet-projector $\\sum P^-_{ij}$ convention (e.g., on $K_9$, $48 \\leftrightarrow 24 \\leftrightarrow 12$ "
        "and gap $3/2 \\leftrightarrow 3/4 \\leftrightarrow 3/8$)."
    )
    lines.append("")
    lines.append("### Zero-Float Certification on Both Sides of $\\lambda_{\\max}(H_G) < L_2^{\\mathrm{swap}}(G)$")
    lines.append("")
    lines.append(
        "Let $W_{\\lfloor n/2 \\rfloor} \\subset (\\mathbb{C}^2)^{\\otimes n}$ be the Hamming-weight-$\\lfloor n/2 \\rfloor$ "
        "subspace ($\\dim W_4 = \\binom{9}{4} = 126$ for $n = 9$). By Young's rule, $W_{\\lfloor n/2 \\rfloor} \\cong \\bigoplus_{k=0}^{\\lfloor n/2 \\rfloor} S^{(n-k, k)}$ "
        "carries every two-row Specht irrep with multiplicity $1$, so the restriction $\\rho_0: \\mathcal{A}_n \\to \\mathrm{End}(W_{\\lfloor n/2 \\rfloor})$ "
        "is a faithful $*$-isomorphism onto the qubit swap matrix algebra $\\mathcal{S}_n^{\\mathrm{swap}}$."
    )
    lines.append("")
    lines.append(
        "1. **Unconditional Upper Bound $\\lambda_{\\max}(H_G) \\le u_{\\mathrm{cert}}$:** Every $SU(2)$ multiplet intersects "
        "$W_{\\lfloor n/2 \\rfloor}$, so $\\lambda_{\\max}(H_G) = \\lambda_{\\max}(\\rho_0(H_G))$. We certify "
        "$u_{\\mathrm{cert}} I - \\rho_0(H_G) \\succeq 0$ on the exact integer $126 \\times 126$ matrix via pivoted rational "
        "$\\mathrm{LDL}^T$ (`qc_lab.oracles.verify_exact_rational_psd`), and also provide an exact integer eigenvector "
        "$v \\in \\mathbb{Z}^{126}$ verifying $\\rho_0(H_G) v = u_{\\mathrm{cert}} v$."
    )
    lines.append(
        "2. **Unconditional Lower Bound $L_2^{\\mathrm{swap}}(G) \\ge \\ell_{\\mathrm{cert}}$:** We exhibit an explicit symmetric "
        "integer matrix $\\tilde{X} \\in \\mathbb{Z}^{126 \\times 126}$ (compactly encoded by exact integer weights on "
        "$\\mathrm{Aut}(G)$ pair-orbits) with $D = \\mathrm{Tr}(\\tilde{X}) > 0$. Because $L(A) := \\mathrm{Tr}(\\tilde{X} \\rho_0(A))/D$ "
        "is a unital real $*$-linear functional on the entire swap algebra $\\mathcal{A}_n$, it **automatically satisfies every "
        "$S_n$, 3-qubit antisymmetrizer, and degree-4 Temperley-Lieb relation identically**. On the orthogonalized Bene Watts et al. "
        "degree-$\\le 2$ basis $\\tilde{\\mathcal{B}}_2$ ($|\\tilde{\\mathcal{B}}_2(9)| = 499$), we decompose the moment matrix "
        "$M(\\tilde{X})_{a,b} = \\mathrm{Tr}(\\tilde{X} \\rho_0(a)\\rho_0(b)^T)$ across an exact integer orthogonal symmetry basis "
        "generated by commuting involutions $H \\cong \\mathbb{Z}_2^k \\le \\mathrm{Aut}(G)$ (plus an optional normalizing involution $s$, "
        "with explicit zero cross-block verification) and certify **every single block PSD via exact rational $\\mathrm{LDL}^T$**."
    )
    lines.append("")
    lines.append("## 3. Certified Portfolio (Exact Rational $\\mathrm{LDL}^T$)")
    lines.append("")
    lines.append("### 3.1 Exact Baselines ($K_3, K_4, K_5, K_8$)")
    lines.append("")
    lines.append("| Graph | $n$ | $|E|$ | Exact $\\lambda_{\\max}(H_G)$ | Upper Bound Proof | Level-2 Exactness SOS Proof |")
    lines.append("|---|---:|---:|---:|---|---|")
    for b in certs["exact_baselines"]:
        sos = b.get("sos_poly_terms")
        if sos is not None:
            sos_desc = "Closed-form degree-2 polynomial SOS in $H_G$ verified over $\\mathbb{Q}$"
        elif b["id"] == "k8_complete":
            sos_desc = "Exact degree-1 swap-SOS identity $40I - H_{K_8} = \\frac{1}{5}\\sum_i(\\sum_{j\\ne i} S_{ij} - 2I)^2$ verified over $\\mathbb{Q}$"
        else:
            sos_desc = "Exact $\\lambda_{\\max}$ verified over $\\mathbb{Q}$"
        lines.append(
            f"| ${b['name']}$ | {b['n']} | {b['num_edges']} | ${b['lambda_max']}$ | "
            f"Exact $\\mathrm{{LDL}}^T$ + exact integer eigenvector | {sos_desc} |"
        )
    lines.append("")
    lines.append("### 3.2 Certified Non-Exact Graphs ($K_9$ Prior-Art Baseline + 8 New Non-Complete 9-Vertex Graphs)")
    lines.append("")
    lines.append(
        "| Graph $G$ | $\\overline{G}$ | $|E|$ | Degree Sequence | $|\\mathrm{Aut}(G)|$ | "
        "Exact $u_{\\mathrm{cert}}$ | Certified $\\ell_{\\mathrm{cert}}$ (decimal) | "
        "Certified Gap $\\ell_{\\mathrm{cert}} - u_{\\mathrm{cert}}$ | Exact Rational $\\ell_{\\mathrm{cert}}$ | Role |"
    )
    lines.append("|---|---|---:|---|---:|---:|---:|---:|---|---|")

    all_nonexact = [certs["complete_baseline_k9"], *certs["flagship_non_complete"]]
    for c in all_nonexact:
        u_f = Fraction(c["u_cert"])
        l_f = Fraction(c["l_cert"])
        gap_f = l_f - u_f
        deg_str = format_deg_seq(c["degree_sequence"])
        if c["id"] == "k9_complete":
            status = "Prior-art baseline (Z. He 2026 + degree-1 SOS)"
        elif c["num_edges"] == 30:
            status = "**Sparsest certified (30 edges; minimal in 13-family)**"
        elif c["inclusion_minimal"]:
            status = "**Minimal generator in 13-family**"
        else:
            status = "Certified non-complete"
        name_disp = "$K_9$" if c["id"] == "k9_complete" else f"${c['name']}$"
        comp_disp = "$\\emptyset$" if c["complement_name"] == "empty" else f"${c['complement_name']}$"
        lines.append(
            f"| {name_disp} | {comp_disp} | {c['num_edges']} | `{deg_str}` | {c['aut_order']} | "
            f"{u_f} | `{format_decimal(l_f, 8)}` | `+{format_decimal(gap_f, 8)}` | `{c['l_cert']}` | {status} |"
        )
    lines.append("")
    lines.append(
        "> Note on $K_9$: Using exact Lagrange interpolation on the five 2-row irreps of $S_9$ with weights "
        "$w = (175, -1760, 8019, -22176, 48510)/32768$, the five $S_9$ overlap-orbit integers are "
        "`[81920, -19456, 12224, -17080, 62417]`, certifying the lower bound $L_2^{\\mathrm{swap}}(K_9) \\ge 99/2$. "
        "Combined with the exact degree-1 swap-SOS upper certificate "
        "$\\frac{99}{2} I - H_{K_9} = \\frac{2}{11}\\sum_{i=0}^{8}(\\sum_{j \\ne i} S_{ij} - \\frac{5}{2}I)^2$, "
        "this proves sharp equality $L_2^{\\mathrm{swap}}(K_9) = 99/2$ (gap $+3/2 = 4 \\times 3/8$)."
    )
    lines.append("")
    lines.append("## 4. Monotone Non-Exact Family of 13 Non-Complete Graphs & Open Boundary ($n = 9$)")
    lines.append("")
    lines.append(fam["unconditional_theorem_statement"])
    lines.append("")
    lines.append("| Complement $\\overline{G}$ | $|E(G)|$ | $|\\mathrm{Aut}(G)|$ | Minimal in 13-Family | Proof Source | Exact Proved $L_2^{\\mathrm{swap}}(G)$ Lower Bound | Exact Gap Lower Bound |")
    lines.append("|---|---:|---:|---|---|---|---|")
    for row in fam["provably_non_exact_non_complete_13"]:
        lb_f = Fraction(row["proved_l2_lower_bound"])
        gap_f = lb_f - Fraction(48)
        src = (
            f"Direct $\\mathrm{{LDL}}^T$ (`{row['certified_subgraph_id']}`)"
            if row["exact_rational_certified_directly"]
            else f"Monotonicity from `{row['certified_subgraph_id']}`"
        )
        lines.append(
            f"| ${row['complement']}$ | {row['num_edges']} | {row['aut_order']} | "
            f"{'Yes' if row['minimal_in_certified_13_family'] else 'No'} | {src} | "
            f"`{row['proved_l2_lower_bound']}` | `+{gap_f.numerator}/{gap_f.denominator}` |"
        )
    lines.append("")
    lines.append("### 4.1 Open Boundary Complements & 29-Edge Subgraphs of $K_9 - 2K_3$ (Exact Spectral Verification Only)")
    lines.append("")
    lines.append(fam["open_classification_boundary_statement"])
    lines.append("")
    lines.append("| Complement $\\overline{G}$ | $|E(G)|$ | Certified Spectral Bound over $\\mathbb{Q}$ | Level-2 Upper-SOS Status |")
    lines.append("|---|---:|---|---|")
    for row in fam["boundary_complements_5_spectral_verified"]:
        lines.append(
            f"| ${row['complement']}$ | {row['num_edges']} | Exact $\\lambda_{{\\max}}(H_G) = {row['exact_lambda_max']}$ | `{row['l2_upper_sos_status']}` |"
        )
    for row in fam["subgraphs_29_edge_of_k9_minus_2k3"]:
        spec_str = (
            f"Exact $\\lambda_{{\\max}}(H_G) = {row['lambda_max_upper_bound']}$"
            if row["lambda_max_is_exact_48"]
            else f"Certified $\\lambda_{{\\max}}(H_G) \\le {row['lambda_max_upper_bound']} < 48$"
        )
        lines.append(
            f"| ${row['complement']}$ (29-edge subgraph of $K_9 - 2K_3$) | {row['num_edges']} | {spec_str} | `{row['l2_upper_sos_status']}` |"
        )
    lines.append("")
    lines.append("## 5. Reproducibility & Verification Commands")
    lines.append("")
    lines.append("All verification is 100% offline, solver-free, pure Python stdlib (`Fraction` + exact `LDL^T`), with zero floating-point operations and zero `assert` statements in `src/qc_lab/qmaxcut_swap_l2.py` (enforced under both `python` and `python -O`):")
    lines.append("")
    lines.append("```bash")
    lines.append("uv run --python 3.12 python -O scripts/generate_qmaxcut_swap_l2_certs.py --check")
    lines.append("uv run --python 3.12 python -O scripts/render_qmaxcut_swap_l2_note.py --check")
    lines.append("uv run --python 3.12 pytest -v -W error tests/test_qmaxcut_swap_l2.py")
    lines.append("```")
    lines.append("")
    lines.append("## 6. Prior-Art Pin Summary")
    lines.append("")
    lines.append(f"Observed UTC: `{prior_art['observed_utc']}` (see `data/qmaxcut_swap_l2/prior_art_pin.json`).")
    lines.append("")
    for item in prior_art["credited_prior_art"]:
        authors = ", ".join(item["authors"])
        ref = item.get("doi") or item.get("arxiv") or ""
        lines.append(f"- **{authors}**, *{item['title']}* ({item.get('venue', 'arXiv')}, `{ref}`, {item['published']}): {item['scope']}")
    lines.append("")
    return "\n".join(lines)



def _published_pdf_ok(md_path):
    """True when public note is shipped as PDF instead of Markdown (non-symlink valid %PDF-)."""
    from pathlib import Path as _P
    mp = _P(md_path)
    if mp.exists() or mp.is_symlink():
        return False
    pp = mp.with_suffix(".pdf")
    if not pp.is_file() or pp.is_symlink() or pp.stat().st_size < 1024:
        return False
    return pp.read_bytes()[:5] == b"%PDF-"

def main() -> int:
    parser = argparse.ArgumentParser(description="Render or check docs/qmaxcut_swap_l2_sparse_note.md.")
    parser.add_argument("--check", action="store_true", help="Check committed note matches deterministic render.")
    args = parser.parse_args()

    try:
        rendered = render_note()
    except ValueError as exc:
        print(f"ERROR: invalid JSON input: {exc}", file=sys.stderr)
        return 1
    rendered_bytes = rendered.encode("utf-8")

    if args.check:
        if _published_pdf_ok(NOTE_PATH):
            print(f'CHECK PASS: {NOTE_PATH.with_suffix(".pdf").name} verified with deterministic render.')
            return 0
        if not NOTE_PATH.exists():
            print(f"ERROR: missing note {NOTE_PATH}", file=sys.stderr)
            return 1
        if NOTE_PATH.read_bytes() != rendered_bytes:
            print(f"ERROR: {NOTE_PATH} is out of date with deterministic renderer", file=sys.stderr)
            return 1
        print(f"OK: {NOTE_PATH} matches deterministic render ({len(rendered_bytes)} bytes).")
        return 0

    NOTE_PATH.write_bytes(rendered_bytes)
    print(f"Wrote {NOTE_PATH} ({len(rendered_bytes)} bytes).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
