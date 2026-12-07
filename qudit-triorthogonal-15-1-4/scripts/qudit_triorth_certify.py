"""Write (or check) the exact certificates of every code in data/qudit_triorthogonal/codes/.

For each code file the certificate records its SHA-256, the ranks over F_p, k, every single, pair
and triple condition of Definition 1 of arXiv:2610.29457v1, lambda, and the Z-distance by complete
enumeration of all weights 1..d with two independent counting methods, a minimum-weight witness
and the number A_d of minimum-weight Z-logicals (counted as vectors).  The baseline codes of
data/qudit_triorthogonal/baseline/baseline_codes.json are checked the same way.

usage: python scripts/qudit_triorth_certify.py [--check]
"""

from __future__ import annotations

import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))
from qc_lab.qudit_triorthogonal import (certify_code, parse_code_text, sha256_file,  # noqa: E402
                                       unit_coefficient_cost)

DATA = ROOT / "data" / "qudit_triorthogonal"
CODES = DATA / "codes"
CERTS = DATA / "certificates"
BASE = DATA / "baseline"

# claimed distance of each committed code file
CLAIMS = {"qt-p7-15-1-4.txt": 4}


def certificate(path: Path, d: int) -> dict:
    H, c, p = parse_code_text(path.read_text())
    cert = certify_code(H, c, p, d, naive_crosscheck=True)
    tri = cert["triorthogonality"]
    dist = cert["distance"]
    return {
        "name": path.stem,
        "file": f"data/qudit_triorthogonal/codes/{path.name}",
        "sha256": sha256_file(path),
        "parameters": f"[[{cert['n']},{cert['k']},{dist['d']}]]_{p}",
        "p": p,
        "n": cert["n"],
        "k": cert["k"],
        "d": dist["d"],
        "rows": cert["m_rows"],
        "stabilizer_rows_r": cert["r_stabilizer_rows"],
        "rank_H": cert["rank_H"],
        "rank_A": cert["rank_A"],
        "rows_independent": cert["rows_independent"],
        "coefficients_nonzero": cert["coefficients_nonzero"],
        "lambda": tri["lambda"],
        "conditions_checked": tri["conditions_checked"],
        "conditions_total": tri["conditions_total"],
        "violations": tri["violations"],
        "z_logicals_by_weight_method1": {str(w): v for w, v in dist["counts_by_weight"].items()},
        "z_logicals_by_weight_method2": {str(w): v for w, v in cert["naive_counts_by_weight"].items()},
        "A_d": dist["A_d"],
        "witness": dist["witness"],
        "unit_coefficient_cost": unit_coefficient_cost(c, p),
        "leading_coefficient_A_d_over_(p-1)^d": str(Fraction(dist["A_d"], (p - 1) ** dist["d"])),
        "certified": cert["certified"],
        "verifier": "src/qc_lab/qudit_triorthogonal.py (pure Python, integers mod p)",
    }


def baseline_certificates() -> list[dict]:
    base_file = BASE / "baseline_codes.json"
    if not base_file.exists():
        return []
    spec = json.loads(base_file.read_text())
    out = []
    for item in spec["codes"]:
        cert = certify_code(item["H"], item["c"], item["p"], item["d_claimed"], naive_crosscheck=True)
        dist = cert["distance"]
        out.append({
            "name": item["name"], "source": item["source"], "parameters": f"[[{cert['n']},{cert['k']},{dist['d']}]]_{item['p']}",
            "lambda": cert["triorthogonality"]["lambda"], "conditions_total": cert["triorthogonality"]["conditions_total"],
            "rows_independent": cert["rows_independent"], "k": cert["k"], "d": dist["d"], "A_d": dist["A_d"],
            "A_d_published": item["A_d_published"],
            "z_logicals_by_weight_method1": {str(w): v for w, v in dist["counts_by_weight"].items()},
            "z_logicals_by_weight_method2": {str(w): v for w, v in cert["naive_counts_by_weight"].items()},
            "unit_coefficient_cost": unit_coefficient_cost(item["c"], item["p"]),
            "leading_coefficient_A_d_over_(p-1)^d": str(Fraction(dist["A_d"], (item["p"] - 1) ** dist["d"])),
            "certified": cert["certified"], "A_d_matches_published": dist["A_d"] == item["A_d_published"],
        })
    return out


def main() -> None:
    check = "--check" in sys.argv
    results = {}
    for path in sorted(CODES.glob("*.txt")):
        results[path.name] = certificate(path, CLAIMS[path.name])
    base = baseline_certificates()
    ok = all(r["certified"] for r in results.values()) and all(b["certified"] and b["A_d_matches_published"] for b in base)
    if check:
        for name, cert in results.items():
            committed = json.loads((CERTS / (Path(name).stem + ".json")).read_text())
            if committed != cert:
                raise SystemExit(f"certificate differs: {name}")
        if base:
            committed = json.loads((BASE / "verifier_baseline.json").read_text())
            if committed != base:
                raise SystemExit("baseline verifier record differs")
    else:
        CERTS.mkdir(parents=True, exist_ok=True)
        for name, cert in results.items():
            (CERTS / (Path(name).stem + ".json")).write_text(json.dumps(cert, indent=1) + "\n")
        if base:
            (BASE / "verifier_baseline.json").write_text(json.dumps(base, indent=1) + "\n")
    for name, cert in results.items():
        print(f"{name}: {cert['parameters']} certified={cert['certified']} A_d={cert['A_d']}")
    for b in base:
        print(f"baseline {b['name']}: {b['parameters']} certified={b['certified']} A_d={b['A_d']} "
              f"(published {b['A_d_published']})")
    if not ok:
        raise SystemExit("CERTIFICATION FAILED")
    print("ALL CERTIFIED" + (" (committed files match)" if check else ""))


if __name__ == "__main__":
    main()
