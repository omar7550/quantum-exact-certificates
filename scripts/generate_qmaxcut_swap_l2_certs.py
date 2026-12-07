#!/usr/bin/env python3
"""Deterministic, solver-free checker/canonicalizer for Level-2 Swap-Hierarchy QMC certificates.

Uses ONLY pure Python stdlib and `qc_lab.qmaxcut_swap_l2` (100% zero-float exact rational LDL^T).
With `--check`, verifies:
  1. `data/qmaxcut_swap_l2/certificates.json` is canonically formatted (byte-for-byte reproducible).
  2. Every exact baseline (K_3, K_4, K_5, K_8), the K_9 complete baseline (credited to Z. He 2026),
     and every flagship non-complete 9-vertex certificate passes full zero-float verification.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
CERT_PATH = ROOT / "data" / "qmaxcut_swap_l2" / "certificates.json"


def canonical_json(data: dict) -> str:
    return json.dumps(data, indent=2) + "\n"


def main() -> int:
    parser = argparse.ArgumentParser(description="Verify/canonicalize QMC Level-2 swap certificates.")
    parser.add_argument(
        "--check",
        action="store_true",
        help="Verify committed certificates.json matches canonical serialization and passes zero-float LDL^T.",
    )
    args = parser.parse_args()

    sys.path.insert(0, str(ROOT / "src"))
    from qc_lab.qmaxcut_swap_l2 import load_json_strict, verify_certificate_bundle, verify_swap_algebra_relations

    if not CERT_PATH.exists():
        print(f"ERROR: missing certificate bundle {CERT_PATH}", file=sys.stderr)
        return 1

    try:
        data = load_json_strict(CERT_PATH)
    except ValueError as exc:
        print(f"ERROR: invalid JSON in {CERT_PATH}: {exc}", file=sys.stderr)
        return 1
    raw_bytes = CERT_PATH.read_bytes()
    canonical_bytes = canonical_json(data).encode("utf-8")

    if args.check:
        if raw_bytes != canonical_bytes:
            print(f"ERROR: {CERT_PATH} is not canonically formatted", file=sys.stderr)
            return 1
    else:
        if raw_bytes != canonical_bytes:
            CERT_PATH.write_bytes(canonical_bytes)

    ok_alg, msg_alg = verify_swap_algebra_relations(9)
    if not ok_alg:
        print(f"ERROR: swap algebra check failed: {msg_alg}", file=sys.stderr)
        return 1

    report = verify_certificate_bundle(CERT_PATH)
    if not report["ok"]:
        print(f"ERROR: certificate bundle verification failed:\n{json.dumps(report, indent=2)}", file=sys.stderr)
        return 1

    print(f"OK: verified {len(report['exact_baselines'])} exact baselines, K_9 baseline, and "
          f"{len(report['flagship_non_complete'])} flagship non-complete certificates (100% zero-float).")
    for r in [report["complete_baseline_k9"], *report["flagship_non_complete"]]:
        print(
            f"  {r['id']:18s} | n={r['n']} | |E|={r['num_edges']:2d} | "
            f"u={r['u_cert']} | l={r['l_cert']} | gap={r['gap']} | "
            f"blocks={r['num_blocks']} (max {r['block_sizes'][0]})"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
