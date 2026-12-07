"""Standalone zero-float, stdlib-only dual-engine verifier for the ATQ & Feynman Clifford+T frontier.

Verifies offline by default (Python 3.12 stdlib + strict ISO C11 -pedantic-errors -fsanitize=undefined):
  1. Exact integrity of prior_art_pin.json, frontier_records.json, C11 sources, and control .qc files.
  2. Full 2^n x 2^n Z[1/sqrt(2), i] DyadicCyclotomic unitary controls (mod5_4, barenco_tof_3, tof_3)
     via BOTH pure Python and ISO C11 arbitrary-precision BigInt UBSan.
  3. Full Regime A (qcla_mod_7_block2, n=59, h=0, T=100) dual-engine exact equivalence across all
     35,990 signature triples, Z/8Z moments, symplectic tableau, and exact factor-to-QASM parity rebinding.
  4. Regime B (hwb8, n_data=12, h=1103, n_tot=1115, T=2698) compressed/uncompressed SHA-256,
     strict OpenQASM 2.0 parse, legal Clifford+T gates, exact T-count, 0 internal Hadamards, CNOT count,
     exact 2,698-factor parity rebinding, and structured operational/post-selection metadata.
  5. Optional full 231,654,630-triple dual-engine equivalence against upstream hwb8.qc when supplied
     via `--hwb8-qc <path>` or fetched directly from the pinned upstream commit via `--fetch-hwb8`
     (strictly verified against SHA-256 26971cde288e304fc155ebe0a80fd5b40df6d4ebe72a77cde177376fe3c3b45c).
"""

from __future__ import annotations

import argparse
import gzip
import os
import subprocess
import sys
import tempfile
import urllib.request
from pathlib import Path
from typing import Any

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from clifford_t_atq_core import (
    Circuit,
    canonicalize_factors,
    circuit_to_qasm,
    circuit_unitary_exact,
    extract_qasm_t_factors,
    hadamard_gadgetize_circuit,
    parse_qasm_file,
    parse_qasm_text,
    preoptimize_and_gadgetize_qc,
    reject_symlinks,
    sha256_bytes,
    sha256_file,
    strict_json_load,
    synthesize_diagonal_phase_poly,
    synthesize_optimized_circuit,
    verify_full_circuit_pauli_equivalence,
    verify_hadamard_gadgetized_exact_small,
    verify_phase_poly_circuit_exact,
    verify_signature_tensor_equal,
    verify_unitary_equal_up_to_global_phase,
)

MOD_ROOT = SCRIPT_DIR.parent
DATA_DIR = MOD_ROOT / "data" / "atq_frontier"
PIN_PATH = DATA_DIR / "prior_art_pin.json"
RECORDS_PATH = DATA_DIR / "frontier_records.json"
REF_A_PATH = DATA_DIR / "atq_qcla_mod_7_block2_ref.json"

EXPECTED_SOURCES = frozenset(
    {
        "src/clifford_t_atq_lns.c",
        "src/clifford_t_atq_fasttodd.c",
        "src/clifford_t_atq_cp_fg.c",
        "src/clifford_t_atq_verify.c",
    }
)
EXPECTED_CONTROLS = ("mod5_4", "barenco_tof_3", "tof_3")
EXPECTED_REGIME_A = ("qcla_mod_7_block2",)
EXPECTED_REGIME_B = ("hwb8",)
REGIME_B_OP_MODEL = "pre_measurement_hadamard_gadgetized_unitary_with_all_zero_post_selection"


def _require(cond: bool, msg: str) -> None:
    if not cond:
        raise ValueError(msg)


def _strict_type_eq(a: Any, b: Any) -> bool:
    if type(a) is not type(b):
        return False
    if isinstance(a, dict):
        return len(a) == len(b) and all(k in b and _strict_type_eq(v, b[k]) for k, v in a.items())
    if isinstance(a, (list, tuple)):
        return len(a) == len(b) and all(_strict_type_eq(x, y) for x, y in zip(a, b))
    return bool(a == b)


def _run_c11(vbin: Path, mode: str, orig_qasm: Path, opt_qasm: Path, exp_t: int, n_data: int, h_anc: int) -> str:
    res = subprocess.run(
        [str(vbin), mode, str(orig_qasm), str(opt_qasm), str(exp_t), str(n_data), str(h_anc)],
        capture_output=True,
        text=True,
        check=False,
    )
    if res.returncode != 0:
        raise RuntimeError(f"C11 verifier failed ({mode}, {opt_qasm.name}):\n{res.stderr}\n{res.stdout}")
    out = res.stdout.strip()
    _require("C11_UBSAN_OK" in out, f"Unexpected C11 output: {out}")
    return out


def _get_c11_binary(tmp_dir: Path) -> Path:
    env_bin = os.environ.get("TCOUNT_ATQ_C_VERIFY")
    if env_bin:
        p = Path(env_bin)
        _require(p.is_file(), f"TCOUNT_ATQ_C_VERIFY not found: {p.name}")
        return p
    src = reject_symlinks(MOD_ROOT / "src" / "clifford_t_atq_verify.c", root=MOD_ROOT)
    bin_path = tmp_dir / "clifford_t_atq_verify"
    cc = os.environ.get("CC", "gcc")
    res = subprocess.run(
        [
            cc,
            "-std=c11",
            "-pedantic-errors",
            "-O3",
            "-Wall",
            "-Wextra",
            "-Werror",
            "-fsanitize=undefined",
            "-fno-sanitize-recover=all",
            str(src),
            "-o",
            str(bin_path),
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    if res.returncode != 0:
        raise RuntimeError(f"C11 compile failed:\n{res.stderr}")
    return bin_path


def verify_all(hwb8_qc: Path | None = None, fetch_hwb8: bool = False) -> int:
    pin = strict_json_load(PIN_PATH, root=MOD_ROOT)
    rec = strict_json_load(RECORDS_PATH, root=MOD_ROOT)
    ref_a = strict_json_load(REF_A_PATH, root=MOD_ROOT)

    _require(pin.get("schema") == "exact-clifford-t-synthesis/atq-frontier-prior-art-pin/v1", "Bad pin schema")
    _require(rec.get("schema") == "exact-clifford-t-synthesis/atq-frontier-records/v1", "Bad records schema")
    _require(
        _strict_type_eq(rec.get("prior_art_pin_sha256"), sha256_file(PIN_PATH, root=MOD_ROOT)),
        "prior_art_pin.json SHA mismatch",
    )

    src_map = rec.get("source_sha256")
    _require(isinstance(src_map, dict) and frozenset(src_map.keys()) == EXPECTED_SOURCES, "Source inventory mismatch")
    for rel in sorted(EXPECTED_SOURCES):
        _require(
            _strict_type_eq(sha256_file(MOD_ROOT / rel, root=MOD_ROOT), src_map[rel]),
            f"Source SHA mismatch: {rel}",
        )

    for qc_name, meta in pin["pinned_feynman_controls"].items():
        p = reject_symlinks(MOD_ROOT / meta["path"], root=MOD_ROOT)
        raw_b = p.read_bytes()
        _require(_strict_type_eq(len(raw_b), meta["bytes"]), f"Control byte-length mismatch: {qc_name}")
        _require(_strict_type_eq(sha256_bytes(raw_b), meta["sha256"]), f"Control SHA mismatch: {qc_name}")

    reg_a = rec.get("regime_a_records")
    reg_b = rec.get("regime_b_records")
    _require(
        isinstance(reg_a, list) and tuple(r.get("circuit") for r in reg_a if isinstance(r, dict)) == EXPECTED_REGIME_A,
        "Regime A inventory mismatch",
    )
    _require(
        isinstance(reg_b, list) and tuple(r.get("circuit") for r in reg_b if isinstance(r, dict)) == EXPECTED_REGIME_B,
        "Regime B inventory mismatch",
    )

    with tempfile.TemporaryDirectory(prefix="atq_frontier_verify_") as td:
        tmp_dir = Path(td)
        vbin = _get_c11_binary(tmp_dir)

        # 1. Small exact 2^n x 2^n Z[1/sqrt(2), i] controls
        controls: list[dict[str, Any]] = []
        for name in EXPECTED_CONTROLS:
            qc_path = reject_symlinks(DATA_DIR / "feynman_controls" / f"{name}.qc", root=MOD_ROOT)
            raw, preopt, blk = preoptimize_and_gadgetize_qc(qc_path)
            gad = hadamard_gadgetize_circuit(preopt)
            resynth = synthesize_optimized_circuit(blk, blk.factors)
            u_raw = circuit_unitary_exact(raw, max_qubits=6)
            u_pre = circuit_unitary_exact(preopt, max_qubits=6)
            k_pre = verify_unitary_equal_up_to_global_phase(u_raw, u_pre)
            k_gad = verify_hadamard_gadgetized_exact_small(raw, gad, max_total_qubits=8)
            k_res = verify_hadamard_gadgetized_exact_small(raw, resynth, max_total_qubits=8)
            u_gad = circuit_unitary_exact(gad, max_qubits=8)
            u_res = circuit_unitary_exact(resynth, max_qubits=8)
            k_full = verify_unitary_equal_up_to_global_phase(u_gad, u_res)
            alg = verify_full_circuit_pauli_equivalence(gad, resynth)

            p_raw = tmp_dir / f"ctrl_{name}_raw.qasm"
            p_gad = tmp_dir / f"ctrl_{name}_gad.qasm"
            p_res = tmp_dir / f"ctrl_{name}_res.qasm"
            p_raw.write_text(circuit_to_qasm(raw), encoding="utf-8", newline="\n")
            p_gad.write_text(circuit_to_qasm(gad), encoding="utf-8", newline="\n")
            p_res.write_text(circuit_to_qasm(resynth), encoding="utf-8", newline="\n")
            h_anc = preopt.internal_h_count()
            c_eq = _run_c11(vbin, "qasm-eq", p_gad, p_res, len(blk.factors), raw.n_qubits, h_anc)
            c_gad = _run_c11(vbin, "gad-small", p_raw, p_res, len(blk.factors), raw.n_qubits, h_anc)
            controls.append(
                {
                    "circuit": name,
                    "n_data": raw.n_qubits,
                    "h_anc": h_anc,
                    "n_tot": gad.n_qubits,
                    "raw_t": raw.t_count(),
                    "preopt_t": preopt.t_count(),
                    "py_preopt_omega_pow": k_pre,
                    "py_gad_proj_omega_pow": k_gad,
                    "py_resynth_proj_omega_pow": k_res,
                    "py_full_2ntot_omega_pow": k_full,
                    "py_triples_checked": alg["triples_checked"],
                    "c11_qasm_eq": c_eq,
                    "c11_gad_small": c_gad,
                }
            )
        _require(_strict_type_eq(rec.get("small_exact_dyadic_controls"), controls), "Control payload mismatch")

        # 2. Regime A: Full dual-engine verification against reference parities
        r_a = reg_a[0]
        name_a = r_a["circuit"]
        _require(_strict_type_eq(ref_a.get("circuit"), name_a), "Regime A reference circuit mismatch")
        n_a = ref_a["n"]
        ref_factors = canonicalize_factors(ref_a["factors"])
        opt_factors = canonicalize_factors(r_a["factors"])
        _require(_strict_type_eq(list(opt_factors), r_a["factors"]), "Non-canonical Regime A factors")
        _require(_strict_type_eq(len(opt_factors), r_a["verified_t"]), "Regime A T-count mismatch")
        _require(r_a["verified_t"] < r_a["prior_best_t"], "Regime A not a strict improvement")
        verify_signature_tensor_equal(n_a, ref_factors, opt_factors)

        qasm_a_path = MOD_ROOT / r_a["qasm_path"]
        _require(_strict_type_eq(sha256_file(qasm_a_path, root=MOD_ROOT), r_a["qasm_sha256"]), "Regime A QASM SHA mismatch")
        c_a = parse_qasm_file(qasm_a_path, root=MOD_ROOT)
        c_a.verify_clifford_t_legal()
        _require(c_a.n_qubits == n_a and c_a.h_count() == 0 and c_a.t_count() == r_a["verified_t"], "Regime A QASM check failed")
        _require(_strict_type_eq(c_a.cnot_count(), r_a["cnot_count"]), "Regime A CNOT mismatch")
        _require(_strict_type_eq(len(c_a.gates), r_a["total_gates"]), "Regime A total gates mismatch")
        _require(extract_qasm_t_factors(c_a) == opt_factors, "Regime A QASM factor rebinding failed")

        ref_parities = [(u, 1) for u in ref_factors]
        c_ref_a = Circuit(n_qubits=n_a, gates=tuple(synthesize_diagonal_phase_poly(n_a, ref_factors, ref_parities)))
        alg_a = verify_full_circuit_pauli_equivalence(c_ref_a, c_a)
        _require(_strict_type_eq(alg_a["triples_checked"], r_a["oracle1_triples"]), "Regime A triples mismatch")
        ph_a = verify_phase_poly_circuit_exact(n_a, ref_parities, c_a, exhaustive_max_n=14, seeded_trials=4096)
        _require(_strict_type_eq(ph_a["points_checked"], r_a["oracle1_phase_points"]), "Regime A phase points mismatch")

        p_ref_a = tmp_dir / "regA_ref.qasm"
        p_ref_a.write_text(circuit_to_qasm(c_ref_a), encoding="utf-8", newline="\n")
        c11_a = _run_c11(vbin, "qasm-eq", p_ref_a, qasm_a_path, r_a["verified_t"], n_a, 0)
        _require(_strict_type_eq(c11_a, r_a["oracle2_c11_ubsan"]), "Regime A C11 output mismatch")

        # 3. Regime B: Offline QASM + factor-rebinding verification, plus full upstream equivalence if hwb8.qc provided
        r_b = reg_b[0]
        _require(_strict_type_eq(r_b.get("operational_model"), REGIME_B_OP_MODEL), "Regime B operational_model mismatch")
        _require(_strict_type_eq(r_b.get("includes_measurements_or_feedforward"), False), "Regime B feed-forward flag mismatch")
        gz_path = reject_symlinks(MOD_ROOT / r_b["qasm_path"], root=MOD_ROOT)
        gz_bytes = gz_path.read_bytes()
        _require(_strict_type_eq(sha256_bytes(gz_bytes), r_b["qasm_gz_sha256"]), "Regime B .qasm.gz SHA mismatch")
        qasm_b_bytes = gzip.decompress(gz_bytes)
        _require(b"\r" not in qasm_b_bytes and b"\x00" not in qasm_b_bytes, "Regime B QASM CR/NUL rejected")
        _require(_strict_type_eq(sha256_bytes(qasm_b_bytes), r_b["qasm_uncompressed_sha256"]), "Regime B uncompressed SHA mismatch")

        opt_b_factors = canonicalize_factors([int(x, 16) for x in r_b["factors_hex"]])
        _require(_strict_type_eq([f"{u:x}" for u in opt_b_factors], r_b["factors_hex"]), "Non-canonical Regime B factors_hex")
        _require(_strict_type_eq(len(opt_b_factors), r_b["verified_t"]), "Regime B T-count mismatch")
        c_b = parse_qasm_text(qasm_b_bytes.decode("utf-8"))
        c_b.verify_clifford_t_legal()
        _require(c_b.n_qubits == r_b["n_tot"] == r_b["n_data"] + r_b["h_anc"], "Regime B qubit count mismatch")
        _require(c_b.t_count() == r_b["verified_t"] and c_b.internal_h_count() == 0, "Regime B T/internal-H mismatch")
        _require(_strict_type_eq(c_b.cnot_count(), r_b["cnot_count"]), "Regime B CNOT mismatch")
        _require(_strict_type_eq(len(c_b.gates), r_b["total_gates"]), "Regime B total gates mismatch")
        _require(extract_qasm_t_factors(c_b) == opt_b_factors, "Regime B QASM factor rebinding failed")

        hwb8_mode = "offline-qasm+factor-rebind"
        hwb8_path: Path | None = hwb8_qc
        if hwb8_path is None and fetch_hwb8:
            up = pin["upstream_hwb8_pin"]
            req = urllib.request.Request(up["url"], headers={"User-Agent": "exact-clifford-t-verify/1.0"})
            with urllib.request.urlopen(req, timeout=30) as resp:
                raw_qc = resp.read().replace(b"\r\n", b"\n")
            _require(_strict_type_eq(sha256_bytes(raw_qc), up["sha256"]), "Fetched hwb8.qc SHA-256 mismatch")
            hwb8_path = tmp_dir / "hwb8.qc"
            hwb8_path.write_bytes(raw_qc)

        if hwb8_path is not None:
            up = pin["upstream_hwb8_pin"]
            _require(_strict_type_eq(sha256_file(hwb8_path), up["sha256"]), "Supplied hwb8.qc SHA-256 mismatch")
            raw_b, preopt_b, blk_b = preoptimize_and_gadgetize_qc(hwb8_path)
            gad_b = hadamard_gadgetize_circuit(preopt_b)
            verify_signature_tensor_equal(blk_b.n_qubits, blk_b.factors, opt_b_factors)
            alg_b = verify_full_circuit_pauli_equivalence(gad_b, c_b)
            _require(_strict_type_eq(alg_b["triples_checked"], r_b["oracle1_triples"]), "Regime B triples mismatch")
            p_gad_b = tmp_dir / "regB_gad.qasm"
            p_opt_b = tmp_dir / "regB_opt.qasm"
            p_gad_b.write_text(circuit_to_qasm(gad_b), encoding="utf-8", newline="\n")
            p_opt_b.write_bytes(qasm_b_bytes)
            c11_b = _run_c11(vbin, "qasm-eq", p_gad_b, p_opt_b, r_b["verified_t"], raw_b.n_qubits, r_b["h_anc"])
            _require(_strict_type_eq(c11_b, r_b["oracle2_c11_ubsan"]), "Regime B C11 output mismatch")
            hwb8_mode = "full-dual-engine-231654630-triples"

    print(
        f"[OK] ATQ/Feynman frontier verified: 3 exact 2^n x 2^n controls + "
        f"qcla_mod_7_block2 (T=100, h=0, dual-engine) + hwb8 (T=2698, h=1103, {hwb8_mode})."
    )
    return 0


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Verify ATQ & Feynman Clifford+T frontier certificates.")
    parser.add_argument("--hwb8-qc", type=Path, default=None, help="Optional local path to upstream hwb8.qc.")
    parser.add_argument(
        "--fetch-hwb8",
        action="store_true",
        help="Fetch upstream hwb8.qc from pinned meamy/feynman commit and run full 231,654,630-triple dual-engine check.",
    )
    args = parser.parse_args(argv)
    return verify_all(hwb8_qc=args.hwb8_qc, fetch_hwb8=args.fetch_hwb8)


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
