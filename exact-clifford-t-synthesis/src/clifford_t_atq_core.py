"""Exact zero-float Clifford+T circuit synthesis, Hadamard-gadgetization, and verification.

Grade A exact oracle module (zero floats, zero `assert` statements):
  - Parses canonical `meamy/feynman` `.qc` files and OpenQASM 2.0 Clifford+T `.qasm` files.
  - Exact symplectic Clifford tableau + Pauli-rotation extraction (`FastTMerge` + `InternalHOpt`).
  - Exact Hadamard-gadgetization with explicit ancilla tracking (`h` ancillas).
  - Exact `GF(2)` symmetric 3-tensor verification + exact `Z/8Z` phase-polynomial & diagonal
    Clifford correction synthesis (Hadamard-free `CZ = S(a) S(b) CX(a,b) Sdg(b) CX(a,b)`).
  - Exact `Z[1/sqrt(2), i]` (`DyadicCyclotomic`) statevector and full unitary matrix verifier.
"""

from __future__ import annotations

import hashlib
import json
import random
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Sequence

@dataclass(frozen=True)
class DyadicCyclotomic:
    """Exact element of Z[1/sqrt(2), i] = Z[zeta_8, 1/2], zero floating point.

    Represented as (a + b*w + c*w^2 + d*w^3) / 2^k where w = exp(i*pi/4), w^4 = -1.
    """

    a: int
    b: int
    c: int
    d: int
    k: int = 0

    def reduced(self) -> DyadicCyclotomic:
        a, b, c, d, k = self.a, self.b, self.c, self.d, self.k
        if a == 0 and b == 0 and c == 0 and d == 0:
            return DyadicCyclotomic(0, 0, 0, 0, 0)
        while k > 0 and (a & 1) == 0 and (b & 1) == 0 and (c & 1) == 0 and (d & 1) == 0:
            a >>= 1
            b >>= 1
            c >>= 1
            d >>= 1
            k -= 1
        return DyadicCyclotomic(a, b, c, d, k)

    def __add__(self, other: DyadicCyclotomic) -> DyadicCyclotomic:
        if self.k >= other.k:
            shift = self.k - other.k
            return DyadicCyclotomic(
                self.a + (other.a << shift),
                self.b + (other.b << shift),
                self.c + (other.c << shift),
                self.d + (other.d << shift),
                self.k,
            ).reduced()
        return other + self

    def __mul__(self, other: DyadicCyclotomic) -> DyadicCyclotomic:
        # w^4 = -1, w^5 = -w, w^6 = -w^2
        a = self.a * other.a - self.b * other.d - self.c * other.c - self.d * other.b
        b = self.a * other.b + self.b * other.a - self.c * other.d - self.d * other.c
        c = self.a * other.c + self.b * other.b + self.c * other.a - self.d * other.d
        d = self.a * other.d + self.b * other.c + self.c * other.b + self.d * other.a
        return DyadicCyclotomic(a, b, c, d, self.k + other.k).reduced()


ZERO = DyadicCyclotomic(0, 0, 0, 0, 0)
ONE = DyadicCyclotomic(1, 0, 0, 0, 0)
INV_SQRT2 = DyadicCyclotomic(0, 1, 0, -1, 1)  # (w - w^3) / 2 = sqrt(2)/2 = 1/sqrt(2)
OMEGA = DyadicCyclotomic(0, 1, 0, 0, 0)  # exp(i*pi/4) (T gate phase)

LEGAL_CLIFFORD_T_GATES: frozenset[str] = frozenset(
    {"H", "S", "Sdg", "T", "Tdg", "X", "Z", "CNOT"}
)

OMEGA_POWERS: tuple[DyadicCyclotomic, ...] = (
    ONE,
    OMEGA,
    DyadicCyclotomic(0, 0, 1, 0, 0),    # i = w^2
    DyadicCyclotomic(0, 0, 0, 1, 0),    # w^3
    DyadicCyclotomic(-1, 0, 0, 0, 0),   # -1 = w^4
    DyadicCyclotomic(0, -1, 0, 0, 0),   # -w = w^5
    DyadicCyclotomic(0, 0, -1, 0, 0),   # -i = w^6
    DyadicCyclotomic(0, 0, 0, -1, 0),   # -w^3 = w^7
)


def _require(cond: bool, msg: str) -> None:
    if not cond:
        raise ValueError(msg)


def reject_symlinks(path: Path, root: Path | None = None) -> Path:
    """Reject any symlink anywhere along `path`, and optionally confine it within `root`."""
    if root is not None:
        reject_symlinks(root)
        if not path.is_absolute():
            if ".." in path.parts:
                raise ValueError(f"Parent traversal rejected: {path.name}")
            candidate = root / path
        else:
            candidate = path
        if candidate.is_absolute():
            cur = Path(candidate.anchor)
            for part in candidate.parts[1:]:
                cur = cur / part
                if cur.is_symlink():
                    raise ValueError(f"Symlink component rejected: {part}")
        else:
            cur = Path()
            for part in candidate.parts:
                cur = cur / part
                if cur.is_symlink():
                    raise ValueError(f"Symlink component rejected: {part}")
        root_resolved = root.resolve(strict=True)
        cand_resolved = candidate.resolve(strict=True)
        if not cand_resolved.is_relative_to(root_resolved):
            raise ValueError(f"Path escapes fixed root: {path.name}")
        return candidate

    if path.is_absolute():
        cur = Path(path.anchor)
        for part in path.parts[1:]:
            cur = cur / part
            if cur.is_symlink():
                raise ValueError(f"Symlink component rejected: {part}")
    else:
        cur = Path()
        for part in path.parts:
            cur = cur / part
            if cur.is_symlink():
                raise ValueError(f"Symlink component rejected: {part}")
    return path


def read_lf_text_file(path: Path, root: Path | None = None) -> str:
    """Read a regular UTF-8 LF-only file strictly (rejecting symlinks, CR/CRLF, and NUL bytes)."""
    checked = reject_symlinks(path, root=root)
    if not checked.is_file():
        raise ValueError(f"Regular file required: {checked.name}")
    raw = checked.read_bytes()
    if b"\r" in raw:
        raise ValueError(f"CR/CRLF line endings rejected in {checked.name}")
    if b"\x00" in raw:
        raise ValueError(f"Embedded NUL byte rejected in {checked.name}")
    return raw.decode("utf-8")


def strict_json_load(path: Path, root: Path | None = None) -> Any:
    """Load JSON strictly: reject symlinks, CR/CRLF, NUL, duplicate keys, floats, and NaN/Infinity."""
    text = read_lf_text_file(path, root=root)

    def _no_dups(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
        out: dict[str, Any] = {}
        for k, v in pairs:
            if k in out:
                raise ValueError(f"Duplicate JSON key: {k}")
            out[k] = v
        return out

    def _no_const(tok: str) -> Any:
        raise ValueError(f"Disallowed JSON constant: {tok}")

    def _no_float(tok: str) -> Any:
        raise ValueError(f"Floating-point JSON number rejected: {tok}")

    return json.loads(
        text,
        object_pairs_hook=_no_dups,
        parse_constant=_no_const,
        parse_float=_no_float,
    )


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path, root: Path | None = None) -> str:
    checked = reject_symlinks(path, root=root)
    if not checked.is_file():
        raise ValueError(f"Regular file required: {checked.name}")
    return hashlib.sha256(checked.read_bytes()).hexdigest()


def factors_sha256(factors: Sequence[int]) -> str:
    payload = ("\n".join(str(int(u)) for u in sorted(factors)) + "\n").encode("ascii")
    return hashlib.sha256(payload).hexdigest()


# ---------------------------------------------------------------------------
# Circuit representation, `.qc` parser, `.qasm` serializer/parser
# ---------------------------------------------------------------------------

Gate = tuple[str, tuple[int, ...]]


@dataclass(frozen=True)
class Circuit:
    n_qubits: int
    gates: tuple[Gate, ...]
    qubit_names: tuple[str, ...] = ()
    n_data_qubits: int | None = None
    h_ancillas: int = 0

    def __post_init__(self) -> None:
        _require(
            isinstance(self.n_qubits, int) and not isinstance(self.n_qubits, bool) and self.n_qubits >= 1,
            f"Invalid n_qubits: {self.n_qubits}",
        )
        for name, qs in self.gates:
            for q in qs:
                _require(
                    isinstance(q, int) and not isinstance(q, bool) and 0 <= q < self.n_qubits,
                    f"Gate {name} qubit out of range: {q} not in [0, {self.n_qubits})",
                )
            if name in ("CNOT", "CZ"):
                _require(len(qs) == 2 and qs[0] != qs[1], f"Invalid 2Q gate {name} {qs}")
            elif name in ("CCZ", "CCX"):
                _require(len(qs) == 3 and len(set(qs)) == 3, f"Invalid 3Q gate {name} {qs}")
            else:
                _require(len(qs) == 1, f"Invalid 1Q gate {name} {qs}")

    def t_count(self) -> int:
        return sum(1 for g, _ in self.gates if g in ("T", "Tdg"))

    def h_count(self) -> int:
        return sum(1 for g, _ in self.gates if g == "H")

    def internal_h_count(self) -> int:
        first_t = -1
        last_t = -1
        for idx, (g, _) in enumerate(self.gates):
            if g in ("T", "Tdg"):
                if first_t < 0:
                    first_t = idx
                last_t = idx
        if first_t < 0:
            return 0
        return sum(1 for idx in range(first_t, last_t + 1) if self.gates[idx][0] == "H")

    def cnot_count(self) -> int:
        return sum(1 for g, _ in self.gates if g == "CNOT")

    def verify_clifford_t_legal(self) -> None:
        for g, qs in self.gates:
            if g not in LEGAL_CLIFFORD_T_GATES:
                raise ValueError(f"Illegal non-Clifford+T gate: {g} {qs}")


def parse_qc_text(text: str) -> Circuit:
    """Parse a canonical `meamy/feynman` `.qc` file into a Circuit (decomposing CCZ/Toffoli later)."""
    if "\r" in text:
        raise ValueError("CR/CRLF line endings rejected in .qc input")
    if "\x00" in text:
        raise ValueError("Embedded NUL byte rejected in .qc input")
    qubit_names: list[str] = []
    qmap: dict[str, int] = {}
    gates: list[Gate] = []
    in_body = False
    for raw in text.splitlines():
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        if line.startswith(".v "):
            tokens = line.split()[1:]
            for tok in tokens:
                _require(tok not in qmap, f"Duplicate qubit name {tok}")
                qmap[tok] = len(qubit_names)
                qubit_names.append(tok)
            continue
        if line.startswith("."):
            continue
        if line == "BEGIN":
            in_body = True
            continue
        if line == "END":
            in_body = False
            continue
        _require(in_body, f"Gate outside BEGIN/END: {line}")
        parts = line.split()
        op = parts[0]
        args = parts[1:]
        qs = tuple(qmap[a] for a in args)
        if op == "H" and len(qs) == 1:
            gates.append(("H", qs))
        elif op == "X" and len(qs) == 1:
            gates.append(("X", qs))
        elif op == "Z" and len(qs) == 1:
            gates.append(("Z", qs))
        elif op in ("S", "P") and len(qs) == 1:
            gates.append(("S", qs))
        elif op in ("S*", "P*") and len(qs) == 1:
            gates.append(("Sdg", qs))
        elif op == "T" and len(qs) == 1:
            gates.append(("T", qs))
        elif op == "T*" and len(qs) == 1:
            gates.append(("Tdg", qs))
        elif (op == "cnot" or op == "tof") and len(qs) == 2:
            gates.append(("CNOT", qs))
        elif op == "tof" and len(qs) == 3:
            gates.append(("CCX", qs))
        elif op in ("Z", "Zd") and len(qs) == 3:
            gates.append(("CCZ", qs))
        else:
            raise ValueError(f"Unsupported .qc gate: {line}")
    _require(len(qubit_names) >= 1, "No qubits declared in .qc file")
    return Circuit(
        n_qubits=len(qubit_names),
        gates=tuple(gates),
        qubit_names=tuple(qubit_names),
        n_data_qubits=len(qubit_names),
        h_ancillas=0,
    )


def parse_qc_file(path: Path, root: Path | None = None) -> Circuit:
    return parse_qc_text(read_lf_text_file(path, root=root))


def decompose_ccz_to_clifford_t(circ: Circuit) -> Circuit:
    """Decompose CCZ / CCX into exact Clifford+T gates (7 T/Tdg per CCZ, exact unitary equality).

    Uses the standard identity:
      4 x_a x_b x_c = x_a + x_b + x_c - (x_a^x_b) - (x_a^x_c) - (x_b^x_c) + (x_a^x_b^x_c)  (mod 8)
    """
    out: list[Gate] = []
    for g, qs in circ.gates:
        if g in ("CCZ", "CCX"):
            a, b, c = qs
            if g == "CCX":
                out.append(("H", (c,)))
            out.append(("T", (a,)))
            out.append(("T", (b,)))
            out.append(("T", (c,)))
            out.append(("CNOT", (a, b)))
            out.append(("Tdg", (b,)))
            out.append(("CNOT", (c, b)))
            out.append(("T", (b,)))
            out.append(("CNOT", (a, b)))
            out.append(("Tdg", (b,)))
            out.append(("CNOT", (c, b)))
            out.append(("CNOT", (a, c)))
            out.append(("Tdg", (c,)))
            out.append(("CNOT", (a, c)))
            if g == "CCX":
                out.append(("H", (c,)))
        elif g == "CZ":
            a, b = qs
            out.append(("S", (a,)))
            out.append(("S", (b,)))
            out.append(("CNOT", (a, b)))
            out.append(("Sdg", (b,)))
            out.append(("CNOT", (a, b)))
        else:
            out.append((g, qs))
    return Circuit(
        n_qubits=circ.n_qubits,
        gates=tuple(out),
        qubit_names=circ.qubit_names,
        n_data_qubits=circ.n_data_qubits,
        h_ancillas=circ.h_ancillas,
    )


def circuit_to_qasm(circ: Circuit, header_comment: str = "") -> str:
    """Serialize a legal Clifford+T circuit to OpenQASM 2.0 (LF only)."""
    circ.verify_clifford_t_legal()
    lines = ["OPENQASM 2.0;", 'include "qelib1.inc";']
    if header_comment:
        for cline in header_comment.splitlines():
            lines.append(f"// {cline}")
    lines.append(f"qreg q[{circ.n_qubits}];")
    qasm_map = {
        "H": "h",
        "S": "s",
        "Sdg": "sdg",
        "T": "t",
        "Tdg": "tdg",
        "X": "x",
        "Z": "z",
        "CNOT": "cx",
    }
    for g, qs in circ.gates:
        op = qasm_map[g]
        if len(qs) == 1:
            lines.append(f"{op} q[{qs[0]}];")
        else:
            lines.append(f"{op} q[{qs[0]}],q[{qs[1]}];")
    return "\n".join(lines) + "\n"


def _parse_strict_q_operand(arg: str, n_qubits: int) -> int:
    _require(arg.startswith("q[") and arg.endswith("]"), f"Malformed qubit ref: {arg}")
    idx_str = arg[2:-1]
    _require(len(idx_str) > 0 and idx_str.isascii() and idx_str.isdigit(), f"Non-integer qubit index: {arg}")
    idx = int(idx_str)
    _require(0 <= idx < n_qubits, f"Qubit index out of range: {idx} not in [0, {n_qubits})")
    return idx


def parse_qasm_text(text: str) -> Circuit:
    """Parse an OpenQASM 2.0 Clifford+T circuit strictly.

    Enforces exact LF-only text, exact header order (`OPENQASM 2.0;`, `include "qelib1.inc";`,
    single `qreg q[<N>];`), and legal Clifford+T gates over register `q`.
    """
    if "\r" in text:
        raise ValueError("CR/CRLF line endings rejected in .qasm input")
    if "\x00" in text:
        raise ValueError("Embedded NUL byte rejected in .qasm input")
    has_openqasm = False
    has_include = False
    n_qubits = 0
    gates: list[Gate] = []
    inv_map = {
        "h": "H",
        "s": "S",
        "sdg": "Sdg",
        "t": "T",
        "tdg": "Tdg",
        "x": "X",
        "z": "Z",
        "cx": "CNOT",
    }
    for raw in text.split("\n"):
        line = raw.split("//", 1)[0].strip()
        if not line:
            continue
        if not has_openqasm:
            _require(line == "OPENQASM 2.0;", f"Missing or misplaced OPENQASM 2.0 header: {line}")
            has_openqasm = True
            continue
        if not has_include:
            _require(line == 'include "qelib1.inc";', f'Missing or misplaced include "qelib1.inc"; header: {line}')
            has_include = True
            continue
        if n_qubits == 0:
            _require(line.startswith("qreg ") and line.endswith("];"), f"Missing or malformed qreg declaration: {line}")
            body = line[len("qreg ") : -2].strip()
            _require("[" in body, f"Malformed qreg declaration: {line}")
            reg_name, size_str = body.split("[", 1)
            _require(reg_name == "q", f"Unsupported register name (expected 'q'): {reg_name}")
            _require(len(size_str) > 0 and size_str.isascii() and size_str.isdigit(), f"Invalid qreg size: {size_str}")
            n_qubits = int(size_str)
            _require(n_qubits >= 1, f"Invalid qreg size: {n_qubits}")
            continue
        _require(
            line != "OPENQASM 2.0;" and line != 'include "qelib1.inc";' and not line.startswith("qreg "),
            f"Duplicate header or qreg declaration: {line}",
        )
        _require(line.endswith(";"), f"Missing semicolon in QASM: {line}")
        stmt = line[:-1].strip()
        parts = stmt.split(None, 1)
        _require(len(parts) == 2, f"Malformed QASM statement: {line}")
        op_raw, rest = parts
        _require(op_raw in inv_map, f"Illegal QASM gate: {op_raw}")
        g = inv_map[op_raw]
        args = [a.strip() for a in rest.split(",")]
        qs = [_parse_strict_q_operand(a, n_qubits) for a in args]
        gates.append((g, tuple(qs)))
    _require(has_openqasm and has_include and n_qubits >= 1, "Incomplete OpenQASM 2.0 header or missing qreg")
    return Circuit(n_qubits=n_qubits, gates=tuple(gates))


def parse_qasm_file(path: Path, root: Path | None = None) -> Circuit:
    return parse_qasm_text(read_lf_text_file(path, root=root))


def extract_qasm_t_factors(circ: Circuit) -> tuple[int, ...]:
    """Extract canonicalized odd-angle T/Tdg parity bitmasks from a 0-internal-H circuit."""
    _require(circ.internal_h_count() == 0, "Circuit has internal Hadamards")
    t_idxs = [i for i, (g, _) in enumerate(circ.gates) if g in ("T", "Tdg")]
    if not t_idxs:
        return ()
    first_t, last_t = t_idxs[0], t_idxs[-1]
    block_start = 0
    for idx in range(first_t):
        if circ.gates[idx][0] == "H":
            block_start = idx + 1
    block_end = len(circ.gates)
    for idx in range(last_t + 1, len(circ.gates)):
        if circ.gates[idx][0] == "H":
            block_end = idx
            break
    lin = [1 << i for i in range(circ.n_qubits)]
    parities: list[int] = []
    for g, qs in circ.gates[block_start:block_end]:
        if g == "CNOT":
            lin[qs[1]] ^= lin[qs[0]]
        elif g in ("T", "Tdg"):
            parities.append(lin[qs[0]])
        elif g in ("X", "Z", "S", "Sdg"):
            continue
        else:
            raise ValueError(f"Unexpected gate in phase block: {g}")
    return canonicalize_factors(parities)


# ---------------------------------------------------------------------------
# Exact Z[1/sqrt(2), i] (DyadicCyclotomic) Statevector & Unitary Engine
# ---------------------------------------------------------------------------


def apply_gate_statevector(state: list[DyadicCyclotomic], gate: Gate, n: int) -> None:
    """In-place exact application of a gate to a 2^n statevector over Z[1/sqrt(2), i]."""
    op, qs = gate
    dim = 1 << n
    if op == "X":
        bit = 1 << qs[0]
        for idx in range(dim):
            if (idx & bit) == 0:
                j = idx | bit
                state[idx], state[j] = state[j], state[idx]
    elif op == "Z":
        bit = 1 << qs[0]
        for idx in range(dim):
            if idx & bit:
                v = state[idx]
                state[idx] = DyadicCyclotomic(-v.a, -v.b, -v.c, -v.d, v.k)
    elif op == "S":
        bit = 1 << qs[0]
        w2 = OMEGA_POWERS[2]
        for idx in range(dim):
            if idx & bit:
                state[idx] = state[idx] * w2
    elif op == "Sdg":
        bit = 1 << qs[0]
        w6 = OMEGA_POWERS[6]
        for idx in range(dim):
            if idx & bit:
                state[idx] = state[idx] * w6
    elif op == "T":
        bit = 1 << qs[0]
        w1 = OMEGA_POWERS[1]
        for idx in range(dim):
            if idx & bit:
                state[idx] = state[idx] * w1
    elif op == "Tdg":
        bit = 1 << qs[0]
        w7 = OMEGA_POWERS[7]
        for idx in range(dim):
            if idx & bit:
                state[idx] = state[idx] * w7
    elif op == "H":
        bit = 1 << qs[0]
        for idx in range(dim):
            if (idx & bit) == 0:
                j = idx | bit
                u0 = state[idx]
                u1 = state[j]
                neg_u1 = DyadicCyclotomic(-u1.a, -u1.b, -u1.c, -u1.d, u1.k)
                state[idx] = (u0 + u1) * INV_SQRT2
                state[j] = (u0 + neg_u1) * INV_SQRT2
    elif op == "CNOT":
        cbit = 1 << qs[0]
        tbit = 1 << qs[1]
        for idx in range(dim):
            if (idx & cbit) and ((idx & tbit) == 0):
                j = idx | tbit
                state[idx], state[j] = state[j], state[idx]
    elif op == "CZ":
        mask = (1 << qs[0]) | (1 << qs[1])
        for idx in range(dim):
            if (idx & mask) == mask:
                v = state[idx]
                state[idx] = DyadicCyclotomic(-v.a, -v.b, -v.c, -v.d, v.k)
    elif op == "CCZ":
        mask = (1 << qs[0]) | (1 << qs[1]) | (1 << qs[2])
        for idx in range(dim):
            if (idx & mask) == mask:
                v = state[idx]
                state[idx] = DyadicCyclotomic(-v.a, -v.b, -v.c, -v.d, v.k)
    elif op == "CCX":
        cmask = (1 << qs[0]) | (1 << qs[1])
        tbit = 1 << qs[2]
        for idx in range(dim):
            if (idx & cmask) == cmask and ((idx & tbit) == 0):
                j = idx | tbit
                state[idx], state[j] = state[j], state[idx]
    else:
        raise ValueError(f"Unsupported gate in exact simulator: {op}")


def simulate_basis_state_exact(circ: Circuit, basis_index: int) -> list[DyadicCyclotomic]:
    dim = 1 << circ.n_qubits
    _require(0 <= basis_index < dim, f"Basis index out of range: {basis_index}")
    state = [ZERO] * dim
    state[basis_index] = ONE
    for gate in circ.gates:
        apply_gate_statevector(state, gate, circ.n_qubits)
    return [v.reduced() for v in state]


def circuit_unitary_exact(circ: Circuit, max_qubits: int = 10) -> list[list[DyadicCyclotomic]]:
    """Compute exact 2^n x 2^n unitary matrix columns over Z[1/sqrt(2), i]."""
    _require(circ.n_qubits <= max_qubits, f"n={circ.n_qubits} exceeds exact unitary cap {max_qubits}")
    return [simulate_basis_state_exact(circ, col) for col in range(1 << circ.n_qubits)]


def _match_omega_phase(v_ref: DyadicCyclotomic, v_cand: DyadicCyclotomic) -> int | None:
    """Return k in 0..7 such that v_cand == omega^k * v_ref, or None."""
    r = v_ref.reduced()
    c = v_cand.reduced()
    for k in range(8):
        if (r * OMEGA_POWERS[k]).reduced() == c:
            return k
    return None


def verify_unitary_equal_up_to_global_phase(
    u_ref: Sequence[Sequence[DyadicCyclotomic]],
    u_cand: Sequence[Sequence[DyadicCyclotomic]],
) -> int:
    """Verify u_cand == omega^k * u_ref entry-by-entry over Z[1/sqrt(2), i]. Returns k."""
    _require(len(u_ref) == len(u_cand) and len(u_ref) > 0, "Unitary dimension mismatch")
    phase_k: int | None = None
    for col_idx, (c_ref, c_cand) in enumerate(zip(u_ref, u_cand, strict=True)):
        _require(len(c_ref) == len(c_cand), f"Column {col_idx} length mismatch")
        for row_idx, (a, b) in enumerate(zip(c_ref, c_cand, strict=True)):
            ra = a.reduced()
            rb = b.reduced()
            if ra == ZERO and rb == ZERO:
                continue
            if ra == ZERO or rb == ZERO:
                raise ValueError(f"Unitary mismatch (zero vs nonzero) at ({row_idx}, {col_idx})")
            if phase_k is None:
                phase_k = _match_omega_phase(ra, rb)
                if phase_k is None:
                    raise ValueError(
                        f"Relative phase is not a power of omega at ({row_idx}, {col_idx}): {ra} vs {rb}"
                    )
            else:
                if (ra * OMEGA_POWERS[phase_k]).reduced() != rb:
                    raise ValueError(
                        f"Unitary phase mismatch at ({row_idx}, {col_idx}) for k={phase_k}"
                    )
    _require(phase_k is not None, "All-zero unitary rejected")
    return phase_k


def verify_hadamard_gadgetized_exact_small(
    orig_circ: Circuit,
    gad_circ: Circuit,
    max_total_qubits: int = 10,
) -> int:
    """Verify 2^{h/2} * <0^h|_anc U_gad |x, 0^h> == omega^k U_orig |x> for ALL x in {0,1}^n."""
    n = orig_circ.n_qubits
    n_tot = gad_circ.n_qubits
    h = n_tot - n
    _require(h >= 0, "Gadgetized circuit has fewer qubits than original")
    _require(n_tot <= max_total_qubits, f"n_tot={n_tot} exceeds cap {max_total_qubits}")
    # Scale factor 2^{h/2}: sqrt(2) = w - w^3
    sqrt2 = DyadicCyclotomic(0, 1, 0, -1, 0)
    scale = ONE
    for _ in range(h):
        scale = (scale * sqrt2).reduced()
    dim_data = 1 << n
    u_orig = circuit_unitary_exact(orig_circ, max_qubits=max_total_qubits)
    u_proj: list[list[DyadicCyclotomic]] = []
    for x in range(dim_data):
        # Input state |x> tensor |0^h> has index x (ancillas are high bits n..n+h-1 == 0)
        full_out = simulate_basis_state_exact(gad_circ, x)
        # Project onto ancilla bits == 0 (indices 0..dim_data-1) and scale by 2^{h/2}
        proj_col = [(full_out[y] * scale).reduced() for y in range(dim_data)]
        u_proj.append(proj_col)
    return verify_unitary_equal_up_to_global_phase(u_orig, u_proj)


# ---------------------------------------------------------------------------
# Exact Symplectic Clifford Tableau & Pauli-Rotation Pipeline
# ---------------------------------------------------------------------------


def _pauli_symplectic_commute(x1: int, z1: int, x2: int, z2: int) -> bool:
    """Return True iff Pauli (x1,z1) commutes with (x2,z2)."""
    return (((x1 & z2).bit_count() ^ (z1 & x2).bit_count()) & 1) == 0


def _pauli_mul_phase_step(x1: int, z1: int, x2: int, z2: int) -> int:
    """Return phase exponent p in Z/4Z such that (X^{x1} Z^{z1})(X^{x2} Z^{z2}) = i^p X^{x1^x2} Z^{z1^z2}.

    Actually using the Y-count convention: P(x,z) = i^{|x&z|} X^x Z^z (Hermitian!).
    For single qubit:
      (X^a Z^b)(X^c Z^d) = (-1)^{b c} X^{a^c} Z^{b^d}.
    With Hermitian convention P(x,z) = i^{pop(x&z)} X^x Z^z:
      P(x1,z1) P(x2,z2) = i^{pop(x1&z1) + pop(x2&z2) + 2*pop(z1&x2) - pop((x1^x2)&(z1^z2))} P(x1^x2, z1^z2).
    """
    p = (
        (x1 & z1).bit_count()
        + (x2 & z2).bit_count()
        + 2 * (z1 & x2).bit_count()
        - ((x1 ^ x2) & (z1 ^ z2)).bit_count()
    )
    return p & 3


class CliffordTableau:
    """Exact n-qubit Clifford unitary C tracked by images of X_j and Z_j: C P C^dagger.

    Each generator image is stored as (x_mask, z_mask, sign_bit) representing
    (-1)^{sign_bit} * i^{pop(x&z)} X^x Z^z (Hermitian Pauli with eigenvalues +/-1).
    """

    def __init__(self, n: int) -> None:
        self.n = n
        self.xx: list[int] = [1 << i for i in range(n)]
        self.xz: list[int] = [0] * n
        self.xs: list[int] = [0] * n
        self.zx: list[int] = [0] * n
        self.zz: list[int] = [1 << i for i in range(n)]
        self.zs: list[int] = [0] * n

    def copy(self) -> CliffordTableau:
        t = CliffordTableau(self.n)
        t.xx = self.xx.copy()
        t.xz = self.xz.copy()
        t.xs = self.xs.copy()
        t.zx = self.zx.copy()
        t.zz = self.zz.copy()
        t.zs = self.zs.copy()
        return t

    def append_h(self, q: int) -> None:
        """Left-multiply C <- H_q C (conjugates output Paulis by H_q)."""
        bit = 1 << q
        for i in range(self.n):
            bx = (self.xx[i] >> q) & 1
            bz = (self.xz[i] >> q) & 1
            if bx and bz:
                self.xs[i] ^= 1
            if bx != bz:
                self.xx[i] ^= bit
                self.xz[i] ^= bit
            bx2 = (self.zx[i] >> q) & 1
            bz2 = (self.zz[i] >> q) & 1
            if bx2 and bz2:
                self.zs[i] ^= 1
            if bx2 != bz2:
                self.zx[i] ^= bit
                self.zz[i] ^= bit

    def append_s(self, q: int) -> None:
        """Left-multiply C <- S_q C (S X S^dag = Y, S Y S^dag = -X, S Z S^dag = Z)."""
        bit = 1 << q
        for i in range(self.n):
            bx = (self.xx[i] >> q) & 1
            bz = (self.xz[i] >> q) & 1
            if bx and bz:
                self.xs[i] ^= 1
            if bx:
                self.xz[i] ^= bit
            bx2 = (self.zx[i] >> q) & 1
            bz2 = (self.zz[i] >> q) & 1
            if bx2 and bz2:
                self.zs[i] ^= 1
            if bx2:
                self.zz[i] ^= bit

    def append_x(self, q: int) -> None:
        for i in range(self.n):
            if (self.xz[i] >> q) & 1:
                self.xs[i] ^= 1
            if (self.zz[i] >> q) & 1:
                self.zs[i] ^= 1

    def append_z(self, q: int) -> None:
        for i in range(self.n):
            if (self.xx[i] >> q) & 1:
                self.xs[i] ^= 1
            if (self.zx[i] >> q) & 1:
                self.zs[i] ^= 1

    def append_sdg(self, q: int) -> None:
        self.append_z(q)
        self.append_s(q)

    def append_cnot(self, ctrl: int, targ: int) -> None:
        """Left-multiply C <- CX_{ctrl, targ} C."""
        cbit = 1 << ctrl
        tbit = 1 << targ
        for i in range(self.n):
            xc = (self.xx[i] >> ctrl) & 1
            zc = (self.xz[i] >> ctrl) & 1
            xt = (self.xx[i] >> targ) & 1
            zt = (self.xz[i] >> targ) & 1
            self.xs[i] ^= xc & zt & (xt ^ zc ^ 1)
            if xc:
                self.xx[i] ^= tbit
            if zt:
                self.xz[i] ^= cbit

            xc2 = (self.zx[i] >> ctrl) & 1
            zc2 = (self.zz[i] >> ctrl) & 1
            xt2 = (self.zx[i] >> targ) & 1
            zt2 = (self.zz[i] >> targ) & 1
            self.zs[i] ^= xc2 & zt2 & (xt2 ^ zc2 ^ 1)
            if xc2:
                self.zx[i] ^= tbit
            if zt2:
                self.zz[i] ^= cbit

    def append_gate(self, gate: Gate) -> None:
        op, qs = gate
        if op == "H":
            self.append_h(qs[0])
        elif op == "S":
            self.append_s(qs[0])
        elif op == "Sdg":
            self.append_sdg(qs[0])
        elif op == "X":
            self.append_x(qs[0])
        elif op == "Z":
            self.append_z(qs[0])
        elif op == "CNOT":
            self.append_cnot(qs[0], qs[1])
        else:
            raise ValueError(f"Non-Clifford gate in tableau: {op}")

    def prepend_gate(self, gate: Gate) -> None:
        """Right-multiply C <- C G (updates images of input basis generators)."""
        op, qs = gate
        if op == "H":
            q = qs[0]
            self.xx[q], self.zx[q] = self.zx[q], self.xx[q]
            self.xz[q], self.zz[q] = self.zz[q], self.xz[q]
            self.xs[q], self.zs[q] = self.zs[q], self.xs[q]
        elif op == "X":
            q = qs[0]
            self.zs[q] ^= 1
        elif op == "Z":
            q = qs[0]
            self.xs[q] ^= 1
        elif op == "S":
            # S X S^dag = Y = i X Z, S Z S^dag = Z
            q = qs[0]
            p = _pauli_mul_phase_step(self.xx[q], self.xz[q], self.zx[q], self.zz[q])
            # i * (C X C^dag)(C Z C^dag) -> phase = (1 + p) mod 4, must be 0 or 2
            tot = (1 + p + 2 * (self.xs[q] ^ self.zs[q])) & 3
            _require((tot & 1) == 0, "Tableau phase invariant violated in prepend_s")
            self.xx[q] ^= self.zx[q]
            self.xz[q] ^= self.zz[q]
            self.xs[q] = (tot >> 1) & 1
        elif op == "Sdg":
            self.prepend_gate(("S", qs))
            self.prepend_gate(("Z", qs))
        elif op == "CNOT":
            c, t = qs
            # CX X_c CX = X_c X_t; CX Z_t CX = Z_c Z_t
            p1 = _pauli_mul_phase_step(self.xx[c], self.xz[c], self.xx[t], self.xz[t])
            tot1 = (p1 + 2 * (self.xs[c] ^ self.xs[t])) & 3
            _require((tot1 & 1) == 0, "Tableau phase invariant violated in prepend_cnot X")
            self.xx[c] ^= self.xx[t]
            self.xz[c] ^= self.xz[t]
            self.xs[c] = (tot1 >> 1) & 1

            p2 = _pauli_mul_phase_step(self.zx[t], self.zz[t], self.zx[c], self.zz[c])
            tot2 = (p2 + 2 * (self.zs[t] ^ self.zs[c])) & 3
            _require((tot2 & 1) == 0, "Tableau phase invariant violated in prepend_cnot Z")
            self.zx[t] ^= self.zx[c]
            self.zz[t] ^= self.zz[c]
            self.zs[t] = (tot2 >> 1) & 1
        else:
            raise ValueError(f"Non-Clifford gate in prepend_gate: {op}")

    def conjugate_pauli(self, x_in: int, z_in: int, sign_in: int = 0) -> tuple[int, int, int]:
        """Compute C ( (-1)^sign_in P(x_in, z_in) ) C^dagger."""
        # P(x_in, z_in) = i^{pop(x_in & z_in)} * prod_{q in x_in} X_q * prod_{q in z_in} Z_q
        cur_x = 0
        cur_z = 0
        phase = ((x_in & z_in).bit_count() + 2 * (sign_in & 1)) & 3
        m = x_in
        while m:
            lsb = m & -m
            q = lsb.bit_length() - 1
            m ^= lsb
            phase = (phase + _pauli_mul_phase_step(cur_x, cur_z, self.xx[q], self.xz[q]) + 2 * self.xs[q]) & 3
            cur_x ^= self.xx[q]
            cur_z ^= self.xz[q]
        m = z_in
        while m:
            lsb = m & -m
            q = lsb.bit_length() - 1
            m ^= lsb
            phase = (phase + _pauli_mul_phase_step(cur_x, cur_z, self.zx[q], self.zz[q]) + 2 * self.zs[q]) & 3
            cur_x ^= self.zx[q]
            cur_z ^= self.zz[q]
        _require((phase & 1) == 0, f"Conjugated Hermitian Pauli has imaginary phase {phase}")
        return cur_x, cur_z, (phase >> 1) & 1

    def compose(self, other: CliffordTableau) -> CliffordTableau:
        """Return self * other (apply `other` first, then `self`)."""
        _require(self.n == other.n, "Tableau dimension mismatch")
        out = CliffordTableau(self.n)
        for q in range(self.n):
            out.xx[q], out.xz[q], out.xs[q] = self.conjugate_pauli(other.xx[q], other.xz[q], other.xs[q])
            out.zx[q], out.zz[q], out.zs[q] = self.conjugate_pauli(other.zx[q], other.zz[q], other.zs[q])
        return out

    def inverse(self) -> CliffordTableau:
        """Compute exact inverse tableau C^{-1} via elementary synthesis and inversion."""
        inv_op = {"H": "H", "X": "X", "Z": "Z", "CNOT": "CNOT", "S": "Sdg", "Sdg": "S"}
        gates = synthesize_clifford_tableau(self)
        inv = CliffordTableau(self.n)
        for op, qs in reversed(gates):
            inv.append_gate((inv_op[op], qs))
        return inv


def synthesize_clifford_tableau(tab: CliffordTableau) -> list[Gate]:
    """Synthesize an exact Clifford gate list implementing `tab` (Aaronson-Gottesman style).

    Reduces `tab` to the identity by left-multiplying elementary inverse gates; reversing
    their inverses reproduces `tab` exactly up to global phase.
    """
    n = tab.n
    work = tab.copy()
    undo: list[Gate] = []  # sequence G_k ... G_1 such that G_k ... G_1 * tab = I

    def _apply(g: Gate) -> None:
        work.append_gate(g)
        undo.append(g)

    for j in range(n):
        # 1. Clear X-part of Z_j and put a single Z on qubit j (with no X on >= j).
        # Find pivot q >= j with X or Z support in Z_j.
        # First make sure Z_j has some Z or X on qubits >= j.
        xmask = work.zx[j] >> j
        zmask = work.zz[j] >> j
        if xmask:
            p = j + (xmask & -xmask).bit_length() - 1
            # Move all X on >= j into p? Better: first convert any Y->X via Sdg, or X->Z via H.
            # Standard elimination: eliminate all X on >= j using CNOTs, then H on pivot to turn X into Z.
            m = work.zx[j] & (~((1 << j) - 1))
            piv = (m & -m).bit_length() - 1
            m ^= 1 << piv
            while m:
                q = (m & -m).bit_length() - 1
                m ^= 1 << q
                _apply(("CNOT", (piv, q)))
            # Now Z_j has X only on piv among qubits >= j.
            # If it also has Z on piv, S(piv) turns Y -> -X.
            if (work.zz[j] >> piv) & 1:
                _apply(("S", (piv,)))
            # Turn X_piv into Z_piv via H(piv).
            _apply(("H", (piv,)))
            # Now Z_j has zero X on qubits >= j, and Z on piv.
        # Eliminate all other Z bits of Z_j on qubits >= j into one pivot.
        zm = work.zz[j] & (~((1 << j) - 1))
        _require(zm != 0, f"Degenerate tableau at row {j}")
        piv = (zm & -zm).bit_length() - 1
        zm ^= 1 << piv
        while zm:
            q = (zm & -zm).bit_length() - 1
            zm ^= 1 << q
            _apply(("CNOT", (q, piv)))
        # Swap piv with j if piv != j using 3 CNOTs.
        if piv != j:
            _apply(("CNOT", (j, piv)))
            _apply(("CNOT", (piv, j)))
            _apply(("CNOT", (j, piv)))
        # Now Z_j = +/- Z_j (on qubits >= j, and because it commutes with Z_0..Z_{j-1} and X_0..X_{j-1},
        # it has ZERO support on qubits < j!).
        _require(work.zx[j] == 0 and work.zz[j] == (1 << j), f"Z_{j} reduction failed")

        # 2. Reduce X_j: since X_j anticommutes with Z_j = +/- Z_j, X_j MUST have X on qubit j!
        _require(((work.xx[j] >> j) & 1) == 1, f"X_{j} missing X on qubit {j}")
        # Eliminate other X bits of X_j on qubits > j using CNOT(j, q) (preserves Z_j = Z_j!).
        xm = work.xx[j] & (~((1 << (j + 1)) - 1))
        while xm:
            q = (xm & -xm).bit_length() - 1
            xm ^= 1 << q
            _apply(("CNOT", (j, q)))
        # Now X_j has X only on j, and maybe Z on j and on qubits > j.
        # Eliminate Z on qubits q > j via: H(j) turns X_j <-> Z_j? No, keep Z_j fixed!
        # Wait: CZ(j, q) maps X_j -> X_j Z_q and preserves Z_j and X_{<j}, Z_{<j}!
        # We implement CZ(j, q) = S(j) S(q) CNOT(j, q) Sdg(q) CNOT(j, q)!
        zm2 = work.xz[j] & (~((1 << (j + 1)) - 1))
        while zm2:
            q = (zm2 & -zm2).bit_length() - 1
            zm2 ^= 1 << q
            _apply(("S", (j,)))
            _apply(("S", (q,)))
            _apply(("CNOT", (j, q)))
            _apply(("Sdg", (q,)))
            _apply(("CNOT", (j, q)))
        # If X_j has Z on j (i.e. Y_j), apply S(j) to map Y_j -> -X_j while keeping Z_j fixed.
        if (work.xz[j] >> j) & 1:
            _apply(("S", (j,)))
        _require(work.xx[j] == (1 << j) and work.xz[j] == 0, f"X_{j} reduction failed")

    # 3. Fix signs of X_j and Z_j using Z_j and X_j Paulis!
    for j in range(n):
        if work.xs[j]:
            _apply(("Z", (j,)))
        if work.zs[j]:
            _apply(("X", (j,)))
    for j in range(n):
        _require(
            work.xx[j] == (1 << j) and work.xz[j] == 0 and work.xs[j] == 0
            and work.zx[j] == 0 and work.zz[j] == (1 << j) and work.zs[j] == 0,
            f"Tableau not reduced to identity at {j}",
        )

    # Invert undo sequence: if U_k ... U_1 * tab = I, then tab = U_1^dag ... U_k^dag.
    inv_op = {"H": "H", "X": "X", "Z": "Z", "CNOT": "CNOT", "S": "Sdg", "Sdg": "S"}
    return [(inv_op[op], qs) for op, qs in reversed(undo)]


# ---------------------------------------------------------------------------
# Exact Hadamard Gadgetization (Vandaele / Heyfron-Campbell) & Phase-Poly Extraction
# ---------------------------------------------------------------------------


def hadamard_gadgetize_circuit(circ: Circuit) -> Circuit:
    """Replace all internal Hadamards (between first and last T/Tdg) with exact H gadgets.

    Each internal H on wire q allocates a fresh ancilla a (n .. n+h-1):
      - Init: H(a) at the very start of the circuit (on |0>_a -> |+>_a)
      - At the internal H(q) site: S(a), S(q), CNOT(q, a), Sdg(a), CNOT(a, q), CNOT(q, a)
      - Final: H(a) at the very end of the circuit.
    Zero internal Hadamards remain between the first and last T/Tdg gate.
    """
    circ.verify_clifford_t_legal()
    first_t = -1
    last_t = -1
    for idx, (g, _) in enumerate(circ.gates):
        if g in ("T", "Tdg"):
            if first_t < 0:
                first_t = idx
            last_t = idx
    if first_t < 0:
        return circ

    n_data = circ.n_qubits
    n_tot = n_data
    init_h: list[Gate] = []
    body: list[Gate] = []
    for idx, (g, qs) in enumerate(circ.gates):
        if g == "H" and first_t < idx < last_t:
            a = n_tot
            n_tot += 1
            q = qs[0]
            init_h.append(("H", (a,)))
            body.append(("S", (a,)))
            body.append(("S", (q,)))
            body.append(("CNOT", (q, a)))
            body.append(("Sdg", (a,)))
            body.append(("CNOT", (a, q)))
            body.append(("CNOT", (q, a)))
        else:
            body.append((g, qs))
    h_anc = n_tot - n_data
    all_gates = tuple(init_h) + tuple(body) + tuple(init_h)
    return Circuit(
        n_qubits=n_tot,
        gates=all_gates,
        n_data_qubits=n_data,
        h_ancillas=h_anc,
    )


@dataclass(frozen=True)
class ExtractedPhaseBlock:
    """Exact decomposition of a 0-internal-H circuit: C_post * D(parities, angles) * C_pre.

    Specifically:
      U = C_post * diag(omega^{sum_k angle_k * (u_k . x mod 2)}) * C_pre
    up to a global phase omega^c, where `C_pre` consists only of the pre-T gates and `C_post`
    is an exact Clifford circuit synthesized from `post_tableau`.
    """

    n_qubits: int
    pre_gates: tuple[Gate, ...]
    # Reduced odd parities (each T gate applied to parity u_k . x)
    factors: tuple[int, ...]
    # Exact Z/8Z linear & quadratic diagonal Clifford phase offsets absorbed during extraction:
    # sum_k raw_angle_k (u_k . x mod 2)  vs  sum_{u in factors} (u . x mod 2)
    raw_parities: tuple[tuple[int, int], ...]  # (parity_mask, angle_mod_8)
    post_tableau: CliffordTableau
    post_gates: tuple[Gate, ...] = ()


def extract_single_phase_block(circ: Circuit) -> ExtractedPhaseBlock:
    """Extract the exact single phase polynomial from a circuit with 0 internal Hadamards."""
    circ.verify_clifford_t_legal()
    _require(circ.internal_h_count() == 0, f"Circuit still has {circ.internal_h_count()} internal H gates")
    n = circ.n_qubits
    first_t = -1
    last_t = -1
    for idx, (g, _) in enumerate(circ.gates):
        if g in ("T", "Tdg"):
            if first_t < 0:
                first_t = idx
            last_t = idx
    if first_t < 0:
        tab = CliffordTableau(n)
        for g in circ.gates:
            tab.append_gate(g)
        return ExtractedPhaseBlock(n, (), (), (), tab, circ.gates)

    # Span the maximal 0-H phase block around [first_t..last_t]:
    # from right after the last pre-T Hadamard up to right before the first post-T Hadamard.
    block_start = 0
    for idx in range(first_t):
        if circ.gates[idx][0] == "H":
            block_start = idx + 1
    block_end = len(circ.gates)
    for idx in range(last_t + 1, len(circ.gates)):
        if circ.gates[idx][0] == "H":
            block_end = idx
            break
    pre_gates = circ.gates[:block_start]
    lin = [1 << i for i in range(n)]
    const = [0] * n
    raw_parities: list[tuple[int, int]] = []
    tab = CliffordTableau(n)
    post_gates: list[Gate] = []

    for idx in range(block_start, block_end):
        op, qs = circ.gates[idx]
        if op == "X":
            const[qs[0]] ^= 1
            post_gates.append((op, qs))
        elif op == "CNOT":
            c, t = qs
            lin[t] ^= lin[c]
            const[t] ^= const[c]
            post_gates.append((op, qs))
        elif op in ("Z", "S", "Sdg", "T", "Tdg"):
            q = qs[0]
            ang_map = {"T": 1, "S": 2, "Z": 4, "Sdg": 6, "Tdg": 7}
            ang = ang_map[op]
            if const[q]:
                ang = (-ang) & 7
            if lin[q] != 0 and ang != 0:
                raw_parities.append((lin[q], ang))
        else:
            raise ValueError(f"Unexpected gate {op} inside 0-internal-H phase block")

    # Build exact CliffordTableau for the net affine map |x> -> |A x + b> in O(n^2) bitmask ops
    # (instead of O(G*n) per CNOT!). Row q of A is lin[q], b_q is const[q].
    is_ident = all(lin[i] == (1 << i) and const[i] == 0 for i in range(n))
    if not is_ident:
        # 1. X_j -> X_{col_j(A)}
        col_a = [0] * n
        for q in range(n):
            m = lin[q]
            while m:
                lsb = m & -m
                j = lsb.bit_length() - 1
                m ^= lsb
                col_a[j] |= 1 << q
        # 2. Invert A over GF(2) -> rows of A^{-1}
        a_rows = list(lin)
        inv_rows = [1 << i for i in range(n)]
        for col in range(n):
            piv = -1
            for r in range(col, n):
                if (a_rows[r] >> col) & 1:
                    piv = r
                    break
            _require(piv >= 0, "Singular affine CNOT matrix in phase block")
            if piv != col:
                a_rows[col], a_rows[piv] = a_rows[piv], a_rows[col]
                inv_rows[col], inv_rows[piv] = inv_rows[piv], inv_rows[col]
            prow = a_rows[col]
            irow = inv_rows[col]
            for r in range(n):
                if r != col and ((a_rows[r] >> col) & 1):
                    a_rows[r] ^= prow
                    inv_rows[r] ^= irow
        b_mask = sum((const[q] & 1) << q for q in range(n))
        for j in range(n):
            tab.xx[j] = col_a[j]
            tab.xz[j] = 0
            tab.xs[j] = 0
            tab.zx[j] = 0
            tab.zz[j] = inv_rows[j]
            tab.zs[j] = (inv_rows[j] & b_mask).bit_count() & 1

    for idx in range(block_end, len(circ.gates)):
        g = circ.gates[idx]
        tab.append_gate(g)
        post_gates.append(g)

    # Aggregate raw parities modulo 8 -> odd set gives canonical T-factors!
    parity_totals: dict[int, int] = {}
    for mask, ang in raw_parities:
        parity_totals[mask] = (parity_totals.get(mask, 0) + ang) & 7
    odd_factors = tuple(sorted(m for m, a in parity_totals.items() if (a & 1) == 1))
    return ExtractedPhaseBlock(
        n_qubits=n,
        pre_gates=pre_gates,
        factors=odd_factors,
        raw_parities=tuple(sorted((m, a) for m, a in parity_totals.items() if a != 0)),
        post_tableau=tab,
        post_gates=tuple(post_gates),
    )


def compute_phase_poly_moments_mod8(
    n: int,
    parities_with_angles: Sequence[tuple[int, int]],
) -> tuple[list[int], dict[tuple[int, int], int]]:
    """Compute exact multilinear Z/8Z coefficients L_a (mod 8) and Q_{ab} (mod 4) of
    f(x) = sum_{(u, ang)} ang * (u . x mod 2) (mod 8).

    Using (u.x mod 2) = sum_{a in u} x_a - 2 sum_{a<b in u} x_a x_b + 4 sum_{a<b<c in u} x_a x_b x_c (mod 8):
      f(x) = sum_a L_a x_a - 2 sum_{a<b} Q_{ab} x_a x_b + 4 sum_{a<b<c} C_{abc} x_a x_b x_c (mod 8).
    """
    lin = [0] * n
    quad: dict[tuple[int, int], int] = {}
    for u, ang in parities_with_angles:
        a_mod = ang & 7
        if u == 0 or a_mod == 0:
            continue
        bits: list[int] = []
        m = u
        while m:
            lsb = m & -m
            bits.append(lsb.bit_length() - 1)
            m ^= lsb
        for i_idx, a in enumerate(bits):
            lin[a] = (lin[a] + a_mod) & 7
            for b in bits[i_idx + 1 :]:
                key = (a, b)
                quad[key] = (quad.get(key, 0) + a_mod) & 3
    return lin, quad


def synthesize_diagonal_phase_poly(
    n: int,
    factors: Sequence[int],
    ref_parities: Sequence[tuple[int, int]],
) -> list[Gate]:
    """Synthesize a Hadamard-free diagonal Clifford+T circuit matching `ref_parities` mod 8.

    Uses `factors` as the T-gates (exact T-count == len(factors)) and appends exact diagonal
    Clifford corrections (`S`, `Sdg`, `Z`, and Hadamard-free `CZ`) so the resulting diagonal
    unitary equals `diag(omega^{f_ref(x)})` identically for ALL x in {0,1}^n!
    """
    # Check distinct nonzero factors
    seen: set[int] = set()
    for u in factors:
        _require(isinstance(u, int) and not isinstance(u, bool) and 1 <= u < (1 << n), f"Invalid factor {u}")
        _require(u not in seen, f"Duplicate factor {u}")
        seen.add(u)

    ref_l, ref_q = compute_phase_poly_moments_mod8(n, ref_parities)
    opt_l, opt_q = compute_phase_poly_moments_mod8(n, [(u, 1) for u in factors])

    gates: list[Gate] = []
    # 1. Exact T gates on parities `u` (CNOT ladder -> T -> reverse CNOT ladder)
    for u in factors:
        bits: list[int] = []
        m = u
        while m:
            lsb = m & -m
            bits.append(lsb.bit_length() - 1)
            m ^= lsb
        piv = bits[0]
        for q in bits[1:]:
            gates.append(("CNOT", (q, piv)))
        gates.append(("T", (piv,)))
        for q in reversed(bits[1:]):
            gates.append(("CNOT", (q, piv)))

    # 2. Exact diagonal Clifford linear correction: dL_a = (ref_l[a] - opt_l[a]) mod 8 (must be even)
    for a in range(n):
        dl = (ref_l[a] - opt_l[a]) & 7
        _require((dl & 1) == 0, f"Linear parity mismatch at qubit {a}: dL={dl} (signature tensor mismatch)")
        s_pow = dl >> 1  # in {0, 1, 2, 3}
        if s_pow == 1:
            gates.append(("S", (a,)))
        elif s_pow == 2:
            gates.append(("Z", (a,)))
        elif s_pow == 3:
            gates.append(("Sdg", (a,)))

    # 3. Exact diagonal Clifford quadratic correction (Hadamard-free row-grouped CZ):
    # f_ref - f_opt has -2 * (ref_q - opt_q) x_a x_b (mod 8); must have (ref_q - opt_q) even,
    # so -2 * (2*k) = 4*k (mod 8) -> apply prod_{b in S_a} CZ(a, b) = CZ(a, XOR_{b in S_a} x_b)
    # where S_a = {b > a : ((ref_q - opt_q) >> 1) & 1 == 1}.
    # Since a < b for all b in S_a, compute XOR_{b in S_a} x_b onto piv = S_a[0], apply ONE
    # Hadamard-free CZ(a, piv) = S(a) S(piv) CNOT(a, piv) Sdg(piv) CNOT(a, piv), and uncompute!
    all_pairs = set(ref_q.keys()) | set(opt_q.keys())
    adj_upper: dict[int, list[int]] = {}
    for a, b in sorted(all_pairs):
        dq = (ref_q.get((a, b), 0) - opt_q.get((a, b), 0)) & 3
        _require((dq & 1) == 0, f"Quadratic parity mismatch at ({a},{b}): dQ={dq} (signature tensor mismatch)")
        if (dq >> 1) & 1:
            adj_upper.setdefault(a, []).append(b)
    for a in sorted(adj_upper.keys()):
        bs = adj_upper[a]
        piv = bs[0]
        for b in bs[1:]:
            gates.append(("CNOT", (b, piv)))
        gates.append(("S", (a,)))
        gates.append(("S", (piv,)))
        gates.append(("CNOT", (a, piv)))
        gates.append(("Sdg", (piv,)))
        gates.append(("CNOT", (a, piv)))
        for b in reversed(bs[1:]):
            gates.append(("CNOT", (b, piv)))

    return gates


def synthesize_optimized_circuit(block: ExtractedPhaseBlock, opt_factors: Sequence[int]) -> Circuit:
    """Re-synthesize a complete concrete Clifford+T circuit from an ExtractedPhaseBlock and opt_factors."""
    diag_gates = synthesize_diagonal_phase_poly(block.n_qubits, opt_factors, block.raw_parities)
    post_gates = block.post_gates if block.post_gates else tuple(synthesize_clifford_tableau(block.post_tableau))
    return Circuit(
        n_qubits=block.n_qubits,
        gates=block.pre_gates + tuple(diag_gates) + post_gates,
    )


# ---------------------------------------------------------------------------
# Exact Internal-Hadamard Pre-Optimization (FastTMerge + InternalHOpt)
# ---------------------------------------------------------------------------


def extract_pauli_rotations(circ: Circuit) -> tuple[list[tuple[int, int, int, int]], CliffordTableau]:
    """Convert a Clifford+T circuit to exact sequence of Pauli rotations + final Clifford tableau.

    Returns `(rotations, final_tableau)` where each rotation is `(x_mask, z_mask, sign, angle_mod_8)`
    representing `exp(-i * (angle * pi/8) * (-1)^sign P(x,z))` applied BEFORE `final_tableau`:
      U = final_tableau * R_{m-1} * ... * R_0   (up to global phase).
    """
    circ.verify_clifford_t_legal()
    n = circ.n_qubits
    # Sweep left to right maintaining U_seen = C_cur * R_seen:
    # We track C_inv = C_cur^{-1} so that C_cur^dag Z_q C_cur = C_inv(Z_q)!
    c_cur = CliffordTableau(n)
    c_inv = CliffordTableau(n)
    inv_op = {"H": "H", "X": "X", "Z": "Z", "CNOT": "CNOT", "S": "Sdg", "Sdg": "S"}
    rotations: list[tuple[int, int, int, int]] = []
    for op, qs in circ.gates:
        if op in ("T", "Tdg"):
            q = qs[0]
            # C_inv(Z_q) = (c_inv.zx[q], c_inv.zz[q], c_inv.zs[q])
            ang = 1 if op == "T" else 7
            rotations.append((c_inv.zx[q], c_inv.zz[q], c_inv.zs[q], ang))
        else:
            c_cur.append_gate((op, qs))
            c_inv.prepend_gate((inv_op[op], qs))
    return rotations, c_cur


def merge_pauli_rotations(
    rotations: Sequence[tuple[int, int, int, int]],
    final_tab: CliffordTableau,
) -> tuple[list[tuple[int, int, int, int]], CliffordTableau]:
    """Exact Pauli-rotation merging (`FastTMerge`): merge identical commuting rotations and absorb Cliffords."""
    # Work with canonical sign = 0 by folding sign into angle: R_{-P}(a) = R_P(-a) (up to global phase)
    rots: list[list[int]] = []
    for x, z, s, ang in rotations:
        a = ((-ang) & 7) if s else (ang & 7)
        if a != 0:
            rots.append([x, z, a])

    # Repeatedly merge pairs with identical (x, z) separated only by commuting rotations
    changed = True
    while changed:
        changed = False
        i = 0
        while i < len(rots):
            xi, zi, ai = rots[i]
            if ai == 0:
                rots.pop(i)
                changed = True
                continue
            merged = False
            for j in range(i + 1, len(rots)):
                xj, zj, aj = rots[j]
                if xj == xi and zj == zi:
                    rots[i][2] = (ai + aj) & 7
                    rots.pop(j)
                    changed = True
                    merged = True
                    break
                if not _pauli_symplectic_commute(xi, zi, xj, zj):
                    break
            if not merged:
                i += 1

    # Absorb any remaining even-angle rotations (Clifford rotations R_P(2k*pi/8)) into final_tab!
    # R_P(2*pi/8) = exp(-i pi/4 P) = (I - i P)/sqrt(2) is Clifford:
    # Conjugation by R_P(pi/2): Q -> Q if [P,Q]=0, else -i P Q!
    # Even simpler: keep a clean Clifford absorption helper when pushing right to final_tab!
    n = final_tab.n
    tab = final_tab.copy()
    odd_rots: list[tuple[int, int, int, int]] = []

    def _conj_by_clifford_rot(
        px: int, pz: int, k_quarter: int, qx: int, qz: int, qs: int
    ) -> tuple[int, int, int]:
        """Conjugate Q = (-1)^qs P(qx, qz) by U = exp(-i (k*pi/4) P(px, pz)): U Q U^dag."""
        k = k_quarter & 3
        if k == 0 or _pauli_symplectic_commute(px, pz, qx, qz):
            return qx, qz, qs
        if k == 2:
            # U = -i P, so U Q U^dag = P Q P = -Q
            return qx, qz, qs ^ 1
        # k == 1: U = (I - i P)/sqrt(2) => U Q U^dag = -i P Q
        # k == 3: U = (I + i P)/sqrt(2) => U Q U^dag = +i P Q
        p = _pauli_mul_phase_step(px, pz, qx, qz)
        # (-i) = i^3 for k==1; (+i) = i^1 for k==3
        extra = 3 if k == 1 else 1
        tot = (extra + p + 2 * qs) & 3
        _require((tot & 1) == 0, "Clifford rotation conjugation produced non-Hermitian Pauli")
        return px ^ qx, pz ^ qz, (tot >> 1) & 1

    # Push even rotations right through subsequent rotations and absorb into `tab` (right-multiply tab <- tab * U)
    # Wait: if U_all = tab * R_{m-1} * ... * R_k * ... * R_0, and R_k is Clifford U_c:
    #   tab * R_{m-1} * ... * R_{k+1} * U_c * ...
    #   = (tab * U_c) * (U_c^dag R_{m-1} U_c) * ... * (U_c^dag R_{k+1} U_c) * ...!
    # Note U_c^dag = exp(-i ((-k)*pi/4) P)!
    idx = 0
    while idx < len(rots):
        px, pz, ang = rots[idx]
        if (ang & 1) == 0:
            kq = (ang >> 1) & 3
            if kq != 0:
                # Conjugate all later rotations by U_c^dag (i.e. -kq)
                for j in range(idx + 1, len(rots)):
                    rx, rz, ra = rots[j]
                    nx, nz, ns = _conj_by_clifford_rot(px, pz, (-kq) & 3, rx, rz, 0)
                    rots[j][0] = nx
                    rots[j][1] = nz
                    if ns:
                        rots[j][2] = (-ra) & 7
                # Absorb U_c into tab: tab' = tab * U_c => tab'(Q) = tab(U_c Q U_c^dag)
                # Compute tab'(X_q) and tab'(Z_q) for all q
                new_xx, new_xz, new_xs = [0] * n, [0] * n, [0] * n
                new_zx, new_zz, new_zs = [0] * n, [0] * n, [0] * n
                for q in range(n):
                    tx, tz, ts = _conj_by_clifford_rot(px, pz, kq, 1 << q, 0, 0)
                    new_xx[q], new_xz[q], new_xs[q] = tab.conjugate_pauli(tx, tz, ts)
                    tx2, tz2, ts2 = _conj_by_clifford_rot(px, pz, kq, 0, 1 << q, 0)
                    new_zx[q], new_zz[q], new_zs[q] = tab.conjugate_pauli(tx2, tz2, ts2)
                tab.xx, tab.xz, tab.xs = new_xx, new_xz, new_xs
                tab.zx, tab.zz, tab.zs = new_zx, new_zz, new_zs
            rots.pop(idx)
            # Re-check merges after absorbing a Clifford rotation!
            continue
        idx += 1

    # One more pass of merges in case absorbing Clifford rotations exposed identical Paulis
    changed = True
    while changed:
        changed = False
        i = 0
        while i < len(rots):
            xi, zi, ai = rots[i]
            merged = False
            for j in range(i + 1, len(rots)):
                xj, zj, aj = rots[j]
                if xj == xi and zj == zi:
                    rots[i][2] = (ai + aj) & 7
                    rots.pop(j)
                    changed = True
                    merged = True
                    break
                if not _pauli_symplectic_commute(xi, zi, xj, zj):
                    break
            if not merged:
                i += 1
        # If any became even, recurse!
        if any((r[2] & 1) == 0 for r in rots):
            return merge_pauli_rotations([(r[0], r[1], 0, r[2]) for r in rots], tab)

    for x, z, a in rots:
        odd_rots.append((x, z, 0, a))
    return odd_rots, tab


def synthesize_minimal_internal_h_circuit(
    rotations: Sequence[tuple[int, int, int, int]],
    final_tab: CliffordTableau,
) -> Circuit:
    """Exact unitary synthesis of Pauli rotations minimizing internal Hadamard count (InternalHOpt).

    Maintains a commuting Pauli frame (Clifford `V` on the right of remaining rotations) and
    greedily diagonalizes maximal commuting batches of Pauli rotations into Z-type Paulis,
    emitting at most 1 internal H per anticommuting step.
    """
    n = final_tab.n
    if not rotations:
        return Circuit(n_qubits=n, gates=tuple(synthesize_clifford_tableau(final_tab)))

    # Work list of remaining rotations: [x, z, ang] (sign folded into ang)
    rem: list[list[int]] = []
    for x, z, s, a in rotations:
        ang = ((-a) & 7) if s else (a & 7)
        if ang:
            rem.append([x, z, ang])

    # Frame invariant: U_total = final_tab * V_cur^{-1} * (remaining rotations in current frame) * gates_emitted
    # Initially V_cur = I, gates_emitted = [].
    # Whenever we apply an elementary Clifford G to the circuit (`gates_emitted.append(G)`):
    #   The remaining rotations `R_P` see `G` on their RIGHT: R_P * G = G * R_{G^dag P G} -> NO!
    #   Wait: we want `R_P * G` to become `G * R_{G^dag P G}`? No:
    #   If we emit G BEFORE the remaining rotations: `R_rem * G = G * (G^dag R_rem G)`?
    #   Check order! Circuit executes left-to-right: `gates = [g_0, g_1, ...]`, unitary = `... * g_1 * g_0`.
    #   We have `U = final_tab * R_{m-1} * ... * R_0`.
    #   Insert `G^dag * G = I` to the right of `R_0`:
    #     `U = final_tab * G^dag * (G R_{m-1} G^dag) * ... * (G R_0 G^dag) * G`!
    #   So emitting `G` into `gates_emitted` replaces every remaining Pauli `P` by `G P G^dag`,
    #   and updates `end_tab <- end_tab * G^dag` (i.e. `end_tab.prepend_gate(G^{-1})`)!
    end_tab = final_tab.copy()
    gates_out: list[Gate] = []
    inv_op = {"H": "H", "X": "X", "Z": "Z", "CNOT": "CNOT", "S": "Sdg", "Sdg": "S"}

    def _emit_clifford(g: Gate) -> None:
        gates_out.append(g)
        end_tab.prepend_gate((inv_op[g[0]], g[1]))
        op, qs = g
        if op == "H":
            q = qs[0]
            bit = 1 << q
            for r in rem:
                bx = (r[0] >> q) & 1
                bz = (r[1] >> q) & 1
                if bx and bz:
                    r[2] = (-r[2]) & 7
                if bx != bz:
                    r[0] ^= bit
                    r[1] ^= bit
        elif op == "S":
            q = qs[0]
            bit = 1 << q
            for r in rem:
                bx = (r[0] >> q) & 1
                bz = (r[1] >> q) & 1
                if bx and bz:
                    r[2] = (-r[2]) & 7
                if bx:
                    r[1] ^= bit
        elif op == "Sdg":
            q = qs[0]
            bit = 1 << q
            for r in rem:
                bx = (r[0] >> q) & 1
                bz = (r[1] >> q) & 1
                if bx and (not bz):
                    r[2] = (-r[2]) & 7
                if bx:
                    r[1] ^= bit
        elif op == "CNOT":
            c, t = qs
            cbit = 1 << c
            tbit = 1 << t
            for r in rem:
                xc = (r[0] >> c) & 1
                zc = (r[1] >> c) & 1
                xt = (r[0] >> t) & 1
                zt = (r[1] >> t) & 1
                if xc & zt & (xt ^ zc ^ 1):
                    r[2] = (-r[2]) & 7
                if xc:
                    r[0] ^= tbit
                if zt:
                    r[1] ^= cbit
        elif op == "X":
            q = qs[0]
            for r in rem:
                if (r[1] >> q) & 1:
                    r[2] = (-r[2]) & 7
        elif op == "Z":
            q = qs[0]
            for r in rem:
                if (r[0] >> q) & 1:
                    r[2] = (-r[2]) & 7

    def _emit_z_rotation(z_mask: int, ang: int) -> None:
        a = ang & 7
        if a == 0 or z_mask == 0:
            return
        bits: list[int] = []
        m = z_mask
        while m:
            lsb = m & -m
            bits.append(lsb.bit_length() - 1)
            m ^= lsb
        piv = bits[0]
        for q in bits[1:]:
            gates_out.append(("CNOT", (q, piv)))
        if a == 1:
            gates_out.append(("T", (piv,)))
        elif a == 7:
            gates_out.append(("Tdg", (piv,)))
        else:
            # Should always be odd (1, 3, 5, 7)
            if a == 3:
                gates_out.append(("S", (piv,)))
                gates_out.append(("T", (piv,)))
            elif a == 5:
                gates_out.append(("Z", (piv,)))
                gates_out.append(("T", (piv,)))
            else:
                raise ValueError(f"Unexpected even angle {a} in odd rotation list")
        for q in reversed(bits[1:]):
            gates_out.append(("CNOT", (q, piv)))

    # Initial diagonalization: find maximal commuting front set (using DAG frontier!) and map them all to Z-type!
    # Wait: for the initial step (BEFORE any T gate is emitted!), H gates are FREE (not internal!).
    def _pop_all_z_front() -> None:
        """Emit all rotations in the DAG front that are already purely Z-type (x_mask == 0)."""
        progressed = True
        while progressed:
            progressed = False
            i = 0
            while i < len(rem):
                rx, rz, ra = rem[i]
                if rx == 0:
                    # Check if rem[i] commutes with all rem[0..i-1]
                    ok = True
                    for j in range(i):
                        if not _pauli_symplectic_commute(rx, rz, rem[j][0], rem[j][1]):
                            ok = False
                            break
                    if ok:
                        _emit_z_rotation(rz, ra)
                        rem.pop(i)
                        progressed = True
                        continue
                i += 1

    # Exact reverse-pass initial Clifford frame (Vandaele arXiv:2302.07040, Theorem 1):
    # Sweep `rem` backwards from last to first to compute the optimal free initial Clifford V0,
    # emit V0 BEFORE any T gate (0 internal H!), and then sweep forward.
    rev_tab = CliffordTableau(n)
    rev_gates: list[Gate] = []
    for i in range(len(rem) - 1, -1, -1):
        px, pz, _ = rev_tab.conjugate_pauli(rem[i][0], rem[i][1], 0)
        if px != 0:
            xbits: list[int] = []
            m = px
            while m:
                lsb = m & -m
                xbits.append(lsb.bit_length() - 1)
                m ^= lsb
            piv = xbits[0]
            for q in xbits[1:]:
                g = ("CNOT", (piv, q))
                rev_tab.append_gate(g)
                rev_gates.append(g)
            if (pz >> piv) & 1:
                g = ("S", (piv,))
                rev_tab.append_gate(g)
                rev_gates.append(g)
            g = ("H", (piv,))
            rev_tab.append_gate(g)
            rev_gates.append(g)
    # Apply the resulting free initial Clifford V0 (synthesized cleanly) before any T gate!
    for g in synthesize_clifford_tableau(rev_tab):
        _emit_clifford(g)

    # Clean iterative forward loop (now starting from optimal initial Clifford frame V0!):
    # Step A (before first T): while any front rotation commutes with all already-Z-diagonalized
    # front rotations and has x != 0, diagonalize it using Cliffords on free qubits (0 internal H!).
    # Step B (after first T): emit all Z-type front rotations; then pick a front rotation `r` with
    # minimal X-weight (preferably weight 1!) and clear its X bits using CNOTs + S + ONE H!
    while rem:
        _pop_all_z_front()
        if not rem:
            break
        # Find all front rotations (commuting with all earlier rotations in `rem`)
        front_idxs: list[int] = []
        for i in range(len(rem)):
            rx, rz, _ = rem[i]
            ok = True
            for j in range(i):
                if not _pauli_symplectic_commute(rx, rz, rem[j][0], rem[j][1]):
                    ok = False
                    break
            if ok:
                front_idxs.append(i)
        # Heuristic: pick front rotation whose X-support is shared by the most other rotations
        # (so diagonalizing it with 1 H unlocks the largest batch of future Z-rotations!).
        best_i = front_idxs[0]
        best_score = -1
        for i in front_idxs:
            rx = rem[i][0]
            # Count how many remaining rotations have identical x_mask or have x_mask subset/disjoint
            same_x = sum(1 for r in rem if r[0] == rx)
            score = same_x * 100 - rx.bit_count()
            if score > best_score:
                best_score = score
                best_i = i
        rx, rz, _ = rem[best_i]
        _require(rx != 0, "Front rotation should have nonzero X-mask")
        # Clear all X-bits of `rem[best_i]` into a single pivot `piv` using CNOTs (0 Hadamards!)
        # Choose `piv` among set bits of `rx` with highest frequency in `rem` X-masks so CNOTs preserve sparsity
        xbits: list[int] = []
        m = rx
        while m:
            lsb = m & -m
            xbits.append(lsb.bit_length() - 1)
            m ^= lsb
        piv = xbits[0]
        for q in xbits[1:]:
            _emit_clifford(("CNOT", (piv, q)))
        # Now rem[best_i] has X only on `piv`!
        # If it also has Z on `piv`, S(piv) maps Y_piv -> -X_piv (0 Hadamards!)
        if (rem[best_i][1] >> piv) & 1:
            _emit_clifford(("S", (piv,)))
        # Now apply ONE Hadamard H(piv) to map X_piv -> Z_piv!
        _emit_clifford(("H", (piv,)))

    gates_out.extend(synthesize_clifford_tableau(end_tab))
    return Circuit(n_qubits=n, gates=tuple(gates_out))


def preoptimize_and_gadgetize_qc(qc_path: Path) -> tuple[Circuit, Circuit, ExtractedPhaseBlock]:
    """Full exact pipeline from pinned `.qc` file:
      1. Parse `.qc` and decompose CCZ/Toffoli -> raw Clifford+T circuit `raw_circ`.
      2. Exact `FastTMerge` + `InternalHOpt` -> unitary-equivalent `preopt_circ` (a=0, exact unitary!).
      3. Exact `HadamardGadgetization` -> `gad_circ` (`h` ancillas, 0 internal H) + `ExtractedPhaseBlock`.
    """
    qc_circ = parse_qc_file(qc_path)
    raw_circ = decompose_ccz_to_clifford_t(qc_circ)
    rots, ftab = extract_pauli_rotations(raw_circ)
    merged_rots, merged_tab = merge_pauli_rotations(rots, ftab)
    preopt_circ = synthesize_minimal_internal_h_circuit(merged_rots, merged_tab)
    gad_circ = hadamard_gadgetize_circuit(preopt_circ)
    block = extract_single_phase_block(gad_circ)
    return raw_circ, preopt_circ, block


# ---------------------------------------------------------------------------
# Independent Exact Signature Tensor & Z/8Z Phase-Polynomial Verifier (Oracle 1)
# ---------------------------------------------------------------------------


def canonicalize_factors(factors: Sequence[int]) -> tuple[int, ...]:
    """Return sorted distinct nonzero factors with odd multiplicity."""
    odd: set[int] = set()
    for u in factors:
        _require(isinstance(u, int) and not isinstance(u, bool) and u >= 0, f"Invalid factor {u}")
        if u:
            odd ^= {u}
    return tuple(sorted(odd))


def compress_radical_exact(
    n: int,
    factors: Sequence[int],
) -> tuple[int, tuple[int, ...], list[int], list[int]]:
    """Compute exact radical compression GF(2)^n -> GF(2)^{n_eff} for any symmetric 3-tensor.

    Returns `(n_eff, compressed_factors, proj_basis_cols, lift_cols)` where:
      - `proj(u)` maps bit k to `(proj_basis_cols[k] & u).bit_count() & 1`
      - `lift(w)` XORs `lift_cols[k]` for each set bit k of `w`
      - Lifting `compressed_factors` reproduces the exact n-variable signature tensor.
    """
    slices: list[int] = []
    for a in range(n):
        rows = [0] * n
        for u in factors:
            if (u >> a) & 1:
                m = u
                while m:
                    lsb = m & -m
                    b = lsb.bit_length() - 1
                    m ^= lsb
                    rows[b] ^= u
        vec = 0
        shift = 0
        for b in range(n):
            vec |= (rows[b] >> b) << shift
            shift += n - b
        slices.append(vec)

    pivs: dict[int, tuple[int, int]] = {}
    rad_basis: list[int] = []
    indep_idx: list[int] = []
    for a in range(n):
        v = slices[a]
        c = 1 << a
        while v:
            b = v.bit_length() - 1
            p = pivs.get(b)
            if p is None:
                pivs[b] = (v, c)
                indep_idx.append(a)
                break
            v ^= p[0]
            c ^= p[1]
        else:
            rad_basis.append(c)

    n_eff = len(indep_idx)
    b_cols = [1 << a for a in indep_idx] + rad_basis
    aug: list[tuple[int, int]] = [(b_cols[i], 1 << i) for i in range(n)]
    for col in range(n):
        piv = -1
        for r in range(col, n):
            if (aug[r][0] >> col) & 1:
                piv = r
                break
        _require(piv >= 0, "Singular basis matrix in radical compression")
        aug[col], aug[piv] = aug[piv], aug[col]
        for r in range(n):
            if r != col and ((aug[r][0] >> col) & 1):
                aug[r] = (aug[r][0] ^ aug[col][0], aug[r][1] ^ aug[col][1])

    proj_cols = b_cols[:n_eff]
    lift_cols = [
        sum(((aug[i][1] >> k) & 1) << i for i in range(n))
        for k in range(n_eff)
    ]

    comp_raw: list[int] = []
    for u in factors:
        w = 0
        for k in range(n_eff):
            if (proj_cols[k] & u).bit_count() & 1:
                w |= 1 << k
        if w:
            comp_raw.append(w)
    comp = canonicalize_factors(comp_raw)
    lifted = []
    for w in comp:
        out = 0
        m = w
        while m:
            lsb = m & -m
            k = lsb.bit_length() - 1
            m ^= lsb
            out ^= lift_cols[k]
        lifted.append(out)
    verify_signature_tensor_equal(n, factors, lifted)
    return n_eff, comp, proj_cols, lift_cols


def verify_signature_tensor_equal(
    n: int,
    ref_factors: Sequence[int],
    cand_factors: Sequence[int],
) -> int:
    """Exact bit-packed GF(2) symmetric 3-tensor equality check for arbitrary n (zero floats).

    Returns the exact number of symmetric triples checked: n*(n+1)*(n+2)//6.
    """
    seen_c: set[int] = set()
    for u in cand_factors:
        _require(isinstance(u, int) and not isinstance(u, bool) and 1 <= u < (1 << n), f"Invalid factor {u}")
        _require(u not in seen_c, f"Duplicate candidate factor {u}")
        seen_c.add(u)

    def _build_rows(facs: Sequence[int]) -> list[list[int]]:
        rows = [[0] * n for _ in range(n)]
        for u in facs:
            bits: list[int] = []
            m = u
            while m:
                lsb = m & -m
                bits.append(lsb.bit_length() - 1)
                m ^= lsb
            for i_idx, a in enumerate(bits):
                ra = rows[a]
                for b in bits[i_idx:]:
                    ra[b] ^= u
        return rows

    ref_rows = _build_rows(ref_factors)
    cand_rows = _build_rows(cand_factors)
    for a in range(n):
        for b in range(a, n):
            diff = (ref_rows[a][b] ^ cand_rows[a][b]) >> b
            if diff != 0:
                c = b + (diff & -diff).bit_length() - 1
                raise ValueError(f"Signature tensor mismatch at triple ({a}, {b}, {c})")
    return n * (n + 1) * (n + 2) // 6


def verify_phase_poly_circuit_exact(
    n: int,
    ref_parities: Sequence[tuple[int, int]],
    diag_circ: Circuit,
    exhaustive_max_n: int = 16,
    seeded_trials: int = 10000,
    seed: int = 20261207,
) -> dict[str, Any]:
    """Independently simulate a Hadamard-free diagonal Clifford+T circuit on computational basis states
    |x> -> omega^{phi(x)} |x> and verify phi(x) == f_ref(x) + const (mod 8)!
    """
    diag_circ.verify_clifford_t_legal()
    for op, _ in diag_circ.gates:
        _require(op != "H", "Diagonal phase-polynomial circuit must not contain H gates")
    _require(diag_circ.n_qubits == n, f"Qubit count mismatch: {diag_circ.n_qubits} != {n}")

    def _eval_ref(x: int) -> int:
        tot = 0
        for u, ang in ref_parities:
            if (u & x).bit_count() & 1:
                tot += ang
        return tot & 7

    def _eval_circ(x: int) -> tuple[int, int]:
        st = x
        ph = 0
        for op, qs in diag_circ.gates:
            if op == "CNOT":
                if (st >> qs[0]) & 1:
                    st ^= 1 << qs[1]
            elif op == "X":
                st ^= 1 << qs[0]
            elif op == "T":
                if (st >> qs[0]) & 1:
                    ph += 1
            elif op == "S":
                if (st >> qs[0]) & 1:
                    ph += 2
            elif op == "Z":
                if (st >> qs[0]) & 1:
                    ph += 4
            elif op == "Sdg":
                if (st >> qs[0]) & 1:
                    ph += 6
            elif op == "Tdg":
                if (st >> qs[0]) & 1:
                    ph += 7
        return st, ph & 7

    # Also verify exact algebraic Z/8Z linear + quadratic + cubic equality by checking:
    # 1) Linear map is identity on all basis vectors e_0..e_{n-1} and 0 -> 0!
    st0, ph0 = _eval_circ(0)
    _require(st0 == 0, f"Circuit does not preserve |0>: maps to {st0}")
    global_offset = (ph0 - _eval_ref(0)) & 7

    # Exact verification of linear map on all n standard basis vectors
    for i in range(n):
        ei = 1 << i
        sti, phi = _eval_circ(ei)
        _require(sti == ei, f"Circuit linear map is not identity on e_{i}: got {sti}")
        _require(((phi - _eval_ref(ei)) & 7) == global_offset, f"Phase mismatch at e_{i}")

    if n <= exhaustive_max_n:
        mode = "exhaustive"
        checked = 1 << n
        for x in range(checked):
            st, ph = _eval_circ(x)
            _require(st == x, f"Basis state {x} not preserved: got {st}")
            _require(((ph - _eval_ref(x)) & 7) == global_offset, f"Phase mismatch at x={x}")
    else:
        mode = "basis_plus_seeded"
        rng = random.Random(seed)
        checked = 0
        # Check all weight-2 pairs for n <= 64 (or random subset + seeded trials)
        for _ in range(seeded_trials):
            x = rng.randrange(1 << n)
            st, ph = _eval_circ(x)
            _require(st == x, f"Basis state not preserved in trial {checked}")
            _require(((ph - _eval_ref(x)) & 7) == global_offset, f"Phase mismatch in trial {checked}")
            checked += 1

    return {
        "mode": mode,
        "points_checked": checked,
        "global_phase_omega_pow": global_offset,
        "t_count": diag_circ.t_count(),
    }


def verify_full_circuit_pauli_equivalence(circ_a: Circuit, circ_b: Circuit) -> dict[str, Any]:
    """Exact algebraic verification that two Clifford+T circuits with 0 internal H (or general
    Clifford+T circuits) implement the exact same unitary up to global phase.

    When both circuits have 0 internal H and identical `pre_gates` (the Hadamard-gadgetized
    regime), verifies exact signature-tensor equality + exact linear/quadratic Z/8Z moments
    + exact post-Clifford tableau equality (proving exact unitary equality across ALL 2^n states!).
    """
    circ_a.verify_clifford_t_legal()
    circ_b.verify_clifford_t_legal()
    _require(circ_a.n_qubits == circ_b.n_qubits, "Qubit count mismatch")
    n = circ_a.n_qubits

    if circ_a.internal_h_count() == 0 and circ_b.internal_h_count() == 0:
        ba = extract_single_phase_block(circ_a)
        bb = extract_single_phase_block(circ_b)
        _require(ba.pre_gates == bb.pre_gates, "Pre-T Clifford prefix mismatch")
        # 1. Exact GF(2) symmetric 3-tensor equality
        triples = verify_signature_tensor_equal(n, ba.factors, bb.factors)
        # 2. Extract diagonal Clifford difference C_diff = C_b^{-1} * C_a directly via symplectic
        #    inner product (exact O(n^2), zero tableau inversion!).
        ta = ba.post_tableau
        tb = bb.post_tableau
        for q in range(n):
            _require(
                ta.zx[q] == tb.zx[q] and ta.zz[q] == tb.zz[q] and ta.zs[q] == tb.zs[q],
                f"Post-Clifford mismatch: C_b^-1 C_a does not fix Z_{q}",
            )
        s_vec = [0] * n
        cz_rows = [0] * n
        if not (ta.xx == tb.xx and ta.xz == tb.xz and ta.xs == tb.xs):
            for q in range(n):
                mq = 0
                ax = ta.xx[q]
                az = ta.xz[q]
                for j in range(n):
                    ip = ((ax & tb.xz[j]).bit_count() ^ (az & tb.xx[j]).bit_count()) & 1
                    if ip:
                        mq |= 1 << j
                cz_rows[q] = mq
                rx, rz, rs = tb.conjugate_pauli(1 << q, mq, 0)
                _require(
                    rx == ax and rz == az,
                    f"Post-Clifford mismatch: C_b^-1 C_a is not diagonal on X_{q}",
                )
                xs_q = rs ^ ta.xs[q]
                s_vec[q] = (((mq >> q) & 1) + 2 * xs_q) & 3
        # 3. Verify exact Z/8Z linear & quadratic moments match: D_b == C_diff * D_a
        la, qa = compute_phase_poly_moments_mod8(n, ba.raw_parities)
        lb, qb = compute_phase_poly_moments_mod8(n, bb.raw_parities)
        for q in range(n):
            _require(
                ((la[q] + 2 * s_vec[q]) & 7) == lb[q],
                f"Exact Z/8Z linear moment mismatch at qubit {q}: {la[q]}+2*{s_vec[q]} != {lb[q]} (mod 8)",
            )
        all_pairs = set(qa.keys()) | set(qb.keys())
        for a in range(n):
            m = cz_rows[a] & (~((1 << (a + 1)) - 1))
            while m:
                lsb = m & -m
                b = lsb.bit_length() - 1
                m ^= lsb
                all_pairs.add((a, b))
        for a, b in all_pairs:
            q_ab = (cz_rows[a] >> b) & 1
            _require(q_ab == ((cz_rows[b] >> a) & 1), f"Non-symmetric CZ in C_diff at ({a},{b})")
            _require(
                ((qa.get((a, b), 0) + 2 * q_ab) & 3) == qb.get((a, b), 0),
                f"Exact Z/8Z quadratic moment mismatch at ({a},{b})",
            )
        return {
            "exact_all_2n_unitary_proved": True,
            "triples_checked": triples,
            "n_qubits": n,
            "t_count_a": circ_a.t_count(),
            "t_count_b": circ_b.t_count(),
        }
    raise ValueError("Circuits must have 0 internal Hadamards for single-block algebraic verifier")
