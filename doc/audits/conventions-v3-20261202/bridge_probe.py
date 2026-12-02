"""Independent local Fock dictionary and actual version-tag boundary check.

Run from the audited repository root with its src directory first on sys.path.
Algebraic reference matrices are constructed here; the candidate is a dependency
only for comparison and the actual port constructor behavior.
"""
import json
import os
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "src"))
from kitaev_mf.domain import qsl_bridge as bridge
from kitaev_mf.domain.constants import G_MATRICES, M_MATRICES, N_MATRICES


def quantize(matrix, modes):
    return sum(1j * matrix[a, b] * modes[a] @ modes[b] / 4
               for a in range(4) for b in range(4))


def main():
    x = np.array([[0, 1], [1, 0]], dtype=complex)
    y = np.array([[0, -1j], [1j, 0]], dtype=complex)
    z = np.diag([1, -1])
    eye = np.eye(2)
    modes = [np.kron(x, eye), np.kron(y, eye), np.kron(z, x), np.kron(z, y)]
    old_modes = [-modes[0], *modes[1:]]
    p0 = np.diag([-1., 1., 1., 1.])
    errors = {}
    left, right = [], []
    for a in range(1, 4):
        l = np.zeros((4, 4))
        r = np.zeros((4, 4))
        l[0, a], l[a, 0] = -.5, .5
        r[0, a], r[a, 0] = .5, -.5
        b, c = ((2, 3), (3, 1), (1, 2))[a - 1]
        l[b, c] = r[b, c] = -.5
        l[c, b] = r[c, b] = .5
        left.append(l)
        right.append(r)
        axis = "xyz"[a - 1]
        comparisons = {
            "left": (l, bridge.SO4_L[axis]),
            "right": (r, bridge.SO4_R[axis]),
            "reflection": (p0 @ l @ p0, r),
            "M": (M_MATRICES[a] / 2, r),
            "G": (-G_MATRICES[a] / 2, l),
            "N": (N_MATRICES[a], r - l),
            "spin_fock": (quantize(l, modes), quantize(r, old_modes)),
            "lambda_fock": (quantize(G_MATRICES[a], old_modes),
                            -2 * quantize(r, modes)),
        }
        for name, (u, v) in comparisons.items():
            errors[f"{axis}_{name}"] = float(np.max(np.abs(u - v)))
    assert max(errors.values()) == 0
    # A pure two-mode Gaussian state supplies the local Pfaffian orientation.
    h = 1j * modes[0] @ modes[1] + 2j * modes[2] @ modes[3]
    _, vectors = np.linalg.eigh(h)
    psi = vectors[:, 0]
    covariance = np.array([[float(np.real(psi.conj() @ (1j * modes[a] @ modes[b]) @ psi))
                            if a != b else 0. for b in range(4)] for a in range(4)])
    pf = lambda v: v[0, 1] * v[2, 3] - v[0, 2] * v[1, 3] + v[0, 3] * v[1, 2]
    d = modes[1] @ modes[2] @ modes[3] @ modes[0]
    parity = float(np.real(psi.conj() @ d @ psi))
    assert parity == pf(covariance) == -pf(p0 @ covariance @ p0)
    args = dict(U_v2=np.zeros((3, 4, 4)), V_v2=np.zeros((2, 4, 4)),
                lambdas_v2=np.zeros((2, 3)))
    wire = {}
    for cls in [bridge.QSLMeanFieldPortState, bridge.QSLInhomogeneousPortState]:
        case_args = args if cls is bridge.QSLMeanFieldPortState else {
            "U_v2": np.zeros((1, 3, 4, 4)), "V_v2": np.zeros((1, 2, 4, 4)),
            "lambdas_v2": np.zeros((1, 2, 3))}
        accepted = cls(**case_args).conventions_version
        try:
            cls(**case_args, conventions_version="conventions-v3.0")
        except ValueError as exc:
            rejection = str(exc)
        else:
            raise AssertionError("Expected locked v2 tag rejection")
        wire[cls.__name__] = dict(default_tag=accepted, v3_rejection=rejection)
    result = dict(candidate_sha="b029f497a381bc93c42ab02685038e45e4b88da0",
                  candidate_module=str(Path(bridge.__file__).relative_to(ROOT)),
                  numpy=np.__version__, algebra_errors=errors,
                  local_parity=parity, canonical_pfaffian=float(pf(covariance)),
                  legacy_pfaffian=float(pf(p0 @ covariance @ p0)), ports=wire,
                  warrant="numeric_oracle; local finite Fock matrix checks only")
    output = Path(__file__).with_name("bridge_evidence.json")
    temp = output.with_suffix(".tmp")
    temp.write_text(json.dumps(result, indent=2) + "\n")
    os.replace(temp, output)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
