"""Exact Pauli trace moments on a 2x2 periodic honeycomb, with one star flipped."""

from collections import defaultdict
import json


def edges():
    def a(x, y):
        return 2 * ((x % 2) + 2 * (y % 2))

    return [(a(x, y), a(x + dx, y + dy) + 1, axis)
            for x in range(2) for y in range(2)
            for dx, dy, axis in ((0, 0, "z"), (1, 0, "x"), (0, 1, "y"))]


def moments(flip_vertex=None, maximum_order=12):
    terms = []
    for i, j, axis in edges():
        bits = (1 << i) | (1 << j)
        x = bits if axis in ("x", "y") else 0
        z = bits if axis in ("y", "z") else 0
        # Hermitian YY = -X_i X_j Z_i Z_j; use integer XZ coefficients.
        coefficient = -1 if axis == "y" else 1
        if flip_vertex in (i, j):
            coefficient = -coefficient
        terms.append((x, z, coefficient))
    polynomial = {(0, 0): 1}
    result = {0: 1}
    for order in range(1, maximum_order + 1):
        new = defaultdict(int)
        for (x, z), coefficient in polynomial.items():
            for tx, tz, tc in terms:
                sign = -1 if (z & tx).bit_count() % 2 else 1
                new[x ^ tx, z ^ tz] += coefficient * tc * sign
        polynomial = {key: value for key, value in new.items() if value}
        result[order] = polynomial.get((0, 0), 0)
    return result


def direct_matrix(flip_vertex=None, physical_rotation=False):
    """Independent computational-basis construction, with FM Pauli coupling -1."""
    import numpy as np

    h = np.zeros((256, 256), dtype=np.int64)
    for ket in range(256):
        for i, j, axis in edges():
            si, sj = (ket >> i) & 1, (ket >> j) & 1
            coefficient = -1
            if flip_vertex in (i, j):
                coefficient *= -1
            if physical_rotation and 0 in (i, j) and axis in ("x", "y"):
                coefficient *= -1
            if axis == "z":
                bra = ket
                coefficient *= (-1) ** (si + sj)
            else:
                bra = ket ^ (1 << i) ^ (1 << j)
                if axis == "y":
                    coefficient *= -(-1) ** (si + sj)
            h[bra, ket] += coefficient
    assert np.array_equal(h, h.T)
    return h


if __name__ == "__main__":
    import numpy as np

    reference = moments()
    flipped = moments(0)
    # Exact int64 powers cannot overflow: 256 * ||H||^12 <= 256 * 12^12 < 2^63.
    assert 256 * 12**12 < 2**63
    h, hs = direct_matrix(), direct_matrix(0)
    for matrix, trace_moments in ((h, reference), (hs, flipped)):
        for order in (2, 4, 12):
            assert int(np.trace(np.linalg.matrix_power(matrix, order))) == 256 * trace_moments[order]
    control = direct_matrix(physical_rotation=True)
    assert int(np.trace(np.linalg.matrix_power(control, 12))) == 256 * reference[12]
    assert reference[12] != flipped[12]
    print(json.dumps({"graph": edges(), "normalized_trace_reference": reference,
                      "normalized_trace_single_star_flip": flipped,
                      "exact_matrix_crosscheck_orders": [2, 4, 12],
                      "physical_pi_z_rotation_control": "same twelfth trace moment",
                      "numeric_ground_energy_reference": float(np.linalg.eigvalsh(h)[0]),
                      "numeric_ground_energy_star_flip": float(np.linalg.eigvalsh(hs)[0]),
                      "numpy_version": np.__version__,
                      "different_orders": [k for k in reference
                                           if reference[k] != flipped[k]]}, indent=2))
