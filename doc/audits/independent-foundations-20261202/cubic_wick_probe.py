"""Check a three-bilinear saddle against exact Gaussian Wick/Fock expectations."""

from fractions import Fraction as F
import json

import numpy as np


def pfaffian(matrix):
    if not matrix:
        return F(1)
    answer = F(0)
    for j in range(1, len(matrix)):
        keep = [i for i in range(len(matrix)) if i not in (0, j)]
        minor = [[matrix[a][b] for b in keep] for a in keep]
        answer += (-1) ** (j + 1) * matrix[0][j] * pfaffian(minor)
    return answer


def run():
    # Three sites, four Majoranas each. Every pairing is between different sites.
    pairs = [(0, 4), (1, 8), (5, 9), (2, 6), (3, 10), (7, 11)]
    omega = [[F(0) for _ in range(12)] for _ in range(12)]
    for a, b in pairs:
        omega[a][b], omega[b][a] = F(1), F(-1)
    assert all(sum(omega[a][k] * omega[k][b] for k in range(12)) == -(a == b)
               for a in range(12) for b in range(12))
    assert all(omega[4 * site + a][4 * site + b] == 0
               for site in range(3) for a in range(4) for b in range(4))
    support = [0, 1, 4, 5, 8, 9]
    exact_wick = pfaffian([[omega[a][b] for b in support] for a in support])
    factorized = omega[0][1] * omega[4][5] * omega[8][9]
    assert exact_wick == 1 and factorized == 0

    # Independent Jordan-Wigner Fock check on 6 complex modes (dimension 64).
    one = np.eye(2, dtype=complex)
    x = np.array([[0, 1], [1, 0]], dtype=complex)
    y = np.array([[0, -1j], [1j, 0]], dtype=complex)
    z = np.diag([1, -1]).astype(complex)
    gammas = []
    for mode in range(6):
        for local in (x, y):
            g = np.ones((1, 1), dtype=complex)
            for position in range(6):
                g = np.kron(g, z if position < mode else local if position == mode else one)
            gammas.append(g)
    identity = np.eye(64, dtype=complex)
    rho = identity.copy()
    for a, b in pairs:
        rho = rho @ ((identity + 1j * gammas[a] @ gammas[b]) / 2)
    assert np.array_equal(rho @ rho, rho)
    assert np.trace(rho) == 1
    operators = [1j * gammas[a] @ gammas[b] for a, b in ((0, 1), (4, 5), (8, 9))]
    means = [np.trace(rho @ op) for op in operators]
    product = operators[0] @ operators[1] @ operators[2]
    assert means == [0, 0, 0]
    assert np.trace(rho @ product) == 1
    assert np.array_equal(product @ rho, rho)
    projection = identity.copy()
    for site in range(3):
        a = 4 * site
        d = -gammas[a] @ gammas[a + 1] @ gammas[a + 2] @ gammas[a + 3]
        projection = projection @ ((identity + d) / 2)
    physical_weight = float(np.trace(rho @ projection).real)
    assert physical_weight == 0.25
    # Euler check of the homogeneous cubic Wick polynomial along omega -> t*omega.
    p1 = exact_wick
    assert pfaffian([[2 * omega[a][b] for b in support] for a in support]) == 8 * p1
    tangent_expectation = 3 * p1
    assert tangent_expectation - 2 * p1 == p1
    return {"pairing_support": pairs, "pure_covariance_exact": True,
            "all_onsite_covariance_blocks_zero": True,
            "one_bilinear_means": [0, 0, 0],
            "three_bilinear_expectation": str(exact_wick),
            "product_of_bilinear_means": str(factorized),
            "fock_projector_rank": int(np.trace(rho).real),
            "fock_projector_exact_checks": True,
            "joint_physical_projection_weight": physical_weight,
            "cubic_euler_tangent_expectation": str(tangent_expectation),
            "required_cubic_counterterm": "-2 E3",
            "numpy_version": np.__version__}


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
