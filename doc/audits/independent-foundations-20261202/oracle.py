"""Independent exact-arithmetic counterexamples; no production imports.

Run with Python 3.12 (standard library only). Spin labels in JSON are strings.
This checks finite algebra, not a phase diagram or a release certification.
"""

from collections import Counter
from fractions import Fraction as F
from itertools import product
import json


def spinor_weights(frequencies):
    return Counter(sum(s * f for s, f in zip(signs, frequencies)) / 2
                   for signs in product((-1, 1), repeat=len(frequencies)))


def decompose(weights):
    """Subtract full SU(2) characters from highest weight downward, exactly."""
    remaining = Counter(weights)
    irreps = {}
    while remaining:
        top = max(remaining)
        multiplicity = remaining[top]
        assert top >= 0 and multiplicity > 0
        irreps[str(top)] = multiplicity
        for k in range(int(2 * top) + 1):
            weight = top - k
            remaining[weight] -= multiplicity
            assert remaining[weight] >= 0
            if remaining[weight] == 0:
                del remaining[weight]
    return irreps


def matmul(a, b):
    return [[sum(x * y for x, y in zip(row, col))
             for col in zip(*b)] for row in a]


def scale(c, a):
    return [[c * x for x in row] for row in a]


def subtract(a, b):
    return [[x - y for x, y in zip(ar, br)] for ar, br in zip(a, b)]


def identity(n):
    return [[F(i == j) for j in range(n)] for i in range(n)]


def run():
    # Real spin-3 vector module: frequencies 1,2,3 on R^7.
    weights7 = spinor_weights([F(1), F(2), F(3)])
    reps7 = decompose(weights7)
    assert reps7 == {"3": 1, "0": 1}
    assert weights7[F(1)] - weights7[F(2)] == 0
    assert weights7[F(2)] - weights7[F(3)] == 0

    # Quaternionic spin-3/2 vector module: R^8, doubled positive weights.
    reps8 = decompose(spinor_weights([F(1, 2), F(1, 2), F(3, 2), F(3, 2)]))
    assert reps8 == {"2": 1, "3/2": 2, "0": 3}
    assert F(2) - F(3, 2) == F(1, 2)  # violates proposed necessity

    # Local basis |0>,|up>,|down>,|up down>; odd occupancy is physical.
    lz = [F(0), F(1, 2), F(-1, 2), F(0)]
    physical = [0, 1, 1, 0]
    corner, local = [], []
    for a, b, c in product(range(4), repeat=3):
        local.append(lz[a] * lz[b])
        corner.append(lz[a] * lz[b] * physical[c])
    assert sum(x != 0 for x in local) == 16
    assert sum(x != 0 for x in corner) == 8
    assert local[1 * 16 + 1 * 4 + 0] == F(1, 4)
    assert corner[1 * 16 + 1 * 4 + 0] == 0
    # The two lifts agree on the entire all-physical subspace.
    assert all(local[a * 16 + b * 4 + c] == corner[a * 16 + b * 4 + c]
               for a, b, c in product((1, 2), repeat=3))

    # Left multiplication by i,j,k on quaternions, each divided by 2.
    qx = [[0, -1, 0, 0], [1, 0, 0, 0], [0, 0, 0, -1], [0, 0, 1, 0]]
    qy = [[0, 0, -1, 0], [0, 0, 0, 1], [1, 0, 0, 0], [0, -1, 0, 0]]
    qz = [[0, 0, 0, -1], [0, 0, -1, 0], [0, 1, 0, 0], [1, 0, 0, 0]]
    generators = [scale(F(1, 2), q) for q in (qx, qy, qz)]
    for a, b, c in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
        assert subtract(matmul(generators[a], generators[b]),
                        matmul(generators[b], generators[a])) == generators[c]
    for g in generators:
        assert all(g[i][j] == -g[j][i] for i in range(4) for j in range(4))
        assert matmul(g, g) == scale(F(-1, 4), identity(4))
    # Appending a trivial real line gives an so(5) representation, unchanged brackets.
    generators5 = [[row + [F(0)] for row in g] + [[F(0)] * 5]
                   for g in generators]
    for a, b, c in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
        assert subtract(matmul(generators5[a], generators5[b]),
                        matmul(generators5[b], generators5[a])) == generators5[c]
    # From g^2=-I/4: exp(2*pi*g)=-I_4, while the trivial line stays +1.
    center5 = [-1, -1, -1, -1, 1]
    assert len(set(center5)) == 2
    return {
        "arithmetic": "exact fractions and integer multiplicities; no tolerances",
        "R1": {"M7_spinor_decomposition": reps7,
               "M7_absent_spins": ["1", "2"],
               "M8_spinor_decomposition": reps8,
               "M8_present_spin_violating_integer_difference": "3/2"},
        "R2": {"N": 3, "operator": "S_1^z S_2^z tensor I_3",
               "corner_rank": 8, "local_lift_rank": 16,
               "witness": "|up,up,0>", "corner_expectation": "0",
               "local_lift_expectation": "1/4", "physical_restrictions_equal": True},
        "R3": {"real_module": "quaternionic spin-1/2 plus one trivial real line",
               "M": 5, "su2_brackets_exact": True,
               "image_of_SU2_minus_identity": center5,
               "descends_to_SO3": False},
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, sort_keys=True))
