"""Exact arithmetic for the three stronger-target obstructions."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import permutations
from math import comb
from pathlib import Path
import json


def weighted_cov(rows, f, g):
    Z = sum(w for _, w in rows)
    Ef = sum(w * f(s) for s, w in rows) / Z
    Eg = sum(w * g(s) for s, w in rows) / Z
    return sum(w * f(s) * g(s) for s, w in rows) / Z - Ef * Eg


def rectangle_example():
    p = [F(100), F(10), F(1)]
    b = [2, 1, 0]
    rows = [(s, p[s[0]] ** 2 * p[s[1]]) for s in permutations(range(3))]
    H = lambda k, m: lambda s: sum(s[r] < m for r in range(k))
    score = lambda s: sum(F(br) / p[s[r]] for r, br in enumerate(b))
    covariance = weighted_cov(rows, H(1, 1), H(2, 2))
    assert covariance == -F(790000, 144504441)
    core = [-weighted_cov(rows, H(2, m), score) for m in [1, 2]]
    assert all(x > 0 for x in core)
    return {"negative_rectangle_covariance": str(covariance),
            "A_1_over_I_squared": str(core[0]),
            "A_2_over_I_squared": str(core[1])}


def pair_score_example():
    p = [F(1), F(9, 10), F(4, 5)]
    a, b = 20, 1
    def pair(i, j):
        x, y = p[i], p[j]
        w = x ** a * y ** b + x ** b * y ** a
        dw = (a / x + b / y) * x ** a * y ** b + (b / x + a / y) * x ** b * y ** a
        return w, dw
    w12, dw12 = pair(0, 1)
    w13, dw13 = pair(0, 2)
    cross = w13 * dw12 - w12 * dw13
    expected = F(14190228546052126100803143632811,
                 381469726562500000000000000000000)
    assert cross == expected
    rows = [(s, p[s[0]] ** a * p[s[1]] ** b) for s in permutations(range(3), 2)]
    score = lambda s: a / p[s[0]] + b / p[s[1]]
    core = [-weighted_cov(rows, lambda s, m=m: sum(i < m for i in s), score)
            for m in [1, 2]]
    assert all(x > 0 for x in core)
    return {"cross_numerator": str(cross),
            "S_12_minus_S_13": float(dw12 / w12 - dw13 / w13),
            "A_1_over_I_squared": float(core[0]),
            "A_2_over_I_squared": float(core[1])}


def independent_gap_example():
    I, Nm = defaultdict(int), defaultdict(int)
    for s in permutations(range(3), 2):
        e = [0] * 3
        e[s[0]], e[s[1]] = 4, 1
        I[tuple(e)] += 1
        Nm[tuple(e)] += sum(i < 2 for i in s)
    def derivative(poly):
        out = defaultdict(int)
        for e, value in poly.items():
            for i in range(3):
                if e[i]:
                    q = list(e)
                    q[i] -= 1
                    out[tuple(q)] += e[i] * value
        return out
    A = defaultdict(int)
    for f, g, sign in [(Nm, derivative(I), 1), (I, derivative(Nm), -1)]:
        for e, value in f.items():
            for q, other in g.items():
                A[tuple(x + y for x, y in zip(e, q))] += sign * value * other
    # p1=z+u, p2=z+v, p3=z.
    independent = defaultdict(int)
    for (i, j, k), value in A.items():
        for r in range(i + 1):
            for s in range(j + 1):
                independent[r, s, i + j + k - r - s] += value * comb(i, r) * comb(j, s)
    assert independent[2, 5, 2] == independent[5, 2, 2] == -6
    # Now impose the within-top ordering u=v+w.
    ordered = defaultdict(int)
    for (i, j, k), value in independent.items():
        for r in range(i + 1):
            ordered[r, i + j - r, k] += value * comb(i, r)
    nonzero = {e: value for e, value in ordered.items() if value}
    assert all(value > 0 for value in nonzero.values())
    return {"independent_gap_coefficients_u2v5z2_u5v2z2": [-6, -6],
            "ordered_gap_nonzero_coefficients": len(nonzero),
            "ordered_gap_minimum_nonzero_coefficient": min(nonzero.values())}


result = {"rectangle": rectangle_example(),
          "pair_score": pair_score_example(),
          "independent_top_gaps": independent_gap_example()}
path = Path(__file__).with_name("stronger_targets_checks.json")
path.write_text(json.dumps(result, indent=2) + "\n")
print(json.dumps(result, indent=2))
