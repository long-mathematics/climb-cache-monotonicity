"""Independent exact-moment verification of the entropy-covariance expansion.

All coefficient checks use Fraction and direct permutation enumeration.
The optional floating checks call the independently written subset DP.
"""
from fractions import Fraction as F
from itertools import permutations
from math import factorial
from pathlib import Path
import sys
import numpy as np


def exact_coefficient(b):
    c = len(b) + 1
    moments = []
    for r in range(1, c + 1):
        remaining = [s for s in range(1, c + 1) if s != r]
        energies = [sum(x * s for x, s in zip(b, p)) for p in permutations(remaining)]
        moments.append([F(sum(e**k for e in energies), factorial(c - 1)) for k in range(1, 4)])
    e_global = sum(row[0] for row in moments) / c
    mid = F(c + 1, 2)
    q1 = [(row[0] - e_global) / c for row in moments]
    m1 = sum((r + 1) * qr for r, qr in enumerate(q1))
    h2 = [-(e2 - e1**2) / 2 for e1, e2, e3 in moments]
    h3 = [-(e3 - 3 * e1 * e2 + 2 * e1**3) / 3 for e1, e2, e3 in moments]
    coefficient = sum((r + 1 - mid) * h for r, h in enumerate(h3)) / c
    coefficient += sum(qr * (r + 1 - mid) * h for r, (qr, h) in enumerate(zip(q1, h2)))
    coefficient -= m1 * sum(h2) / c
    n = c - 1
    mu = F(sum(b), n)
    b2 = sum((x - mu)**2 for x in b)
    b3 = sum((x - mu)**3 for x in b)
    formula = -F(c * (c + 1), 360) * ((c + 2) * mu * b2 + (c + 1) * b3)
    positive_form = mu * b2 + (c + 1) * sum(x * (x - mu)**2 for x in b)
    assert positive_form == (c + 2) * mu * b2 + (c + 1) * b3
    assert coefficient == formula, (b, coefficient, formula)
    if min(b) >= 0:
        assert coefficient <= 0
        assert (coefficient == 0) == (len(set(b)) == 1)
    return coefficient, b3


if __name__ == '__main__':
    cases = [(0,), (5,), (0, 5), (1, 4), (5, 5),
             (0, 5, 5), (0, 0, 5), (1, 3, 9),
             (0, 5, 5, 5), (0, 0, 0, 5), (1, 3, 4, 9)]
    for b in cases:
        coefficient, b3 = exact_coefficient(b)
        print(f'C={len(b)+1}, b={b}, B3={b3}, exact t^3 coefficient={coefficient}')
    rng = np.random.default_rng(4102026)
    for c in (3, 4, 5):
        for _ in range(100):
            b = tuple(int(x) for x in rng.integers(0, 12, c-1))
            exact_coefficient(b)
    print('All 311 exact checks passed.')
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'thermal_half_unit_work'))
    from thermal_dp import evaluate
    for b in [(0,5), (0,5,5), (0,5,5,5)]:
        coefficient, _ = exact_coefficient(b)
        for t in (.01, .003, .001):
            q, h = evaluate(np.r_[0., np.array(b)*t])[2:]
            r = np.arange(1, len(q)+1)
            cov = np.dot(q*(r-q@r), h-h[0])
            print(f'b={b}, t={t:g}, cov/t^3={cov/t**3:.12g}, limit={float(coefficient):.12g}')
