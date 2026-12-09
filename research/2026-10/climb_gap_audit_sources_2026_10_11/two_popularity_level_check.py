"""Exact, independent verification of the two-popularity-level certificate.

The left side is computed by enumerating injections and differentiating their
bivariate monomials.  The right side is computed separately by elementary-
symmetric polynomial arithmetic.  All calculations are integer or rational.
"""
from collections import defaultdict
from fractions import Fraction
from itertools import permutations
from math import comb, factorial
from pathlib import Path
import json
import time


def add(a, b, scale=1):
    out = list(a) + [0] * max(0, len(b) - len(a))
    for k, value in enumerate(b):
        out[k] += scale * value
    return out


def mul(a, b):
    if not a or not b:
        return []
    out = [0] * (len(a) + len(b) - 1)
    for i, value in enumerate(a):
        if value:
            for j, other in enumerate(b):
                if other:
                    out[i + j] += value * other
    return out


def translate_derivative(a, degree):
    out = [0] * degree
    for e, value in enumerate(a):
        if e:
            out[e - 1] += e * value
        if e < degree:
            out[e] += (degree - e) * value
    return out


def elementary(exponents):
    # e[k] is a univariate polynomial in z for weights z**exponent.
    e = [[1]] + [[] for _ in exponents]
    for t, exponent in enumerate(exponents):
        for k in range(t + 1, 0, -1):
            e[k] = add(e[k], [0] * exponent + e[k - 1])
    return e


def original_injection_polynomials(N, b, h):
    C, B = len(b), sum(b)
    I = [0] * (B + 1)
    numerator = [[0] * (B + 1) for _ in range(N + 1)]
    for phi in permutations(range(N), C):
        exponent = sum(br for br, label in zip(b, phi) if label < h)
        I[exponent] += 1
        selected = set(phi)
        count = 0
        for m in range(1, N + 1):
            count += (m - 1) in selected
            numerator[m][exponent] += count
    DI = translate_derivative(I, B)
    all_A = [
        add(mul(Nm, DI), mul(I, translate_derivative(Nm, B)), -1)
        for Nm in numerator
    ]
    return I, all_A


def symmetric_certificate(N, b, h):
    C, B = len(b), sum(b)
    weights = list(b) + [0] * (N - C)
    c = Fraction(factorial(h) * factorial(N - h), factorial(N - C))
    Z = elementary(weights)[h]
    Q = []
    for i in range(C):
        for j in range(C, N):
            rest = [weights[k] for k in range(N) if k not in (i, j)]
            e = elementary(rest)
            ek = lambda k: e[k] if 0 <= k < len(e) else []
            bracket = add(mul(ek(h - 1), ek(h - 1)),
                          mul(ek(h - 2), ek(h)), -1)
            assert all(value >= 0 for value in bracket)
            Q = add(Q, [0] * b[i] + bracket, b[i])
    A = [Fraction(0)] * (2 * B)
    for exponent, value in enumerate(Q):
        if value:
            assert 1 <= exponent <= 2 * B - 1
            A[exponent] += c * c * value
            A[exponent - 1] -= c * c * value
    return c, Z, A


def main():
    start = time.monotonic()
    counts = defaultdict(int)
    examples = []
    for N in range(2, 8):
        for C in range(1, N + 1):
            profiles = sorted(set([
                (1,) * C,
                (2,) * C,
                tuple(range(1, C + 1)),
                (1,) * (C - 1) + (7,),
            ]))
            for b in profiles:
                for h in range(1, N):
                    I, all_A = original_injection_polynomials(N, b, h)
                    c, Z, certificate = symmetric_certificate(N, b, h)
                    Z = Z + [0] * (len(I) - len(Z))
                    assert I == [c * z for z in Z], (N, b, h, "partition")
                    assert all_A[h] == certificate, (N, b, h, "certificate")
                    counts["two_level_profiles"] += 1
                    counts["rational_noninteger_constants"] += c.denominator != 1
                    for m, A in enumerate(all_A):
                        factor = Fraction(m, h) if m <= h else Fraction(N - m, N - h)
                        assert A == [factor * x for x in certificate], (N, b, h, m, "prefix")
                        gap = [sum(A[e] * comb(e, k) for e in range(k, len(A)))
                               for k in range(len(A))]
                        assert all(x >= 0 for x in gap), (N, b, h, m, gap)
                        assert gap[0] == 0
                        if C < N and 0 < m < N:
                            assert any(x > 0 for x in gap)
                        else:
                            assert not any(gap)
                        counts["prefix_polynomials"] += 1
                        counts["gap_coefficients"] += len(gap)
                    if (N, C, h) in {(4, 1, 2), (5, 3, 2), (7, 6, 3)} and b[-1] == 7:
                        examples.append({"N": N, "b": b, "h": h,
                                         "c": str(c), "A_h_gap": gap_coefficients(all_A[h])})
    result = {
        "status": "all exact identities and coefficient signs verified",
        "N_range": [2, 7],
        "C_range": "1 through N, including full cache boundary",
        "h_range": "1 through N-1",
        "m_range": "0 through N",
        "profiles": "all 1; all 2; 1,...,C; 1,...,1,7 (duplicates removed)",
        "counts": dict(counts),
        "elapsed_seconds": round(time.monotonic() - start, 3),
        "examples": examples,
    }
    path = Path(__file__).with_name("two_popularity_level_checks.json")
    path.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({k: v for k, v in result.items() if k != "examples"}, indent=2))


def gap_coefficients(A):
    return [sum(A[e] * comb(e, k) for e in range(k, len(A))) for k in range(len(A))]


if __name__ == "__main__":
    main()
