"""Exact beta=2 escort-mean certificates for C=3,4,5.

All polynomial coefficients use Python integers.  No floating-point
inequality test is used.  This certifies only multiplier 2, not the
Shannon derivative at multiplier 1.

For x_j=exp(b_j)>=1, define the deleted-rank permanent Z_r(x).
The desired beta=2 numerator is
 F = (sum_r r Z_r(x^2))(sum_s Z_s(x)^2)
       - (sum_r Z_r(x^2))(sum_s s Z_s(x)^2).
By competitor symmetry, assume 1<=x_1<=...<=x_(C-1), write
 x_j=prod_{k<=j}y_k with y_k>=1, factor a positive y monomial,
and expand the remaining polynomial at y_k=1+u_k.

Run this file to regenerate replica_two_certificate_results.json.
"""

from collections import defaultdict
from itertools import permutations
from math import comb
from pathlib import Path
import hashlib
import json
import numpy as np


def multiply(left, right):
    out = defaultdict(int)
    for aa, av in left.items():
        for bb, bv in right.items():
            exponent = tuple(a+b for a, b in zip(aa, bb))
            out[exponent] += av*bv
    return dict(out)


def certify(capacity):
    n = capacity-1
    cofactors = [
        dict.fromkeys(permutations([s for s in range(1, capacity+1)
                                   if s != r]), 1)
        for r in range(1, capacity+1)
    ]
    diagonal = [
        {tuple(2*a for a in exp): val for exp, val in z.items()}
        for z in cofactors
    ]
    escort = [multiply(z, z) for z in cofactors]
    numerator = defaultdict(int)
    for r in range(capacity):
        for s in range(capacity):
            if r == s:
                continue
            for exp, val in multiply(diagonal[r], escort[s]).items():
                numerator[exp] += (r-s)*val
    numerator = {exp: val for exp, val in numerator.items() if val}

    # Under x_j=prod_{k<=j}y_k, the y_k exponent is a suffix sum.
    ordered = {
        tuple(sum(exp[k:]) for k in range(n)): val
        for exp, val in numerator.items()
    }
    factored = tuple(min(exp[k] for exp in ordered) for k in range(n))
    residual = {
        tuple(exp[k]-factored[k] for k in range(n)): val
        for exp, val in ordered.items()
    }
    degrees = tuple(max(exp[k] for exp in residual) for k in range(n))
    coefficients = np.zeros(tuple(d+1 for d in degrees), dtype=object)
    for exp, val in residual.items():
        coefficients[exp] = val

    # Exact binomial transform, one coordinate at a time.
    for axis in range(n):
        coefficients = np.moveaxis(coefficients, axis, 0)
        length = coefficients.shape[0]
        transform = np.array([
            [comb(j, i) if i <= j else 0 for j in range(length)]
            for i in range(length)
        ], dtype=object)
        coefficients = np.tensordot(transform, coefficients, axes=1)
        coefficients = np.moveaxis(coefficients, 0, axis)

    nonzero = [int(v) for v in coefficients.flat if v]
    assert nonzero and min(nonzero) > 0
    # The whole numerator must vanish when competitors coincide,
    # i.e. u_2=...=u_n=0, for arbitrary common x_1=1+u_1.
    assert all(coefficients[(j,)+(0,)*(n-1)] == 0
               for j in range(coefficients.shape[0]))
    digest = hashlib.sha256()
    for exp in np.ndindex(coefficients.shape):
        val = int(coefficients[exp])
        if val:
            digest.update((str(exp)+":"+str(val)+"\n").encode())
    return {
        "capacity": capacity,
        "multiplier": 2,
        "original_nonzero_monomials": len(numerator),
        "positive_factored_y_exponents": factored,
        "residual_multidegree": degrees,
        "shifted_nonzero_coefficients": len(nonzero),
        "shifted_minimum_nonzero_coefficient": min(nonzero),
        "shifted_negative_coefficients": 0,
        "shifted_coefficient_sum": str(sum(nonzero)),
        "shifted_sparse_coefficient_sha256": digest.hexdigest(),
        "arithmetic": "Python arbitrary-precision integers",
        "scope": "Global beta=2 escort mean comparison only; no Shannon implication.",
    }


if __name__ == "__main__":
    results = [certify(c) for c in (3, 4, 5)]
    target = Path(__file__).with_name("replica_two_certificate_results.json")
    target.write_text(json.dumps(results, indent=2)+"\n")
    print(json.dumps(results, indent=2))
