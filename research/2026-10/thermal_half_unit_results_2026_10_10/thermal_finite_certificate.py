"""Exact finite certificate for the staircase thermal half bound, C <= 5.

Intermediate research code.  The stronger polynomial bound used here is false
in general (a C=7 counterexample is known), so this is NOT an all-C proof.

For sorted a, write d_k=a_{k+1}-a_k >= 0, and let R run through permutations
of 1,...,C.  Set t_k(R)=sum_{j>k}R_j-(C-k)(C-k+1)/2.
For a tag i and an ordered pair (R,S), write A=t(R)+t(S),
c_k=(R_i-S_i)(t_k(R)-t_k(S)), and B=R_i+S_i-1.
If Z=sum_R exp(a.R), E_min=min_R a.R, and
D_i=E R_i+Cov(R_i,a.R), then

  2 exp(-2 E_min) Z^2 (D_i-1/2)
    = sum_(R,S) exp(d.A) [ B + sum_k c_k d_k ].

Put y_k=exp(d_k/2).  Since 0 <= d_k <= y_k-y_k^{-1}, the
last expression is at least the finite integer polynomial

  Q_i(y)=sum_(R,S) B y^(2A)
       + sum_(R,S),k:c_k<0 c_k [y^(2A+e_k)-y^(2A-e_k)].

This program expands Q_i(1+u) using exact Python integers and checks every
coefficient for positivity.  Positivity therefore implies D_i>1/2 for all
finite sorted a.  Coordinate symmetry handles every unsorted a as well.

Requirements: Python 3 and NumPy.  Run e.g.
  python thermal_finite_certificate.py --max-c 5
"""

from __future__ import annotations

import argparse
import itertools
import json
import math
import time
from pathlib import Path

import numpy as np


def exact_certificate(c: int) -> dict:
    if c == 1:
        return {
            "C": 1,
            "coefficients_per_tag": 1,
            "total_coefficients": 1,
            "minimum": 1,
            "maximum": 1,
            "positive": True,
            "tags": [{"tag": 1, "minimum": 1, "maximum": 1}],
        }
    ranks = np.array(list(itertools.permutations(range(1, c + 1))), dtype=np.int64)
    cuts = np.stack(
        [ranks[:, k:].sum(axis=1) - (c - k) * (c - k + 1) // 2 for k in range(1, c)],
        axis=1,
    )
    sums = (cuts[:, None, :] + cuts[None, :, :]).reshape(-1, c - 1)
    cut_differences = (cuts[:, None, :] - cuts[None, :, :]).reshape(-1, c - 1)
    rank_differences = (ranks[:, None, :] - ranks[None, :, :]).reshape(-1, c)
    bases = (ranks[:, None, :] + ranks[None, :, :] - 1).reshape(-1, c)
    shape = tuple(4 * k * (c - k) + 1 for k in range(1, c))
    pascal = [
        np.array(
            [[math.comb(p, a) if p >= a else 0 for p in range(n)] for a in range(n)],
            dtype=object,
        )
        for n in shape
    ]
    tags = []
    for tag in range(c):
        coefficients = np.zeros(shape, dtype=object)
        np.add.at(coefficients, tuple((2 * sums).T), bases[:, tag])
        for k in range(c - 1):
            signed = rank_differences[:, tag] * cut_differences[:, k]
            mask = signed < 0
            indices = 2 * sums[mask]
            indices[:, k] += 1
            np.add.at(coefficients, tuple(indices.T), signed[mask])
            indices[:, k] -= 2
            np.add.at(coefficients, tuple(indices.T), -signed[mask])
        # Replace y_k by 1+u_k: [u^a](1+u)^p = binom(p,a).
        for axis, matrix in enumerate(pascal):
            coefficients = np.moveaxis(
                np.tensordot(matrix, coefficients, axes=(1, axis)), 0, axis
            )
        minimum = min(coefficients.flat)
        maximum = max(coefficients.flat)
        # Check that arbitrary-precision Python integers survived every step.
        assert all(isinstance(value, int) for value in coefficients.flat)
        assert coefficients[(0,) * (c - 1)] == c * math.factorial(c) ** 2
        assert coefficients[tuple(n - 1 for n in shape)] == 2 * tag + 1
        tags.append({"tag": tag + 1, "minimum": minimum, "maximum": maximum})
        if minimum <= 0:
            raise AssertionError(f"C={c}, tag={tag + 1}: nonpositive coefficient {minimum}")
    count = math.prod(shape)
    return {
        "C": c,
        "coefficient_shape": shape,
        "coefficients_per_tag": count,
        "total_coefficients": c * count,
        "minimum": min(tag["minimum"] for tag in tags),
        "maximum": max(tag["maximum"] for tag in tags),
        "positive": True,
        "tags": tags,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--max-c", type=int, default=5)
    parser.add_argument("--output", type=Path)
    arguments = parser.parse_args()
    results = []
    for c in range(1, arguments.max_c + 1):
        start = time.monotonic()
        result = exact_certificate(c)
        result["elapsed_seconds"] = round(time.monotonic() - start, 3)
        results.append(result)
        print(json.dumps(result), flush=True)
        if arguments.output:
            arguments.output.write_text(json.dumps(results, indent=2) + "\n")


if __name__ == "__main__":
    main()
