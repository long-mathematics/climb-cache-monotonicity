#!/usr/bin/env python3
"""Exact, all-catalogue-size log-gap certificates for CLIMB capacities <= 4.

Only Python's standard library is required.  Every polynomial coefficient is an
arbitrary-precision integer.  No floating-point arithmetic is used for a sign.

Run:
    python verify_climb_support_lift.py --max-capacity 4 --json climb_support_results.json

Mathematical convention:
    I_n(b) = sum over labelled injections phi of prod_r p[phi(r)]**b[r].
    Z = I_n(C,...,1), G = I_n(C,...,1,1), F = Z * sum_i p_i.
    K = F-G = sum_r I_n(b+e_r).
    R_k = G E_k(K)-K E_k(G) = F**2 * partial H/partial g_k.

For m in [C+1,2*C+1], construct the full-support part of R_k and
divide by prod_i p_i, obtaining Q[m,C,k].  Check nonnegative coefficients
after p_i=x_i+...+x_m.  The support-lifting identity in the accompanying note
then proves log-gap monotonicity for EVERY N>C, not merely N<=2*C+1.
"""
from __future__ import annotations
import argparse
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import combinations, permutations
import json
from math import comb, factorial, prod
from pathlib import Path
import platform
from time import perf_counter

Exponent = tuple[int, ...]
Polynomial = dict[Exponent, int]

def injection_polynomial(n: int, parts: list[int]) -> Polynomial:
    out: Counter[Exponent] = Counter()
    for indices in permutations(range(n), len(parts)):
        e = [0]*n
        for i, b in zip(indices, parts):
            e[i] += b
        out[tuple(e)] += 1
    return dict(out)

def multiply(f: Polynomial, g: Polynomial) -> Polynomial:
    out: defaultdict[Exponent, int] = defaultdict(int)
    for e, c in f.items():
        for v, d in g.items():
            out[tuple(a+b for a, b in zip(e,v))] += c*d
    return {e:c for e,c in out.items() if c}

def support_kernels(m: int, capacity: int) -> list[Polynomial]:
    """Q[m,C,k] for 1<=k<m, from K/G pairs whose label union is all [m]."""
    C = capacity
    if not C+1 <= m <= 2*C+1:
        raise ValueError("Require C+1 <= m <= 2*C+1.")
    rows = list(range(C,0,-1))
    K: defaultdict[Exponent,int] = defaultdict(int)
    for r in range(C):
        merged = rows.copy()
        merged[r] += 1
        for e,c in injection_polynomial(m,merged).items():
            K[e] += c
    G = injection_polynomial(m, rows+[1])
    by_support: defaultdict[int,list[tuple[Exponent,int]]] = defaultdict(list)
    for v,d in G.items():
        mask = sum(1<<i for i,z in enumerate(v) if z)
        by_support[mask].append((v,d))
    full_mask = (1<<m)-1
    outputs: list[defaultdict[Exponent,int]] = [defaultdict(int) for _ in range(m-1)]
    intersection_size = 2*C+1-m
    for e,c in K.items():
        support = [i for i,z in enumerate(e) if z]
        mask = sum(1<<i for i in support)
        missing = full_mask ^ mask
        for overlap in combinations(support, intersection_size):
            gmask = missing | sum(1<<i for i in overlap)
            for v,d in by_support[gmask]:
                # Every variable occurs. Remove the strictly positive factor prod p_i.
                exponent = tuple(a+b-1 for a,b in zip(e,v))
                assert min(exponent) >= 0
                prefix_difference = 0
                for k in range(m-1):
                    prefix_difference += e[k]-v[k]
                    if prefix_difference:
                        outputs[k][exponent] += c*d*prefix_difference
    return [{e:c for e,c in out.items() if c} for out in outputs]

def direct_support_kernels(m: int, C: int) -> list[Polynomial]:
    """Independent construction using F=Z*P, without the collision identity."""
    rows = list(range(C,0,-1))
    F = multiply(injection_polynomial(m,rows), injection_polynomial(m,[1]))
    G = injection_polynomial(m,rows+[1])
    outputs: list[defaultdict[Exponent,int]] = [defaultdict(int) for _ in range(m-1)]
    for e,c in F.items():
        for v,d in G.items():
            raw = tuple(a+b for a,b in zip(e,v))
            if min(raw) == 0:
                continue
            exponent = tuple(a-1 for a in raw)
            prefix = 0
            for k in range(m-1):
                prefix += e[k]-v[k]
                if prefix:
                    outputs[k][exponent] += c*d*prefix
    return [{e:c for e,c in out.items() if c} for out in outputs]

def gap_substitution(f: Polynomial, m: int) -> Polynomial:
    """Exact successive shears give p_i=x_i+...+x_m."""
    result = f
    for i in range(m-1):
        out: defaultdict[Exponent,int] = defaultdict(int)
        for e,c in result.items():
            for moved in range(e[i]+1):
                exponent = list(e)
                exponent[i] -= moved
                exponent[i+1] += moved
                out[tuple(exponent)] += c*comb(e[i], moved)
        result = {e:c for e,c in out.items() if c}
    return result

def polynomial_hash(f: Polynomial) -> str:
    digest = sha256()
    for e,c in sorted(f.items()):
        digest.update((",".join(map(str,e))+":"+str(c)+"\n").encode("ascii"))
    return digest.hexdigest()

def evaluate(f: Polynomial, p: list[int]) -> int:
    max_exp = max((max(e) for e in f), default=0)
    powers = [[x**r for r in range(max_exp+1)] for x in p]
    return sum(c*prod(powers[i][r] for i,r in enumerate(e)) for e,c in f.items())

def injection_value_and_euler(p: list[int], parts: list[int], k: int) -> tuple[int,int]:
    value = euler = 0
    for indices in permutations(range(len(p)),len(parts)):
        w = prod(p[i]**b for i,b in zip(indices,parts))
        value += w
        euler += w*sum(b for i,b in zip(indices,parts) if i<k)
    return value,euler

def direct_R_value(p: list[int], C: int, k: int) -> int:
    b = list(range(C,0,-1))
    z,ez = injection_value_and_euler(p,b,k)
    g,eg = injection_value_and_euler(p,b+[1],k)
    return g*(ez*sum(p)+z*sum(p[:k])) - z*sum(p)*eg

def lifted_R_value(p: list[int], C: int, k: int, kernels: dict[int,list[Polynomial]]) -> int:
    total = 0
    for m in range(C+1,min(len(p),2*C+1)+1):
        for U in combinations(range(len(p)),m):
            ell = sum(i<k for i in U)
            if ell in (0,m):
                continue
            q = [p[i] for i in U]
            total += prod(q)*evaluate(kernels[m][ell-1],q)
    return total

def run(max_capacity: int) -> dict:
    if max_capacity < 1:
        raise ValueError("max_capacity must be positive")
    records = []
    cross_checks = []
    for C in range(1,max_capacity+1):
        kernels_for_lift = {}
        for m in range(C+1,2*C+2):
            started = perf_counter()
            qs = support_kernels(m,C)
            if C <= 3 or (C == 4 and m <= 6):
                assert qs == direct_support_kernels(m,C)
                cross_checks.append({"type":"independent_F_G","C":C,"m":m,"passed":True})
            if C <= 3:
                kernels_for_lift[m] = qs
            degree = C*(C+1)+2-m
            for ell,q in enumerate(qs,1):
                assert all(sum(e)==degree for e in q)
                expanded = gap_substitution(q,m)
                negatives = sum(c<0 for c in expanded.values())
                if negatives:
                    raise AssertionError(f"Negative coefficients: C={C},m={m},ell={ell}")
                uniform = (0,)*(m-1)+(degree,)
                assert expanded.get(uniform,0)==0
                strict_coefficients = None
                if m == C+1:
                    strict_coefficients = []
                    for j in range(1,m):
                        e = [0]*m
                        e[j-1] = 1
                        e[-1] = degree-1
                        expected = factorial(m)**2*(m*min(ell,j)-ell*j)
                        assert expanded.get(tuple(e),0)==expected>0
                        strict_coefficients.append(expected)
                record = {
                    "C":C,"m":m,"ell":ell,"degree":degree,
                    "kernel_terms":len(q),"gap_terms":len(expanded),
                    "negative_coefficients":negatives,
                    "minimum_nonzero_coefficient":min(expanded.values(),default=0),
                    "kernel_sha256":polynomial_hash(q),
                    "gap_sha256":polynomial_hash(expanded),
                    "strict_linear_gap_coefficients":strict_coefficients,
                }
                records.append(record)
                print(f"C={C} m={m} ell={ell}: {len(expanded)} gap terms; {negatives} negative",flush=True)
            print(f"  support m={m} completed in {perf_counter()-started:.3f}s",flush=True)
        if C <= 3:
            N = C+5
            p = list(range(N+2,2,-1))
            for k in (1,N//2,N-1):
                direct = direct_R_value(p,C,k)
                lifted = lifted_R_value(p,C,k,kernels_for_lift)
                assert direct == lifted
                cross_checks.append({"type":"exact_support_lifting","C":C,"N":N,"k":k,
                                     "passed":True,"integer_value":str(direct)})
    return {
        "description":"Exact support-kernel certificates implying all-N CLIMB log-gap monotonicity",
        "python_version":platform.python_version(),
        "arithmetic":"Python arbitrary-precision integers; no floating-point sign tests",
        "max_capacity":max_capacity,
        "total_certificates":len(records),
        "total_nonzero_gap_coefficients":sum(r["gap_terms"] for r in records),
        "negative_coefficients":sum(r["negative_coefficients"] for r in records),
        "records":records,"cross_checks":cross_checks,
    }

def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--max-capacity",type=int,default=4)
    parser.add_argument("--json",type=Path,default=Path("climb_support_results.json"))
    args = parser.parse_args()
    result = run(args.max_capacity)
    args.json.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    print(f"PASS: {result['total_certificates']} certificates; "
          f"{result['total_nonzero_gap_coefficients']} nonzero gap coefficients; "
          f"all N>C for C<= {args.max_capacity}.",flush=True)

if __name__ == "__main__":
    main()
