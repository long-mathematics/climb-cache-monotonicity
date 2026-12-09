"""Small standalone exact verifiers; Python standard library only.

This file is independent of gap_polynomial_audit.py. It verifies two
obstructions to proposed strengthenings, not to the core A_m conjecture:
(1) adjacent coefficients of the common-additive-noise expansion need not
    have increasing G/F ratios;
(2) all Bruhat rectangle heights need not have nonnegative covariances.
"""
from collections import defaultdict
from fractions import Fraction
from itertools import permutations
from math import comb
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parent


def multiply(a, b):
    result = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            result[i+j] += x*y
    return result


def injective_univariate(base, exponents):
    """Enumerate labeled-slot injections directly, expanding (base_i+t)^b."""
    degree = sum(exponents)
    result = [0] * (degree+1)
    for chosen in permutations(range(len(base)), len(exponents)):
        polynomial = [1]
        for i, exponent in zip(chosen, exponents):
            term = [comb(exponent,k)*base[i]**(exponent-k)
                    for k in range(exponent+1)]
            polynomial = multiply(polynomial, term)
        for k, coefficient in enumerate(polynomial):
            result[k] += coefficient
    return result


def direct_gap_coefficient(N, exponents, target):
    """Independent labeled-injection coefficient calculation.

    For each p-monomial, assign each gap x_j to one of its eligible factors
    from p_1,...,p_j. This avoids building or multiplying gap polynomials.
    """
    assert sum(exponents) == sum(target)
    total = 0
    for chosen in permutations(range(N), len(exponents)):
        powers = [0]*N
        for i, exponent in zip(chosen, exponents):
            powers[i] = exponent
        available = 0
        coefficient = 1
        for j in range(N-1):
            available += powers[j]
            if available < target[j]:
                coefficient = 0
                break
            coefficient *= comb(available, target[j])
            available -= target[j]
        total += coefficient
    return total


def coefficient_F(N, b, target):
    """Here rho=1: F=I_b P_1, including request/cache collisions."""
    total = 0
    # P_1 = x_1+2x_2+...+N x_N after the gap substitution.
    for j, value in enumerate(target):
        if value:
            lowered = list(target)
            lowered[j] -= 1
            total += (j+1)*direct_gap_coefficient(N, b, lowered)
    return total


def verify_noise_family():
    rows = []
    for M in range(2, 13):
        degree = 2*M+2
        table = {}
        for label, exponents in [('f',(1,M,M)), ('g',(1,1,M,M))]:
            for k in [M,M+1]:
                values = []
                for j in range(3):
                    target = (degree-k-j,j,0,0,k)
                    value = coefficient_F(5,exponents,target) if label=='f' else direct_gap_coefficient(5,exponents,target)
                    values.append(value)
                table[f'{label}{k}'] = values
        f, fp, g, gp = (table[f'{label}{k}'] for label,k in [('f',M),('f',M+1),('g',M),('g',M+1)])
        assert f[:2] == [0,6*(M+1)]
        assert fp[0] == 24
        assert g == [0,0,6*M*(M-1)]
        assert gp[:2] == [0,12*(M+2)]
        coefficient = sum(gp[j]*f[2-j]-g[j]*fp[2-j] for j in range(3))
        assert coefficient == 72*(-M*M+5*M+2)
        rows.append(dict(M=M,coefficient=coefficient,coefficient_table=table))
    base = (101,1,0,0,0)
    F = multiply(injective_univariate(base,(1,6,6)),[sum(base),len(base)])
    G = injective_univariate(base,(1,1,6,6))
    minor = G[7]*F[6]-G[6]*F[7]
    assert minor == -4068423192814382367557285904
    ratio6, ratio7 = Fraction(G[6],F[6]), Fraction(G[7],F[7])
    assert ratio7 < ratio6
    return dict(
        provenance='Our explicit adjacent-noise-minor strengthening; no identification with Claude\'s undefined implementation.',
        definition='F(x,t)=sum f_k(x)t^k, G(x,t)=sum g_k(x)t^k, t=x_N; test g_(k+1)f_k-g_k f_(k+1).',
        family='N=5, b=(1,M,M), rho=1, k=M, gap coefficient x_1^(2M+1)*x_2^2 (x_3=x_4 exponent zero).',
        exact_formula='72*(-M^2+5*M+2)',
        finite_formula_checks=rows,
        numerical_ratio_counterexample=dict(
            N=5,b=[1,6,6],rho=1,base=list(base),
            f6=F[6],f7=F[7],g6=G[6],g7=G[7],
            g6_over_f6=str(ratio6),g7_over_f7=str(ratio7),
            adjacent_minor=minor))


def verify_rectangle_counterexample():
    b = (2,1,0)
    p = (100,10,1)
    rows = []
    for sigma in permutations(range(3)):
        weight = 1
        for r, item in enumerate(sigma):
            weight *= p[item]**b[r]
        H11 = int(sigma[0] == 0)
        H22 = sum(item < 2 for item in sigma[:2])
        rows.append((sigma,weight,H11,H22))
    Z = sum(row[1] for row in rows)
    mean1 = Fraction(sum(w*a for _,w,a,c in rows),Z)
    mean2 = Fraction(sum(w*c for _,w,a,c in rows),Z)
    mixed = Fraction(sum(w*a*c for _,w,a,c in rows),Z)
    covariance = mixed-mean1*mean2
    assert Z == 120210
    assert covariance == Fraction(-790000,144504441)
    return dict(N=3,b=list(b),p=list(p),Z=Z,
                definition='H_(k,m)=number of rows r<=k with sigma(r)<=m; all mathematical indices 1-based.',
                mean_H11=str(mean1),mean_H22=str(mean2),
                covariance_H11_H22=str(covariance),
                rows=[dict(permutation=[i+1 for i in sigma],weight=w,H11=a,H22=c) for sigma,w,a,c in rows])


if __name__ == '__main__':
    result = dict(noise=verify_noise_family(),rectangles=verify_rectangle_counterexample())
    target = ROOT/'exact_obstruction_results.json'
    target.write_text(json.dumps(result,indent=2)+'\n')
    print('Exact checks passed: noise family M=2..12, numerical noise reversal, and N3 rectangle covariance.')
    print(target.name)
