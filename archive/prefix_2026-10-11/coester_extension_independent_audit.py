"""Independent exact audit of the repeated-zero Coester consequence.

This does not call the proposed injection or its inverse. It constructs
per-item signed polynomials directly from labeled cache states, checks
selected full gap expansions, and checks rational per-item/cost bounds by
independent exact state enumeration. The universal claim rests on the
written injection proof, not on these finite checks.
"""
from collections import defaultdict
from fractions import Fraction
from itertools import permutations
from pathlib import Path
import json,math,random
from gap_polynomial_engine import gap_transform,summary,clean

ROOT=Path(__file__).resolve().parent


def cache_states(N,C):
    for chosen in permutations(range(N),C):
        levels=[0]*N
        for rank,item in enumerate(chosen,1):levels[item]=rank
        yield tuple(levels)


def coefficient_checks(N,C):
    states=list(cache_states(N,C))
    rows=[]
    for j in range(N):
        polynomial=defaultdict(int)
        for levels in states:
            a=list(levels);a[j]+=1;polynomial[tuple(a)]+=1
            for i in range(j):
                if levels[i]<levels[j]:
                    a=list(levels);a[i]+=1;polynomial[tuple(a)]-=1
                    a=list(levels);a[j]+=1;polynomial[tuple(a)]+=1
        polynomial=clean(polynomial)
        row=dict(N=N,C=C,j=j+1,**summary(polynomial,gap_transform(polynomial)))
        assert row['negative_monomials']==0
        rows.append(row)
    return rows


def cost_coefficient_check(N,C):
    """Directly form 2*T*Z-G, without using per-item certificates."""
    polynomial=defaultdict(int)
    for levels in cache_states(N,C):
        for i in range(N):
            coefficient=2*int(i>=C)-int(levels[i]==0)
            if coefficient:
                exponent=list(levels);exponent[i]+=1
                polynomial[tuple(exponent)]+=coefficient
    polynomial=clean(polynomial)
    row=dict(N=N,C=C,**summary(polynomial,gap_transform(polynomial)))
    assert row['negative_monomials']==0
    return row


def exact_profile(p,C,q=None,beta=Fraction(1)):
    p=tuple(p);q=tuple(p if q is None else q);N=len(p)
    Z=0;inversions=[0]*N;miss=0
    for levels in cache_states(N,C):
        weight=math.prod(qi**level for qi,level in zip(q,levels))
        Z+=weight
        omitted=sum(pi for pi,level in zip(p,levels) if level==0)
        miss+=weight*omitted
        for j in range(N):
            inversions[j]+=weight*sum(p[i]-p[j] for i in range(j) if levels[i]<levels[j])
        excess=omitted-sum(p[C:])
        all_tail_inversions=sum(p[i]-p[j] for j in range(C,N) for i in range(j) if levels[i]<levels[j])
        assert excess<=all_tail_inversions
    for j in range(N):
        assert beta.numerator*inversions[j]<=beta.denominator*p[j]*Z
    assert beta.numerator*miss<=(beta.numerator+beta.denominator)*sum(p[C:])*Z
    return dict(N=N,C=C,p=list(p),cache_strengths=list(q),beta=str(beta),
                per_item_slack=[str(Fraction(pj,beta)-Fraction(s,Z)) for pj,s in zip(p,inversions)],
                miss_over_static=str(Fraction(miss,Z*sum(p[C:]))),
                upper_bound=str(1+1/beta),
                all_statewise_matching_inequalities_passed=True)


if __name__=='__main__':
    coefficient_rows=[]
    cost_rows=[]
    for N,C in [(3,1),(4,2),(5,1),(5,3),(6,1),(6,4)]:
        coefficient_rows.extend(coefficient_checks(N,C))
        cost_rows.append(cost_coefficient_check(N,C))
    profiles=[]
    for p,C in [((1000,17,11,3,1),2),((1000,17,11,3,1),3),
                ((1000,17,11,3,1),4),((6,5,4,3,2,1),4),((9,9,1,1,1,1),3)]:
        for beta in [1,2,3]:profiles.append(exact_profile(p,C,[pi**beta for pi in p],Fraction(beta)))
    rng=random.Random(20261011)
    for _ in range(10):
        N=rng.randrange(3,8);C=rng.randrange(1,N)
        p=tuple(sorted((rng.randrange(1,101) for _ in range(N)),reverse=True))
        beta=rng.choice([1,2,3])
        profiles.append(exact_profile(p,C,[pi**beta for pi in p],Fraction(beta)))
    roots=(5,3,2,1)
    for num,den in [(3,2),(5,4)]:
        p=[a**den for a in roots];q=[a**num for a in roots]
        profiles.append(exact_profile(p,2,q,Fraction(num,den)))
    sharpness=[exact_profile((9*A,4*A,A,2,1),3) for A in [10,100,1000,10000]]
    result=dict(
        provenance='Independent direct state/polynomial audit; injection implementation is not called.',
        coefficient_records=coefficient_rows,cost_coefficient_records=cost_rows,exact_profile_records=profiles,
        finite_sharpness_sequence=sharpness,
        summary=dict(coefficient_polynomials=len(coefficient_rows),
                     nonzero_gap_coefficients=sum(r['gap_monomials'] for r in coefficient_rows),
                     negative_coefficients=sum(r['negative_monomials'] for r in coefficient_rows),
                     cost_polynomials=len(cost_rows),cost_nonzero_gap_coefficients=sum(r['gap_monomials'] for r in cost_rows),
                     cost_negative_coefficients=sum(r['negative_monomials'] for r in cost_rows),
                     exact_profiles=len(profiles),per_item_inequalities=sum(r['N'] for r in profiles),
                     sharpness_profiles=len(sharpness)))
    (ROOT/'coester_extension_independent_audit.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result['summary'],indent=2))
    print('Sharpness ratios:',[float(Fraction(r['miss_over_static'])) for r in sharpness])
