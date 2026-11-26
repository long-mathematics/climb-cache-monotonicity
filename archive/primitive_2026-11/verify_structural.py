#!/usr/bin/env python3
"""Exact checks for the structural primitive-kernel formulas.
Only the standard library is required. Run from this directory.
"""
from collections import Counter,defaultdict
from fractions import Fraction
from itertools import combinations
from math import comb,factorial,prod
from pathlib import Path
import json, sys
from primitive_orbits import orbit_data,kernels_from_orbits,unique_permutations
sys.path.insert(0,str(Path(__file__).resolve().parent))
try:
 from verify_climb_support_lift import support_kernels,gap_substitution
except ImportError:
 sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'climb_support_lift'))
 from verify_climb_support_lift import support_kernels,gap_substitution

def maximal_formula(C,m,ell):
    if m!=2*C+1:raise ValueError('maximal support required')
    out=defaultdict(int)
    for r in range(1,C+1):
        remaining=tuple(t-1 for t in range(1,C+1) if t!=r for _ in range(2))
        mult=prod(factorial(n) for n in Counter(remaining).values())
        assignments=list(unique_permutations(remaining))
        for i in range(ell):
            for j in range(ell,m):
                for z in range(m):
                    if z in (i,j):continue
                    rest=[a for a in range(m) if a not in (i,j,z)]
                    for ex in assignments:
                        e=[0]*m
                        for a,v in zip(rest,ex):e[a]=v
                        for ei,ej,ez,c in [(r,r-1,0,r),(r-1,r,0,-r),
                                           (r,0,r-1,1),(0,r,r-1,-1)]:
                            v=e.copy();v[i]=ei;v[j]=ej;v[z]=ez
                            out[tuple(v)]+=mult*c
    return {e:c for e,c in out.items() if c}

def layer_parameters(C,m):
    h=2*C+1-m;d=C*(C+1)//2+1;D=2*d-m
    A=factorial(m)//factorial(m-C)*comb(C,h)*factorial(C+1)
    kappa=Fraction(A*C*(C+1),m*(m-1))
    tau=Fraction(C)+Fraction(h*d,C*(C+1))
    return D,kappa,tau

def predicted_first(C,m,ell,j):
    D,kappa,tau=layer_parameters(C,m)
    return kappa*(m*min(ell,j)-ell*j)

def predicted_second(C,m,ell,a,b):
    if a>b:a,b=b,a
    D,kappa,tau=layer_parameters(C,m)
    La=m*min(ell,a)-ell*a;Lb=m*min(ell,b)-ell*b
    if m==2:return kappa*(tau-1)*La/2
    return kappa*((tau-1)*La+Fraction(D-tau,m-2)*((b-2)*La+a*Lb))/(1+(a==b))

def main():
    report={'orbit_cross_checks':[],'maximal_identity_checks':[],
            'linear_coefficients_checked':0,'quadratic_coefficients_checked':0}
    for C in range(1,5):
        for m in range(C+1,2*C+2):
            qs=kernels_from_orbits(C,m)
            assert qs==support_kernels(m,C)
            report['orbit_cross_checks'].append([C,m])
            if m==2*C+1:
                for ell,q in enumerate(qs,1):
                    assert q==maximal_formula(C,m,ell)
                    report['maximal_identity_checks'].append([C,m,ell])
            # Direct expansions in the previously small cases are an independent
            # check of the moment formulas, not the proof of their generality.
            if C<=3:
                for ell,q in enumerate(qs,1):
                    ex=gap_substitution(q,m)
                    D,kappa,tau=layer_parameters(C,m)
                    for j in range(1,m):
                        e=[0]*m;e[j-1]=1;e[-1]=D-1
                        assert ex.get(tuple(e),0)==predicted_first(C,m,ell,j)>0
                        report['linear_coefficients_checked']+=1
                    if D>=2:
                        for a in range(1,m):
                            for b in range(a,m):
                                e=[0]*m;e[a-1]+=1;e[b-1]+=1;e[-1]=D-2
                                expected=predicted_second(C,m,ell,a,b)
                                assert ex.get(tuple(e),0)==expected>=0
                                report['quadratic_coefficients_checked']+=1
            print('PASS',C,m,flush=True)
    q=kernels_from_orbits(3,6)[0];shape=(4,3,1,0,0,0)
    subset={e:c for e,c in q.items() if tuple(sorted(e,reverse=True))==shape}
    assert gap_substitution(subset,6).get(shape)==-6
    assert gap_substitution(q,6).get(shape)==234
    report['shape_counterexample']={'C':3,'m':6,'ell':1,'shape':shape,
                                   'shape_gap_coefficient':-6,'full_gap_coefficient':234}
    # The maximal-sector proof is not contingent on this finite check.
    report['status']='PASS'
    Path('structural_checks.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))
if __name__=='__main__':main()
