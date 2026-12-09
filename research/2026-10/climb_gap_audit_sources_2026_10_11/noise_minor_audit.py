"""Audit a PRECISE new noise refinement, not Claude's unspecified version.

Let F(x,t)=sum_k f_k(x)t^k and G(x,t)=sum_k g_k(x)t^k after the ordered
gap substitution, with t=x_N.  Test every adjacent likelihood minor
g_(k+1) f_k - g_k f_(k+1) coefficientwise in x_1,...,x_(N-1).
The degree-wise ratios g_k/f_k are the resulting explicitly defined
conditional-noise comparison; no claim is made about another implementation.
"""
from collections import defaultdict
from pathlib import Path
from itertools import combinations_with_replacement
import json,time
from gap_polynomial_audit import injective_poly,power_sum,mul,add,gap_transform,summary,coefficient_oracle

ROOT=Path(__file__).resolve().parent

def compositions_bounded(target):
    prefix=[]
    def rec(i):
        if i==len(target):yield tuple(prefix);return
        for a in range(target[i]+1):
            prefix.append(a);yield from rec(i+1);prefix.pop()
    yield from rec(0)

def split_t(poly):
    out=defaultdict(dict)
    for a,c in poly.items():out[a[-1]][a[:-1]]=c
    return out

def check_noise(N,b,rho):
    start=time.monotonic();degree=sum(b)+rho
    F=mul(injective_poly(N,tuple(sorted(b))),power_sum(N,rho))
    G=injective_poly(N,tuple(sorted(tuple(b)+(rho,))))
    ff=split_t(gap_transform(F));gg=split_t(gap_transform(G))
    records=[]
    for k in range(degree):
        minor=add(mul(gg[k+1],ff[k]),mul(gg[k],ff[k+1]),-1)
        record=dict(k=k,**summary({},minor))
        if record['first_negative']:
            witness=record['first_negative'];w=tuple(witness['exponent']);value=0
            for u in compositions_bounded(w):
                v=tuple(a-b for a,b in zip(w,u))
                value+=coefficient_oracle(G,u+(k+1,))*coefficient_oracle(F,v+(k,))
                value-=coefficient_oracle(G,u+(k,))*coefficient_oracle(F,v+(k+1,))
            assert value==witness['coefficient']
            record['independent_triangular_coefficient_check']=True
        records.append(record)
        if record['negative_monomials']:break
    return dict(N=N,b=list(b),rho=rho,total_degree=degree,minor_records=records,
                negative_minors=sum(r['negative_monomials']>0 for r in records),
                elapsed_seconds=time.monotonic()-start)

if __name__=='__main__':
    cases=[]
    for N in [2,3,4]:
        for C in range(1,min(N,3)):
            for b in combinations_with_replacement(range(1,5),C):
                for rho in [1,2,3,4]:cases.append((N,b,rho))
    for N in [3,4]:
        for M in [6,8,12,20,32]:
            for rho in [1,2,4,8]:cases.append((N,(1,M),rho))
    for b in [(1,1,2),(1,2,3),(1,1,8),(1,2,8),(1,8,8),(2,3,8)]:
        for N in [4,5]:
            for rho in [1,2,4,8]:cases.append((N,b,rho))
    cases=list(dict.fromkeys(cases));records=[];start=time.monotonic()
    for N,b,rho in cases:
        row=check_noise(N,b,rho);records.append(row)
        print(json.dumps({key:value for key,value in row.items() if key!='minor_records'}),flush=True)
        out=dict(definition='F(x,t)=sum f_k(x)t^k, G(x,t)=sum g_k(x)t^k; test g_(k+1)f_k-g_k f_(k+1) gap coefficients, t=x_N.',
                 provenance='Our explicit strengthening; Claude implementation undefined.',planned_cases=len(cases),completed_cases=len(records),
                 elapsed_seconds=time.monotonic()-start,records=records)
        (ROOT/'noise_minor_results.json').write_text(json.dumps(out,indent=2))
        if row['negative_minors']:break
