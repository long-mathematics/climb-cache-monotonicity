"""Exact prefix logarithmic-tilt numerators in ordered gap variables.

L_h=sum_(i<=h) p_i partial_i; H=1-G/F; K_h=G L_h F-F L_h G.
F=I_b P_rho and G=I_(b,rho); cache slots and request slot are labeled.
The copied sparse engine is unchanged from the preceding independent audit.
"""
from collections import defaultdict
from itertools import combinations_with_replacement
from pathlib import Path
import argparse,json,time
from gap_polynomial_engine import injective_poly,power_sum,mul,add,clean,gap_transform,summary,coefficient_oracle

ROOT=Path(__file__).resolve().parent


def euler_prefix(poly,h):
    return clean({a:c*sum(a[:h]) for a,c in poly.items()})


def original_prefixes(N,b,rho=1):
    F=mul(injective_poly(N,tuple(sorted(b))),power_sum(N,rho))
    G=injective_poly(N,tuple(sorted(tuple(b)+(rho,))))
    out=[defaultdict(int) for h in range(1,N)]
    for a,ca in F.items():
        for c,cc in G.items():
            exponent=tuple(u+v for u,v in zip(a,c))
            coefficient=ca*cc
            prefix=0
            for h in range(N-1):
                prefix+=a[h]-c[h]
                if prefix:out[h][exponent]+=coefficient*prefix
    return [clean(p) for p in out],F,G


def gap_euler_prefix(poly,h):
    """Independently apply L_h in x coordinates.

    d x_i/ds=x_i for i<h; d x_h/ds=p_h=sum_(j>=h)x_j;
    later gaps do not move when p_1,...,p_h are scaled by exp(s).
    """
    result=defaultdict(int)
    for a,c in poly.items():
        result[a]+=c*sum(a[:h-1])
        if a[h-1]:
            lowered=list(a);lowered[h-1]-=1
            for j in range(h-1,len(a)):
                exponent=lowered.copy();exponent[j]+=1
                result[tuple(exponent)]+=c*a[h-1]
    return clean(result)


def check_system(N,b,rho=1,independent=False):
    start=time.monotonic()
    originals,F,G=original_prefixes(N,b,rho)
    rows=[]
    if independent:
        fx,gx=gap_transform(F),gap_transform(G)
    for h,original in enumerate(originals,1):
        expanded=gap_transform(original)
        row=dict(N=N,b=list(b),rho=rho,h=h,**summary(original,expanded))
        if independent:
            assert original==add(mul(G,euler_prefix(F,h)),mul(F,euler_prefix(G,h)),-1)
            alternative=add(mul(gx,gap_euler_prefix(fx,h)),mul(fx,gap_euler_prefix(gx,h)),-1)
            assert alternative==expanded
            row['independent_original_and_gap_derivative_check']=True
        if row['first_negative']:
            witness=row['first_negative']
            assert coefficient_oracle(original,tuple(witness['exponent']))==witness['coefficient']
            row['independent_witness_coefficient_check']=True
        rows.append(row)
    return dict(N=N,b=list(b),rho=rho,records=rows,
                negative_prefixes=sum(row['negative_monomials']>0 for row in rows),
                elapsed_seconds=time.monotonic()-start)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--mode',choices=['claimed','small','stress'],default='claimed')
    args=parser.parse_args()
    if args.mode=='claimed':
        pairs=[(3,1),(3,2),(4,2),(4,3),(5,2),(5,3),(5,4),(6,3),(6,4)]
        cases=[(N,tuple(range(1,C+1)),1) for N,C in pairs]
    elif args.mode=='small':
        cases=[(N,b,1) for N in [2,3,4] for C in range(1,N)
               for b in combinations_with_replacement(range(1,5),C)]
    else:
        cases=[]
        for N in [3,4,5]:
            for M in [6,12,24]:
                for b in [(1,M),(1,1,M),(1,M,M),(2,3,M)]:
                    if len(b)<N and (N<5 or M<=12):cases.append((N,b,1))
        cases += [(N,b,rho) for N,b in [(3,(1,6)),(4,(1,2,6)),(5,(1,2,3))]
                  for rho in [2,6,12]]
    cases=list(dict.fromkeys(cases))
    results=[];start=time.monotonic()
    for N,b,rho in cases:
        row=check_system(N,b,rho,independent=(N<=4 and sum(b)<=5))
        results.append(row)
        print(json.dumps({k:v for k,v in row.items() if k!='records'}),flush=True)
        data=dict(definition='K_h=G L_h F-F L_h G; L_h=sum_(i<=h)p_i partial_i; p_i=sum_(j>=i)x_j; F=I_b P_rho; G=I_(b,rho).',
                  mode=args.mode,planned_systems=len(cases),completed_systems=len(results),
                  elapsed_seconds=time.monotonic()-start,systems=results)
        (ROOT/f'prefix_{args.mode}_results.json').write_text(json.dumps(data,indent=2)+'\n')
        if row['negative_prefixes']:break


if __name__=='__main__':main()
