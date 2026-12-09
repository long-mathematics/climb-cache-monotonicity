"""Independent exact-integer audit of CLIMB gap-polynomial claims.

The primary computation first forms polynomials in the original p variables,
then substitutes p_i=x_i+p_(i+1) one coordinate at a time.  This deliberately
does not assume the desired positivity during intermediate cancellations.
All rank/item indices in the mathematical report are 1-based.
"""
from collections import Counter,defaultdict
from functools import lru_cache
from itertools import combinations_with_replacement
from math import comb,factorial
from pathlib import Path
import argparse,json,time,hashlib

ROOT=Path(__file__).resolve().parent

def clean(poly):return {a:c for a,c in poly.items() if c}

def add(a,b,scale=1):
    out=defaultdict(int,a)
    for k,v in b.items():out[k]+=scale*v
    return clean(out)

def mul(a,b):
    out=defaultdict(int)
    for u,cu in a.items():
        for v,cv in b.items():out[tuple(x+y for x,y in zip(u,v))]+=cu*cv
    return clean(out)

def derivative(poly,index=None):
    out=defaultdict(int)
    for a,c in poly.items():
        for j in (range(len(a)) if index is None else (index,)):
            if a[j]:
                v=list(a);v[j]-=1;out[tuple(v)]+=a[j]*c
    return clean(out)

def wronskian(left,right,index=None):
    """left*D(right) - right*D(left), D=sum partials if index=None."""
    return add(mul(left,derivative(right,index)),mul(right,derivative(left,index)),-1)

def multiset_permutations(values):
    counts=Counter(values);keys=sorted(counts);prefix=[];length=len(values)
    def rec():
        if len(prefix)==length:
            yield tuple(prefix);return
        for x in keys:
            if counts[x]:
                counts[x]-=1;prefix.append(x)
                yield from rec()
                prefix.pop();counts[x]+=1
    yield from rec()

@lru_cache(maxsize=None)
def injective_poly(N,b):
    """The exact I_b: slots are labeled, even if their exponents repeat."""
    b=tuple(b)
    if len(b)>N:return {}
    assert all(x>0 for x in b)
    factor=1
    for multiplicity in Counter(b).values():factor*=factorial(multiplicity)
    return {a:factor for a in multiset_permutations(b+(0,)*(N-len(b)))}

def power_sum(N,rho):
    assert rho>0
    return {tuple(rho if j==i else 0 for j in range(N)):1 for i in range(N)}

def core_original(N,b,m):
    I=injective_poly(N,tuple(sorted(b)))
    numerator={a:c*sum(x>0 for x in a[:m]) for a,c in I.items()}
    numerator=clean(numerator)
    return wronskian(numerator,I),I,numerator

def request_original(N,b,rho):
    I=injective_poly(N,tuple(sorted(b)))
    F=mul(I,power_sum(N,rho))
    G=injective_poly(N,tuple(sorted(tuple(b)+(rho,))))
    return wronskian(F,G),F,G

@lru_cache(maxsize=None)
def binomial_row(n):return tuple(comb(n,j) for j in range(n+1))

def gap_transform(poly):
    """Substitute p_i=x_i+...+x_N using repeated exact binomial transforms."""
    if not poly:return {}
    N=len(next(iter(poly)))
    out=poly.copy()
    for i in range(N-1):
        nxt=defaultdict(int)
        for a,c in out.items():
            power=a[i]
            for j,binomial in enumerate(binomial_row(power)):
                v=list(a);v[i]=j;v[i+1]+=power-j
                nxt[tuple(v)]+=c*binomial
        out=clean(nxt)
    return out

def coefficient_oracle(original,gap_exponent):
    """Independent triangular multinomial formula for one gap coefficient."""
    degree=sum(gap_exponent);total=0
    for a,c in original.items():
        if sum(a)!=degree:continue
        available=0;factor=c
        for i in range(len(a)-1):
            available+=a[i]
            chosen=gap_exponent[i]
            if chosen>available:
                factor=0;break
            factor*=comb(available,chosen)
            available-=chosen
        total+=factor
    return total

def summary(original,expanded):
    negatives=sorted((a,c) for a,c in expanded.items() if c<0)
    digest=hashlib.sha256()
    for a,c in sorted(expanded.items()):digest.update((str(a)+':'+str(c)+'\n').encode())
    return dict(original_monomials=len(original),gap_monomials=len(expanded),
                minimum_nonzero_coefficient=min(expanded.values(),default=0),
                negative_monomials=len(negatives),
                first_negative=dict(exponent=list(negatives[0][0]),coefficient=negatives[0][1]) if negatives else None,
                coefficient_sha256=digest.hexdigest())

def check_case(kind,N,b,m=None,rho=1,independent=False):
    t=time.monotonic()
    if kind=='core':original,I,num=core_original(N,b,m)
    else:original,I,num=request_original(N,b,rho)
    expanded=gap_transform(original)
    result=dict(kind=kind,N=N,b=list(b),**summary(original,expanded))
    if kind=='core':result['m']=m
    else:result['rho']=rho
    if independent:
        # D becomes exactly partial/partial x_N under the gap substitution.
        if kind=='core':alt=wronskian(gap_transform(num),gap_transform(I),N-1)
        else:alt=wronskian(gap_transform(I),gap_transform(num),N-1)
        assert alt==expanded,(kind,N,b,m,rho)
        result['independent_derivative_check']=True
    if result['first_negative']:
        witness=result['first_negative']
        assert coefficient_oracle(original,tuple(witness['exponent']))==witness['coefficient']
        result['independent_witness_coefficient_check']=True
    result['elapsed_seconds']=time.monotonic()-t
    return result

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--large-gap',action='store_true')
    parser.add_argument('--small',action='store_true')
    args=parser.parse_args()
    records=[]
    if args.large_gap:
        cases=[('core',3,(a,M),m,1) for a in [1,2,3] for M in [a,4,6,8,12,20,32,48,64] if M>=a for m in [1,2]]
    else:
        cases=[]
        for N in [3,4]:
            for C in range(1,N):
                for b in combinations_with_replacement(range(1,5),C):
                    for m in range(1,N):cases.append(('core',N,b,m,1))
        cases += [('Q',N,tuple(range(1,C+1)),None,1) for N in range(2,6) for C in range(1,min(N,4))]
    for kind,N,b,m,rho in cases:
        row=check_case(kind,N,b,m,rho,independent=(sum(b)<=4 and N<=4))
        records.append(row)
        print(json.dumps(row),flush=True)
        if row['negative_monomials']:break
    out=dict(definitions='I_b=sum over labeled-slot injections; A_m=N_m D I-I D N_m; Q=F D G-G D F; p_i=sum_(j>=i)x_j; D=partial_xN after substitution.',
             records=records,negative_cases=sum(r['negative_monomials']>0 for r in records))
    target=ROOT/('large_gap_results.json' if args.large_gap else 'small_case_results.json')
    target.write_text(json.dumps(out,indent=2))

if __name__=='__main__':main()
