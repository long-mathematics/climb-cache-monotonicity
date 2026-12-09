"""Independent, standard-library integer certificate of the half-unit bound.

Proves the finite polynomial reduction documented in the accompanying note
for every real log-weight profile at capacities 1 through 5. The stronger
polynomial reduction fails at capacity 7; no all-capacity claim is made.

All coefficients and every operation in this verifier use Python integers.
This implementation builds a sparse polynomial with explicit permutation
pairs, then applies an addition-only Taylor shift along each variable.
It does not use the NumPy implementation used to discover the certificate.

Run: python3 verify_half_unit.py --max-c 5
"""
from collections import defaultdict
from itertools import permutations
from math import factorial, prod
import argparse
import json
import time


def polynomial(c, tag):
    rows=list(permutations(range(1,c+1)))
    heights={r:tuple(sum(r[k:])-(c-k)*(c-k+1)//2 for k in range(1,c))
             for r in rows}
    coefficients=defaultdict(int)
    for r in rows:
        tr=heights[r]
        for s in rows:
            ts=heights[s]
            exponent=tuple(2*(u+v) for u,v in zip(tr,ts))
            coefficients[exponent]+=r[tag]+s[tag]-1
            for k in range(c-1):
                signed=(r[tag]-s[tag])*(tr[k]-ts[k])
                if signed<0:
                    left=list(exponent);right=list(exponent)
                    left[k]+=1;right[k]-=1
                    assert right[k]>=0
                    coefficients[tuple(left)]+=signed
                    coefficients[tuple(right)]-=signed
    return dict(coefficients)


def shifted_coefficients(c, tag):
    shape=tuple(4*k*(c-k)+1 for k in range(1,c))
    strides=tuple(prod(shape[k+1:]) for k in range(c-1))
    size=prod(shape)
    coefficients=[0]*size
    for exponent,coefficient in polynomial(c,tag).items():
        assert all(0<=v<n for v,n in zip(exponent,shape))
        index=sum(v*s for v,s in zip(exponent,strides))
        coefficients[index]+=coefficient
    # Horner's addition-only shift: replace each y by u+1 exactly.
    for n,stride in zip(shape,strides):
        block=n*stride
        for base in range(0,size,block):
            for offset in range(stride):
                line=[coefficients[base+offset+j*stride] for j in range(n)]
                for lower in range(n-1,0,-1):
                    for j in range(lower-1,n-1):
                        line[j]+=line[j+1]
                for j,value in enumerate(line):
                    coefficients[base+offset+j*stride]=value
    assert coefficients[0]==c*factorial(c)**2
    assert coefficients[-1]==2*tag+1
    assert all(type(value) is int for value in coefficients)
    return coefficients


def verify(c):
    tags=[]
    for tag in range(c):
        coefficients=shifted_coefficients(c,tag)
        lower=min(coefficients);upper=max(coefficients)
        assert lower>0,(c,tag,lower)
        tags.append({'tag':tag+1,'count':len(coefficients),
                     'minimum':lower,'maximum':upper})
    return {'C':c,'total_coefficients':sum(t['count'] for t in tags),
            'minimum':min(t['minimum'] for t in tags),
            'maximum':max(t['maximum'] for t in tags),'tags':tags}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--max-c',type=int,default=5)
    parser.add_argument('--output')
    args=parser.parse_args()
    if not 1<=args.max_c<=5:
        raise ValueError('This verifier certifies only capacities 1 through 5.')
    results=[]
    for c in range(1,args.max_c+1):
        start=time.monotonic();result=verify(c)
        result['elapsed_seconds']=round(time.monotonic()-start,3)
        results.append(result)
        print(json.dumps(result),flush=True)
    if args.output:
        from pathlib import Path
        Path(args.output).write_text(json.dumps(results,indent=2)+'\n')


if __name__=='__main__':main()
