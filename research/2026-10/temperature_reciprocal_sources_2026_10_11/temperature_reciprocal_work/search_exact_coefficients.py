"""Exact permutation-moment checks for the proposed escort covariance cone."""
from fractions import Fraction as F
from itertools import permutations
from math import factorial
import random,json
from pathlib import Path

def check(b,gamma):
    C=len(b)+1;n=C-1
    moments=[]
    for r in range(1,C+1):
        ranks=[s for s in range(1,C+1) if s!=r]
        energies=[sum(x*s for x,s in zip(b,p)) for p in permutations(ranks)]
        moments.append([F(sum(e**k for e in energies),factorial(n)) for k in range(1,4)])
    av=sum(row[0] for row in moments)/C
    q1=[gamma*(row[0]-av)/C for row in moments]
    h2=[-(e2-e1**2)/2 for e1,e2,e3 in moments]
    h3=[-(e3-3*e1*e2+2*e1**3)/3 for e1,e2,e3 in moments]
    mid=F(C+1,2);m1=sum((r+1)*v for r,v in enumerate(q1))
    coefficient=sum((r+1-mid)*v for r,v in enumerate(h3))/C
    coefficient+=sum(q*(r+1-mid)*h for r,(q,h) in enumerate(zip(q1,h2)))
    coefficient-=m1*sum(h2)/C
    mu=F(sum(b),n);B2=sum((x-mu)**2 for x in b);B3=sum((x-mu)**3 for x in b)
    formula=-F(C*(C+1),360)*(gamma*(C+2)*mu*B2+(C+1)*B3)
    assert coefficient==formula,(b,gamma,coefficient,formula)
    for k in range(2,C):
        f=[min(r,k) for r in range(1,C+1)];mf=F(sum(f),C)
        second=sum((fr-mf)*h for fr,h in zip(f,h2))/C
        predicted=-F(k*(k-1)*(C-k)*(C+1-k),24*(C-1)*(C-2))*B2
        assert second==predicted,(b,k,second,predicted)
    return coefficient

if __name__=='__main__':
    rng=random.Random(6238475);trials=0
    for C in [3,4,5,6]:
        for _ in range(35):
            b=tuple(rng.randrange(12) for j in range(C-1))
            for gamma in [F(1,2),F(1),F(3,2),F(3)]:
                check(b,gamma);trials+=1
    bad=check((0,1,1,1),F(1,2));assert bad==F(3,128)
    ratio=F(324**2,336*276)/F(26**2,28*22)**2
    assert ratio==F(617463,656903)<1
    assert 169**1001>77**1001*2**1132
    out=dict(exact_moment_profiles=trials,
        half_escort_c5_coefficient=str(bad),
        finite_curvature_ratio=str(ratio),
        infinitesimal_curvature_integer_certificate=True)
    Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2))
    print(json.dumps(out,indent=2))
