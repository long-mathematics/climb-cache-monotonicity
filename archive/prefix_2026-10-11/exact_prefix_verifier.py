"""Direct labeled-injection checks of the prefix numerator and gap evaluation."""
from fractions import Fraction
from itertools import permutations
from pathlib import Path
import json,math
from prefix_gap_audit import original_prefixes
from gap_polynomial_engine import gap_transform

ROOT=Path(__file__).resolve().parent


def enumerate_I_and_prefixes(p,b):
    N=len(p);I=0;L=[0]*(N-1)
    for chosen in permutations(range(N),len(b)):
        weight=math.prod(p[i]**a for i,a in zip(chosen,b))
        I+=weight
        for h in range(1,N):
            L[h-1]+=weight*sum(a for i,a in zip(chosen,b) if i<h)
    return I,L


def evaluate_polynomial(poly,x):
    return sum(coefficient*math.prod(y**a for y,a in zip(x,exponent))
               for exponent,coefficient in poly.items())


if __name__=='__main__':
    rows=[]
    for N,b in [(3,(1,)),(4,(1,2,3)),(6,(1,2,3,4))]:
        p=tuple(range(N,0,-1));gap=(1,)*N
        I,LI=enumerate_I_and_prefixes(p,b)
        G,LG=enumerate_I_and_prefixes(p,b+(1,))
        F=I*sum(p)
        originals,_,_=original_prefixes(N,b,1)
        for h,original in enumerate(originals,1):
            LF=LI[h-1]*sum(p)+I*sum(p[:h])
            numerator=G*LF-F*LG[h-1]
            assert numerator==evaluate_polynomial(original,p)
            assert numerator==evaluate_polynomial(gap_transform(original),gap)
            assert numerator>0
            rows.append(dict(N=N,b=list(b),p=list(p),h=h,
                             exact_numerator=numerator,
                             prefix_log_derivative=str(Fraction(numerator,F*F))))
    (ROOT/'exact_prefix_verifier_results.json').write_text(json.dumps(dict(
        provenance='Direct labeled-slot injection enumeration, independently compared with original and gap polynomial evaluations.',
        records=rows),indent=2)+'\n')
    print(f'{len(rows)} exact prefix derivatives checked, including every h for N6,C4.')
