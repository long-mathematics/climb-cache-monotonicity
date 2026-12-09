"""Exact moment checks and independent high-precision finite differences.

The test profiles are integer multiples of log 2, with mean log 2.
Thus the p=0 marginal and the derivative divided by (log 2)^2 are
rational.  Conditional energy histograms are enumerated directly, with
no use of the dynamic-programming implementations from the earlier work.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import permutations
from pathlib import Path
import json
import math
import mpmath as mp

def cov(q, f, g):
    mf=sum(x*y for x,y in zip(q,f))
    mg=sum(x*y for x,y in zip(q,g))
    return sum(x*(y-mf)*(z-mg) for x,y,z in zip(q,f,g))

def main():
    profiles=[(0,2),(0,1,2),(0,0,2,2),(0,0,1,2,2),
              (0,0,1,1,2,2)]
    mp.mp.dps=100
    log2=mp.log(2)
    h=mp.mpf('1e-18')
    records=[]
    for b in profiles:
        n=len(b);C=n+1
        assert sum(b)==n
        B2=sum(F(x-1)**2 for x in b)
        S=F(C*(C*C-1),12)
        M=F(C+1,2)
        hist=[];variances=[]
        for r in range(1,C+1):
            slots=tuple(s for s in range(1,C+1) if s!=r)
            values=Counter(sum(x*y for x,y in zip(b,p))
                           for p in permutations(slots))
            hist.append(values)
            mean=F(sum(e*w for e,w in values.items()),math.factorial(n))
            var=sum(w*(F(e)-mean)**2 for e,w in values.items())/math.factorial(n)
            formula=B2/F(n-1)*(S-F(C,n)*(F(r)-M)**2)
            assert var==formula,(b,r,var,formula)
            variances.append(var)
        weights=[F(1,2**r) for r in range(1,C+1)]
        q=[w/sum(weights) for w in weights]
        def nu(p):
            if p==0:return [mp.mpf(w.numerator)/w.denominator for w in q]
            logs=[]
            for d in hist:
                zz=sum(w*mp.exp(p*log2*e) for e,w in d.items())
                logs.append((mp.log(zz)-mp.log(math.factorial(n)))/p)
            shift=max(logs)
            ww=[mp.exp(x-shift) for x in logs]
            return [x/sum(ww) for x in ww]
        qp=nu(h);qm=nu(-h)
        for k in range(2,C+1):
            f=[min(r,k) for r in range(1,C+1)]
            exact=cov(q,f,variances)/2
            z2=[(F(r)-M)**2 for r in range(1,C+1)]
            claimed=-F(C,2*n*(n-1))*B2*cov(q,f,z2)
            assert exact==claimed and exact>0
            numerical=sum(v*(x-y) for v,x,y in zip(f,qp,qm))/(2*h)
            target=mp.mpf(exact.numerator)/exact.denominator*log2**2
            error=abs((numerical-target)/target)
            assert error<mp.mpf('1e-32'),(b,k,error)
            records.append(dict(profile=b,capacity=C,truncation=k,
                                derivative_over_log2_squared=str(exact),
                                relative_finite_difference_error=mp.nstr(error,15)))
    result=dict(moment_rank_cases=sum(len(b)+1 for b in profiles),
                derivative_cases=len(records),precision_digits=100,
                central_difference_step='1e-18',records=records)
    out=Path(__file__).with_name('power_mean_boundary_checks.json')
    out.write_text(json.dumps(result,indent=2))
    print(f'{result["moment_rank_cases"]} exact uniform moment checks passed.')
    print(f'{len(records)} exact derivative checks and independent 100-digit differences passed.')

if __name__=='__main__':main()
