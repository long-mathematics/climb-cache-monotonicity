"""Fresh exact checks of proved structural identities and a false strengthening."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations
from math import factorial,comb,prod
from functools import lru_cache
import json
from certify import context,kernels,gap,orbit_shapes,multiset_permutations


def maximal_rhs(capacity,ell):
    n=2*capacity+1;ctx=context(n);p=ctx.gens();out=ctx.constant(0)
    for r in range(1,capacity+1):
        parts=[t-1 for t in range(1,capacity+1) if t!=r for _ in range(2)]
        for i in range(ell):
            for j in range(ell,n):
                for z in range(n):
                    if z in (i,j):continue
                    V=[v for v in range(n) if v not in (i,j,z)]
                    J=ctx.constant(0)
                    for labels in permutations(V):
                        J+=prod((p[v]**b for v,b in zip(labels,parts)),start=ctx.constant(1))
                    out+=J*(r*(p[i]*p[j])**(r-1)*(p[i]-p[j])+p[z]**(r-1)*(p[i]**r-p[j]**r))
    return out


def direct_value(p,c,k):
    def value(parts):
        a=b=0
        for labels in permutations(range(len(p)),len(parts)):
            w=prod(p[i]**e for i,e in zip(labels,parts))
            a+=w;b+=w*sum(e for i,e in zip(labels,parts) if i<k)
        return a,b
    rows=list(range(1,c+1));z,ez=value(rows);g,eg=value(rows+[1])
    f=z*sum(p);ef=ez*sum(p)+z*sum(p[:k])
    return g*ef-f*eg


def main():
    linear=quadratic=maximal=0;cache={}
    for c in range(1,5):
        for m in range(c+1,2*c+2):
            qs=kernels(c,m);cache[c,m]=qs
            h=2*c+1-m;d=c*(c+1)//2+1;D=2*d-m
            kap=factorial(m-2)*comb(c,h)*factorial(c+1)//factorial(c+1-h)*c*(c+1)
            tau=c+Fraction(h*d,c*(c+1))
            for ell,q in enumerate(qs,1):
                gd=gap(q,m).to_dict();L=lambda j:m*min(ell,j)-ell*j
                assert gd.get((0,)*(m-1)+(D,),0)==0
                for j in range(1,m):
                    e=[0]*m;e[j-1]=1;e[-1]=D-1
                    assert gd.get(tuple(e),0)==kap*L(j);linear+=1
                if c>=2:
                    for a in range(1,m):
                        for b in range(a,m):
                            e=[0]*m;e[a-1]+=1;e[b-1]+=1;e[-1]=D-2
                            formula=kap*((tau-1)*L(a)+(D-tau)*Fraction((b-2)*L(a)+a*L(b),m-2))/(1+(a==b))
                            assert int(gd.get(tuple(e),0))==formula,(c,m,ell,a,b,str(gd.get(tuple(e),0)),str(formula));quadratic+=1
                if m==2*c+1:
                    assert q==maximal_rhs(c,ell);maximal+=1
    lifts=[]
    for c,n,k in [(1,6,2),(2,6,3),(2,7,5),(3,7,2),(3,8,4),(3,9,7)]:
        p=list(range(n,0,-1));lifted=0
        for m in range(c+1,min(n,2*c+1)+1):
            for U in combinations(range(n),m):
                ell=sum(i<k for i in U)
                if ell in (0,m):continue
                q=cache[c,m][ell-1];pu=[p[i] for i in U]
                lifted+=prod(pu)*int(q(*pu))
        value=direct_value(p,c,k);assert value==lifted
        lifts.append({'C':c,'N':n,'split':k,'R':str(value)})
    # Negative individual-shape contribution, positive full kernel.
    ctx=context(6);shape=(4,3,1,0,0,0);scores=orbit_shapes(3,6)[shape]
    single=ctx.from_dict({e:scores.get(e[0],0) for e in multiset_permutations(shape) if scores.get(e[0],0)})
    e=(4,3,1,0,0,0)
    negative=int(gap(single,6).to_dict()[e]);total=int(gap(cache[3,6][0],6).to_dict()[e])
    assert (negative,total)==(-6,234)
    return {'linear_coefficients_checked':linear,'quadratic_coefficients_checked':quadratic,
            'maximal_support_identities':maximal,'lifting_checks':lifts,
            'shape_counterexample':{'capacity':3,'support':6,'split':1,'shape':shape,
                                   'gap_monomial':e,'shape_coefficient':negative,'full_coefficient':total}}


if __name__=='__main__':print(json.dumps(main(),indent=2))
