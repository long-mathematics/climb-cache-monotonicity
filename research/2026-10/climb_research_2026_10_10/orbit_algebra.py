"""Independent cache radial certificates audit using partial matchings of injective monomials.
No power sums, set partition expansion, or transport solver is used.
"""
import json
from functools import lru_cache
from collections import defaultdict,Counter
from fractions import Fraction as F
from math import factorial

def pairadd(a,b):return (a[0]+b[0],a[1]+b[1])
def scalar(a,c):return(a[0]*c,a[1]*c)
def clean(P):return {l:p for l,p in P.items() if p!=(0,0)}
def plus(P,Q,sgn=1):
 R=defaultdict(lambda:(F(0),F(0)),P)
 for l,p in Q.items():R[l]=pairadd(R[l],scalar(p,sgn))
 return clean(R)
@lru_cache(None)
def mult_orbits(a,b):
 R=Counter();m=len(b)
 def rec(i,unused,exps):
  if i==len(a):
   R[tuple(sorted(exps+[b[j] for j in unused],reverse=True))]+=1
   return
  rec(i+1,unused,exps+[a[i]])
  for j in unused:rec(i+1,tuple(k for k in unused if k!=j),exps+[a[i]+b[j]])
 rec(0,tuple(range(m)),[])
 return R

def times(P,Q):
 R=defaultdict(lambda:(F(0),F(0)))
 for a,p in P.items():
  for b,q in Q.items():
   assert p[0]*q[0]==0
   v=(p[0]*q[1]+p[1]*q[0],p[1]*q[1])
   for l,c in mult_orbits(a,b).items():R[l]=pairadd(R[l],scalar(v,c))
 return clean(R)
def D(P):
 R=defaultdict(lambda:(F(0),F(0)))
 for l,p in P.items():
  for i,r in enumerate(l):
   z=list(l)
   if r==1:
    del z[i];assert p[0]==0;v=(p[1],(1-len(l))*p[1])
   else:z[i]-=1;v=scalar(p,r)
   z=tuple(sorted(z,reverse=True));R[z]=pairadd(R[z],v)
 return clean(R)
def multfac(l):
 z=1
 for c in Counter(l).values():z*=factorial(c)
 return z

def core(C):
 delta=tuple(range(C,0,-1));Z={delta:(F(0),F(1))};A={}
 for i in range(C):
  l=list(delta);l[i]+=1;l=tuple(sorted(l,reverse=True));A=plus(A,{l:(F(0),F(1))})
 B=times(Z,{(1,):(F(0),F(1))})
 Q=plus(times(A,D(B)),times(B,D(A)),-1)
 return Q

def maj(a,b):
 if sum(a)!=sum(b):return False
 aa=list(a)+[0]*max(0,len(b)-len(a));bb=list(b)+[0]*max(0,len(a)-len(b))
 return all(sum(aa[:i])>=sum(bb[:i]) for i in range(1,len(aa)+1))

