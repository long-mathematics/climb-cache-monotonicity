import numpy as np
from itertools import permutations
from scipy.special import softmax
from scipy.optimize import differential_evolution
from time import time
class GapProbe:
 def __init__(self,n,k):
  self.n=n;self.k=k;self.pm=np.array(list(permutations(range(n))),dtype=int)
 def calc(self,x,out=False):
  b=np.r_[0,np.cumsum(np.exp(x[:self.n-1]))];b/=b[-1]
  s=np.r_[0,np.cumsum(np.exp(x[self.n-1:]))]
  v=b[self.pm];e=v@s;e-=e.max();p=softmax(e)
  t=v[:,-self.k:].sum(axis=1)
  ec=e-p@e;tc=t-p@t
  cv=p@(ec*tc);ve=p@ec**2;vt=p@tc**2
  corr=cv/np.sqrt(max(ve*vt,1e-60))
  if out:return b,s,cv,corr,ve,vt
  if ve*vt<1e-20:return 1
  return corr
if __name__=='__main__':
 for n in range(3,7):
  for k in range(1,(n+1)//2):
   P=GapProbe(n,k)
   res=differential_evolution(P.calc,[(-6,6)]*(n-1)+[(-7,7)]*(n-1),popsize=12,maxiter=150,seed=n*13+k,tol=1e-8,polish=False,workers=1)
   print(n,k,res.fun,P.calc(res.x,True),flush=True)
