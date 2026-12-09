import numpy as np
from itertools import permutations
from scipy.special import logsumexp
from scipy.optimize import differential_evolution
class Probe:
 def __init__(self,c):
  self.c=c
  pp=np.array(list(permutations(range(1,c))),dtype=float)
  self.ranks=np.array([np.where(pp>=r,pp+1,pp) for r in range(1,c+1)])
 def calc(self,b,beta):
  e=self.ranks@np.array(b); e-=e.max(axis=1,keepdims=True)
  z=logsumexp(e,axis=1)
  em=self.ranks@np.array(b)
  z1=logsumexp(em,axis=1);q=np.exp(z1-logsumexp(z1))
  p=np.exp(beta*e-logsumexp(beta*e,axis=1,keepdims=True));m=(p*e).sum(axis=1);v=(p*(e-m[:,None])**2).sum(axis=1)
  r=np.arange(1,self.c+1);cov=(q*(r-q@r))@v
  h=-np.sum(p*np.where(p>0,np.log(np.maximum(p,1e-300)),0),axis=1)
  return cov,q,h,v
if __name__=='__main__':
 rng=np.random.default_rng(2310)
 for c in range(3,8):
  P=Probe(c); best=(0,None)
  for t in range(400):
   b=np.sort(rng.exponential(1,c-1)*10**rng.uniform(-1,1));b-=b[0];beta=rng.uniform()
   cv,q,h,v=P.calc(b,beta)
   if cv<best[0]:best=(cv,(b,beta,q,h,v))
   if cv < -1e-7:break
  print(c,best,flush=True)
