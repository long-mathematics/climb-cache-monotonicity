import numpy as np
from itertools import permutations
from scipy.special import softmax
rng=np.random.default_rng(75321)
for n in range(3,8):
 perm=np.array(list(permutations(range(n))))
 best=0
 for t in range(6000):
  b=np.sort(rng.exponential(1,n))*10**rng.uniform(-2,1)
  d=rng.exponential(1,n-1)*10**rng.uniform(-2,1)
  s=np.r_[0,np.cumsum(d)];v=b[perm];e=v@s;p=softmax(e)
  T=np.cumsum(v[:,::-1],axis=1)[:,:-1]
  TC=T-p@T; cv=(TC.T*p)@TC
  mc=(d[::-1]@cv).min()
  if mc<best:best=mc
  if mc< -1e-7:
   print('counter',n,b,d,d[::-1]@cv,flush=True);break
 else:print('no counter',n,best,flush=True)
