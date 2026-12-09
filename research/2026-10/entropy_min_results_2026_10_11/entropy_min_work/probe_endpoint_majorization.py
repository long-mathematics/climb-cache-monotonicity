import numpy as np
from itertools import permutations
from scipy.special import softmax
rng=np.random.default_rng(7145)
for n in range(3,8):
 pm=np.array(list(permutations(range(n))))
 for trial in range(8000):
  b=np.r_[0,np.cumsum(np.exp(rng.uniform(-6,6,n-1)))];b*=10**rng.uniform(-2,2)/b[-1]
  k=rng.integers(1,n);s=np.arange(n,dtype=float);s[k:]+=1
  v=b[pm];e=v@s;p=softmax(e);t=v[:,k:].sum(axis=1);order=np.argsort(-e)
  base=softmax(v@np.arange(n,dtype=float));part=np.cumsum(np.sort(p)[::-1]-np.sort(base)[::-1])
  if np.min(part[:-1]) < -1e-8:
   ii=np.argmin(part[:-1]);print(n,b,s,'cut',k,'top',ii+1,'cov',part[ii],flush=True);break
 else:print('none',n,flush=True)
