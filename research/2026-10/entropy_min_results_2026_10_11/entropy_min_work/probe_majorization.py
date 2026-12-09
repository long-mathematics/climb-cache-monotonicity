import numpy as np
from itertools import permutations
from scipy.special import softmax
rng=np.random.default_rng(715)
for n in range(3,7):
 pm=np.array(list(permutations(range(n))))
 for trial in range(3000):
  b=np.r_[0,np.cumsum(np.exp(rng.uniform(-5,5,n-1)))];b/=b[-1]
  s=np.r_[0,np.cumsum(np.exp(rng.uniform(-4,4,n-1)))];v=b[pm];e=v@s;p=softmax(e)
  t=np.cumsum(v[:,::-1],axis=1)[:,:-1];order=np.argsort(-e)
  part=np.cumsum(p[order,None]*(t[order]-p@t),axis=0)
  if np.min(part[:-1]) < -1e-5:
   ii,kk=np.unravel_index(np.argmin(part[:-1]),part[:-1].shape)
   print(n,b,s,'k',kk+1,'cut',ii+1,'cov',part[ii,kk],flush=True);break
 else:print('none',n,flush=True)
