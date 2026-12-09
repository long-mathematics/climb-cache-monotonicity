import numpy as np
from gap_dp import evaluate
from time import time
rng=np.random.default_rng(2026101163)
t0=time()
for n in (3,4,6,8,10,12,14):
 best=(1e300,None)
 counts=[0,0]
 for j in range(2000 if n<14 else 500):
  b=np.r_[0,np.cumsum(np.exp(rng.uniform(-10,10,n-1)))];b/=b[-1]
  if j%3==0:s=np.r_[0,np.cumsum(np.exp(rng.uniform(-10,10,n-1)))];s*=10**rng.uniform(-1,3)/s[-1]
  elif j%3==1:s=np.arange(n,dtype=float);s[rng.integers(1,n):]+=rng.uniform(0,1);b*=10**rng.uniform(-2,3)
  else:s=np.r_[0,np.cumsum(np.exp(rng.uniform(-2,2,n-1)))];s*=10**rng.uniform(-2,3)/s[-1]
  cv,loss,ev=evaluate(b,s);rat=cv/np.maximum(loss,1e-300);rat[loss<1e-20]=1e300
  k=np.argmin(rat)
  if rat[k]<best[0]:best=(rat[k],(b,s,k,cv[k],loss[k],ev))
  if cv[k]<-1e-12 and rat[k]<-1e-8:
   print('COUNTER',n,j,best,flush=True);np.savez('entropy_min_work/gap_counter.npz',b=b,s=s,k=k);break
 else:print('no counter',n,'min ratio',best,'time',time()-t0,flush=True);continue
 break
