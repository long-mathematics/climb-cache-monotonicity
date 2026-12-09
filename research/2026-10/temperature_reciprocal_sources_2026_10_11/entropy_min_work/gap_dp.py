from pathlib import Path
import ctypes
import numpy as np
_lib=ctypes.CDLL(str(Path(__file__).with_name('gap_dp_kernel.so')))
_arr=np.ctypeslib.ndpointer(dtype=np.float64,ndim=1,flags='C_CONTIGUOUS')
_lib.gap_dp.argtypes=[ctypes.c_int,_arr,_arr,_arr,_arr,_arr]
def evaluate(b,s):
 b=np.ascontiguousarray(b,dtype=np.float64);s=np.ascontiguousarray(s,dtype=np.float64)
 n=len(b);out=np.empty(n-1);loss=np.empty(n-1);e=np.empty(2)
 assert _lib.gap_dp(n,b,s,out,loss,e)==0
 return out,loss,e
if __name__=='__main__':
 from itertools import permutations
 from scipy.special import softmax
 rng=np.random.default_rng(783)
 for n in range(3,8):
  pm=np.array(list(permutations(range(n))))
  err=0
  for t in range(30):
   b=np.sort(rng.normal(size=n));s=np.sort(rng.normal(size=n))*2
   v=b[pm];ee=v@s;p=softmax(ee);T=np.cumsum(v[:,::-1],axis=1)[:,:-1][:,::-1];ec=ee-p@ee;tc=T-p@T
   cv=p@(ec[:,None]*tc)
   dp=evaluate(b,s);err=max(err,max(abs(dp[0]-cv)))
  print(n,err)
