"""Probe original-q conditional Renyi covariance for 0<alpha<1.

This script uses a private copy of the existing independently validated group
kernel, with the sole addition of returning the already computed log marginal.
"""
from pathlib import Path
import ctypes
import json
import subprocess
import time
import numpy as np

ROOT = Path(__file__).resolve().parent
src = (ROOT.parent / 'entropy_min_work/group_entropy.cpp').read_text()
src = src.replace('double *rank_pmf,double *conditional_entropy)',
                  'double *rank_pmf,double *conditional_entropy,double *rank_logpmf)')
src = src.replace('rank_pmf[r]=double(std::exp(result[r].z-all.z));',
                  'rank_pmf[r]=double(std::exp(result[r].z-all.z));\n'
                  '        rank_logpmf[r]=double(result[r].z-all.z);')
(ROOT / 'renyi_group_kernel.cpp').write_text(src)
subprocess.run(['g++','-O3','-shared','-std=c++17','-fPIC',
                str(ROOT / 'renyi_group_kernel.cpp'),'-o',
                str(ROOT / 'renyi_group_kernel.so')],check=True)
lib=ctypes.CDLL(str(ROOT/'renyi_group_kernel.so'))
_int=np.ctypeslib.ndpointer(dtype=np.int32,ndim=1,flags='C_CONTIGUOUS')
_double=np.ctypeslib.ndpointer(dtype=np.float64,ndim=1,flags='C_CONTIGUOUS')
lib.group_entropy.argtypes=[ctypes.c_int,_int,_double,_double,_double,_double]
lib.group_entropy.restype=ctypes.c_int
def evaluate(counts,a):
    counts=np.ascontiguousarray(counts,dtype=np.int32)
    a=np.ascontiguousarray(a,dtype=np.float64)
    n=int(sum(counts))+1
    q=np.empty(n);h=np.empty(n);lq=np.empty(n)
    code=lib.group_entropy(len(a),counts,a,q,h,lq)
    if code:raise ValueError(code)
    return q,h,lq

def covariance(q,h):
    r=np.arange(1,len(q)+1)
    return float(np.dot(q*(r-q@r),h-h[0]))

def run(total=30000):
    rng=np.random.default_rng(603918)
    worst=[]
    maxima={str(alpha):[-1.,None] for alpha in (.01,.1,.25,.5,.75,.9,.99)}
    started=time.time()
    for rep in range(total):
        groups=int(rng.integers(2,5))
        n=int(rng.integers(groups,61))
        cuts=np.sort(rng.choice(np.arange(1,n),groups-1,replace=False))
        counts=np.diff(np.r_[0,cuts,n]).astype(np.int32)
        a=np.sort(rng.uniform(0,1,groups))
        a-=a[0]
        a*=10**rng.uniform(-2,1.3)/a[-1]
        if rep%3:a+=10**rng.uniform(-3,.4)*rng.random()
        q,h,lq=evaluate(counts,a)
        alpha=float(rng.choice([.01,.1,.25,.5,.75,.9,.99]))
        _,_,lqa=evaluate(counts,alpha*a)
        ha=(lqa-alpha*lq)/(1-alpha)
        cov=covariance(q,ha)
        if cov>maxima[str(alpha)][0]:
            record=dict(counts=counts.tolist(),a=a.tolist(),alpha=alpha,
                        covariance=cov,shannon_covariance=covariance(q,h))
            maxima[str(alpha)]=[cov,record]
        if cov>1e-11:
            worst.append(record)
            print('POSITIVE',json.dumps(record),flush=True)
            if len(worst)>=10:break
        if (rep+1)%5000==0:
            print(rep+1,'cases',time.time()-started,'seconds',flush=True)
    result=dict(seed=603918,count=rep+1,maxima=maxima,positive=worst,
                seconds=time.time()-started)
    (ROOT/'renyi_subunit_results.json').write_text(json.dumps(result,indent=2))
    print(json.dumps(result,indent=2),flush=True)

if __name__=='__main__':run()
