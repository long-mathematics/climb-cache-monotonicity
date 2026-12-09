from pathlib import Path
import ctypes
import math
import numpy as np

_lib=ctypes.CDLL(str(Path(__file__).with_name('group_entropy_kernel.so')))
_int=np.ctypeslib.ndpointer(dtype=np.int32,ndim=1,flags='C_CONTIGUOUS')
_double=np.ctypeslib.ndpointer(dtype=np.float64,ndim=1,flags='C_CONTIGUOUS')
_lib.group_entropy.argtypes=[ctypes.c_int,_int,_double,_double,_double]
_lib.group_entropy.restype=ctypes.c_int

def evaluate(counts, a, label_entropy=False):
    counts=np.ascontiguousarray(counts,dtype=np.int32)
    a=np.ascontiguousarray(a,dtype=np.float64)
    if len(a)!=len(counts):raise ValueError('Length mismatch')
    n=int(sum(counts))+1
    q=np.empty(n);h=np.empty(n)
    code=_lib.group_entropy(len(a),counts,a,q,h)
    if code:raise ValueError(f'Group DP rejected parameters: {code}')
    if label_entropy: h+=sum(math.lgamma(int(c)+1) for c in counts)
    return q,h

def covariance(q,h):
    r=np.arange(1,len(q)+1)
    return np.dot(q*(r-q@r),h-h[0])

if __name__=='__main__':
    import sys
    sys.path.insert(0,str(Path(__file__).resolve().parents[1] / 'thermal_half_unit_work'))
    from thermal_dp import evaluate as full
    rng=np.random.default_rng(52341)
    max_error=0
    for counts in [(2,3),(3,3),(1,2,2),(2,3,4),(2,2,2,2)]:
        for _ in range(30):
            a=np.sort(rng.uniform(0,6,len(counts)))
            a[0]=rng.choice([0,a[0]])
            q,h=evaluate(counts,a,label_entropy=True)
            qq,hh=full(np.r_[0,np.repeat(a,counts)])[2:]
            max_error=max(max_error,np.max(abs(q-qq)),np.max(abs(h-hh)))
    assert max_error<1e-9
    print('150 independent full subset-DP comparisons passed; maximum error',max_error)
