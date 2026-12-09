"""Stable exact finite-sum diagnostics via O(C 2**C) subset DP.

Compile thermal_dp.cpp with g++ -O3 -std=c++17 -shared -fPIC -o thermal_dp_kernel.so.
No floating point result here is an inequality proof.
"""
from pathlib import Path
import ctypes
import numpy as np

_lib=ctypes.CDLL(str(Path(__file__).with_name('thermal_dp_kernel.so')))
_array=np.ctypeslib.ndpointer(dtype=np.float64,ndim=1,flags='C_CONTIGUOUS')
_lib.thermal_dp.argtypes=[ctypes.c_int,_array,ctypes.c_int,_array,_array,_array,_array]
_lib.thermal_dp.restype=ctypes.c_int

def evaluate(a,tag=0):
    a=np.ascontiguousarray(a,dtype=np.float64)
    outputs=[np.empty(len(a)) for _ in range(4)]
    error=_lib.thermal_dp(len(a),a,tag,*outputs)
    if error: raise ValueError('Capacity or tag out of supported range')
    return tuple(outputs)

if __name__=='__main__':
    import sys
    from itertools import permutations
    from scipy.special import softmax
    rng=np.random.default_rng(20261010)
    for n in range(2,8):
        r=np.array(list(permutations(range(1,n+1))),dtype=float)
        err=0
        for trial in range(12):
            a=rng.normal(size=n)*rng.choice([.03,.3,3,30])
            tag=trial%n
            g,h,q,entropy=evaluate(a,tag)
            energies=r@a
            p=softmax(energies)
            mr=p@r; me=p@energies
            cen=r-mr; ecen=energies-me
            ge=mr+np.einsum('k,k,kj->j',p,ecen,cen)
            he=2*np.einsum('k,k,kj->j',p,cen[:,tag],cen)
            he+=np.einsum('k,k,k,kj->j',p,ecen,cen[:,tag],cen)
            err=max(err,np.max(np.abs(ge-g)),np.max(np.abs(he-h)))
            assert np.max(np.abs(ge-g))<1e-7
            assert np.max(np.abs(he-h))<1e-7
            assert abs(sum(g)-n*(n+1)/2)<1e-7
            assert np.max(np.abs(g+evaluate(-a,tag)[0]-(n+1)))<1e-7
        print(n,'enumeration, Hessian, sum, reflection maximum error',err,flush=True)
    print('Cross-checks passed.',flush=True)
