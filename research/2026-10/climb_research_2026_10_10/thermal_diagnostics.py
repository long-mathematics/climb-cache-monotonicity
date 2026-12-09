"""Reproducible diagnostics for the finite-cache CLIMB thermal rank inequality.

This is numerical evidence, NOT a proof of the universal inequality.
Proved special case: tagged log-weight -d and all other log-weights zero.
The exact local score there is > 1/2 for d>0, by the h-function identity
proved in climb_monotonicity_note.pdf.

Default: deterministic tied-rest minima table for C=2,...,16 and a small
seeded audit of the exact finite permutation derivative for C=2,...,7.
"""
from functools import lru_cache
from itertools import permutations
import numpy as np
from scipy.special import logsumexp
from scipy.optimize import minimize_scalar

@lru_cache(maxsize=None)
def rank_arrays(c):
    # Each row specifies the exponent, in {1,...,C}, assigned to each item.
    return np.asarray(list(permutations(range(1,c+1))),dtype=float)

def thermal_gradient(a):
    """Return G_C(a) and its full exact-enumeration floating point gradient."""
    a=np.asarray(a,dtype=float)
    c=len(a); ranks=rank_arrays(c)
    shift=float(np.max(a)); centered=a-shift
    energies=ranks@centered
    weights=np.exp(energies-logsumexp(energies))
    mean_energy=weights@energies
    mean_ranks=weights@ranks
    covariance=np.einsum('i,i,ij->j',weights,energies-mean_energy,ranks-mean_ranks)
    gradient=mean_ranks+covariance
    return float(mean_energy+shift*c*(c+1)/2),gradient

def tagged_tied_gradient(c,d):
    ranks=np.arange(1,c+1,dtype=float)
    logs=-float(d)*ranks
    q=np.exp(logs-logsumexp(logs))
    mean=float(q@ranks)
    variance=float(q@((ranks-mean)**2))
    return mean-float(d)*variance

def main():
    print('Tied-rest minima; numerical minimization of an exact one-variable formula')
    print('C   minimizing d       minimum tagged derivative')
    for c in range(2,17):
        ans=minimize_scalar(lambda d:tagged_tied_gradient(c,d),bounds=(0,12),method='bounded',options={'xatol':1e-12})
        print(f'{c:2d}  {ans.x:16.10f}  {ans.fun:20.12f}')
    rng=np.random.default_rng(20261010)
    print('\nSeeded diagnostic only: 24 profiles at each C=2,...,7')
    for c in range(2,8):
        minimum=float('inf')
        for _ in range(24):
            a=np.sort(rng.uniform(-rng.uniform(.01,12),0,c))[::-1]
            _,g=thermal_gradient(a)
            _,reverse_g=thermal_gradient(-a)
            assert abs(float(np.sum(g))-c*(c+1)/2)<1e-8
            assert np.max(np.abs(g+reverse_g-(c+1)))<1e-8
            minimum=min(minimum,float(np.min(g)))
        _,uniform_g=thermal_gradient(np.zeros(c))
        assert np.allclose(uniform_g,(c+1)/2)
        tagged=np.zeros(c);tagged[0]=-1.7
        _,g=thermal_gradient(tagged)
        assert abs(float(g[0])-tagged_tied_gradient(c,1.7))<1e-10
        print(f'C={c}: smallest observed coordinate derivative {minimum:.12f}')
    print('Diagnostics complete. No universal inequality is inferred from this scan.')

if __name__=='__main__':main()
