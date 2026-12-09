"""Numerical diagnostics for temperature-sensitive deleted-rank comparisons.

Nothing in this file is presented as a universal inequality proof.
"""
from pathlib import Path
import sys, json, time, importlib.util
import numpy as np
from scipy.optimize import differential_evolution

ROOT = Path(__file__).resolve().parents[1]
_spec=importlib.util.spec_from_file_location('gap_diagnostics', ROOT / 'entropy_min_work' / 'gap_dp.py')
_module=importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_module)
evaluate=_module.evaluate


def score(z, n, hole, general=False):
    b = np.r_[0., np.cumsum(np.exp(z[:n-1]))]
    b /= b[-1]
    b *= np.exp(z[n-1])
    if general:
        s = np.r_[0., np.cumsum(np.exp(z[n:]))]
        s *= (n-1) / s[-1]
    else:
        s = np.arange(n, dtype=float)
        s[hole:] += z[n]
    cov, losses, moments = evaluate(b, s)
    value = float(cov[hole-1])
    return value, dict(n=n, hole=hole, b=b.tolist(), s=s.tolist(), covariances=cov.tolist(), value=value)


if __name__ == '__main__':
    rng = np.random.default_rng(923623)
    records=[]; best=None; start=time.monotonic()
    for n in [3,4,5,6,7,8,10,12]:
        for hole in sorted(set([1, n//2, n-1])):
            bounds=[(-4,4)]*(n-1)+[(-3,2.5)]+[(0,1)]
            def obj(z): return score(z,n,hole)[0]
            ans=differential_evolution(obj,bounds,popsize=8,maxiter=55,tol=1e-7,polish=True,seed=int(rng.integers(1,2**31)))
            val, info=score(ans.x,n,hole)
            info.update(evaluations=int(ans.nfev))
            records.append(info)
            if best is None or val<best['value']:best=info
            print(json.dumps(info),flush=True)
    out=dict(kind='one rank gap opened between 0 and 1', elapsed=time.monotonic()-start, records=records, best=best)
    (Path(__file__).with_suffix('.json')).write_text(json.dumps(out,indent=2))
    print('BEST',json.dumps(best),flush=True)
