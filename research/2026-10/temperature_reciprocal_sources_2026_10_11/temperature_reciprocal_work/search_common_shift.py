"""Test common-competitor-shift coefficient criteria."""
from pathlib import Path
import sys, json, math
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'entropy_min_work'))
from group_entropy import evaluate

def diagnose(counts,a,gamma=1):
    q,h=evaluate(counts,a)
    q=(q/q.max())**gamma;q/=q.sum()
    d=h[0]-h;d[0]=d[-1]=0
    C=len(q)
    c=np.zeros(2*C-3)
    for r in range(1,C+1):
        for s in range(r+1,C+1):
            c[r+s-3]+=(s-r)*q[r-1]*q[s-1]*(d[s-1]-d[r-1])
    scale=max(abs(c))
    if scale==0:scale=1
    ps=np.cumsum(c)
    # After factoring x^3, (1+y)^(2C-4)P(1/(1+y)) has these coefficients.
    B=np.array([sum(c[j]*math.comb(len(c)-1-j,ell) for j in range(len(c)-ell)) for ell in range(len(c))])
    return dict(counts=list(map(int,counts)),a=list(map(float,a)),gamma=float(gamma),
                coefficients=c.tolist(),prefix_sums=ps.tolist(),bernstein_coefficients=B.tolist(),
                prefix_score=float(min(ps)/scale),prefix_index=int(np.argmin(ps))+3,
                bernstein_score=float(min(B)/scale),bernstein_index=int(np.argmin(B)))

if __name__=='__main__':
    rng=np.random.default_rng(85231)
    records=[];best_prefix=None;best_B=None
    examples=[([2,2,2],[0,3,6],1)]
    for it in range(1500):
        groups=int(rng.integers(2,6))
        counts=rng.integers(1,4,groups)
        a=np.r_[0,np.cumsum(np.exp(rng.uniform(-4,3,groups-1)))]
        a*=10**rng.uniform(-1.6,1.2)/a[-1]
        gamma=1 if it%2==0 else 10**rng.uniform(0,1)
        examples.append((counts,a,gamma))
    for counts,a,gamma in examples:
        row=diagnose(counts,a,gamma)
        if best_prefix is None or row['prefix_score']<best_prefix['prefix_score']:best_prefix=row
        if best_B is None or row['bernstein_score']<best_B['bernstein_score']:best_B=row
        if row['prefix_score']< -1e-8 or row['bernstein_score']< -1e-8:
            records.append(row);print('CANDIDATE',json.dumps(row),flush=True)
            if len(records)>=3:break
    out=dict(trials=len(examples),records=records,best_prefix=best_prefix,best_B=best_B)
    Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2))
    print('FINAL',json.dumps(out),flush=True)
