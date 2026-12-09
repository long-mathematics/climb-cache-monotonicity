"""Check truncated-mean temperature/escort comparisons numerically."""
from pathlib import Path
import sys, json, time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'entropy_min_work'))
from group_entropy import evaluate

def diagnostics(counts,a,alpha):
    q,h=evaluate(counts,a)
    # Cov(min(R,k),H) for all k, with constants removed first.
    hh=h-h[0]
    weights=q*(hh-q@hh)
    cv=np.cumsum(np.cumsum(weights[::-1])[::-1][1:])
    qg=(q/q.max())**alpha;qg/=qg.sum()
    wg=qg*(hh-qg@hh)
    cvg=np.cumsum(np.cumsum(wg[::-1])[::-1][1:])
    qa,_=evaluate(counts,np.asarray(a)*alpha)
    qe=(q/q.max())**alpha;qe/=qe.sum()
    diff=qa-qe
    dmean=np.cumsum(np.cumsum(diff[::-1])[::-1][1:])
    k=int(np.argmax(cv))+2;j=int(np.argmin(dmean))+2
    return dict(counts=list(map(int,counts)),a=list(map(float,a)),alpha=float(alpha),
       entropy_violation=float(max(cv)),entropy_k=k, finite_violation=float(min(dmean)),finite_k=j,
       escort_entropy_violation=float(max(cvg)),escort_entropy_k=int(np.argmax(cvg))+2,
       entropy_covariances=cv.tolist(),escort_entropy_covariances=cvg.tolist(),finite_differences=dmean.tolist(),endpoint=float(max(h[1:-1]-h[0])))

if __name__=='__main__':
    rng=np.random.default_rng(19872346)
    start=time.monotonic();best_entropy=None;best_finite=None;best_escort_entropy=None
    trials=7000
    for it in range(trials):
        groups=int(rng.choice([2,3,4]))
        limit=[0,0,40,20,8][groups]
        counts=rng.integers(1,limit+1,groups)
        if it%5==0:counts[0]=int(rng.integers(1,100))
        a=np.r_[0,np.cumsum(np.exp(rng.uniform(-4,3,groups-1))) ]
        a*=10**rng.uniform(-2,1.5)/a[-1]
        if rng.random()<.3:a+=10**rng.uniform(-3,1)
        alpha=1+10**rng.uniform(-2,1.5)
        row=diagnostics(counts,a,alpha)
        if best_entropy is None or row['entropy_violation']>best_entropy['entropy_violation']:best_entropy=row
        if best_finite is None or row['finite_violation']<best_finite['finite_violation']:best_finite=row
        if best_escort_entropy is None or row['escort_entropy_violation']>best_escort_entropy['escort_entropy_violation']:best_escort_entropy=row
        if row['entropy_violation']>1e-9 or row['finite_violation']< -1e-9 or row['escort_entropy_violation']>1e-9:
            print('CANDIDATE',json.dumps(row),flush=True)
            break
        if (it+1)%1000==0:print('PROGRESS',it+1,time.monotonic()-start,flush=True)
    out=dict(trials=it+1,elapsed=time.monotonic()-start,best_entropy=best_entropy,best_finite=best_finite,best_escort_entropy=best_escort_entropy)
    Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2))
    print('RESULT',json.dumps(out),flush=True)
