"""Adversarial floating-point searches, never claimed as proofs."""
import argparse,json,time
import numpy as np
from scipy.optimize import differential_evolution
from group_entropy import evaluate,covariance

def values(counts,a,beta=None):
    q,h=evaluate(counts,a)
    r=np.arange(1,len(q)+1)
    cov=covariance(q,h)
    delta=h[0]-h
    normalization=np.dot(q,abs(delta))
    score=cov/max(normalization,1e-9)
    info=dict(counts=list(map(int,counts)),a=list(map(float,a)),cov=float(cov),score=float(score),
              mean=float(q@r),denom=float(normalization),endpoint_excess=float(max(h-h[0])))
    if beta is not None:
        qb,hb=evaluate(counts,np.array(a)*beta)
        escort=(q/q.max())**beta
        escort/=escort.sum()
        diff=float((qb-escort)@r)
        info.update(beta=float(beta),escort_difference=diff)
    return info

def random_search(trials=12000):
    rng=np.random.default_rng(8102026)
    best_cov=None;best_score=None;best_escort=None;best_endpoint=None
    start=time.monotonic()
    for it in range(trials):
        k=int(rng.choice([2,3,4]))
        maxcount=30 if k==2 else (15 if k==3 else 7)
        counts=rng.integers(1,maxcount+1,k)
        if it%4==0:counts[0]=rng.integers(3,40)
        n=counts.sum()+1
        gaps=np.exp(rng.uniform(-4,2,k-1))
        a=np.r_[0,np.cumsum(gaps)]
        a*=10**rng.uniform(-1.5,1.2)/max(a)
        if rng.random()<.35:a+=10**rng.uniform(-3,.5)
        beta=1+10**rng.uniform(-1.5,1.5)
        info=values(counts,a,beta)
        if best_cov is None or info['cov']>best_cov['cov']:best_cov=info
        if info['denom']>1e-8 and info['mean']>2 and (best_score is None or info['score']>best_score['score']):best_score=info
        if best_escort is None or info['escort_difference']<best_escort['escort_difference']:best_escort=info
        if best_endpoint is None or info['endpoint_excess']>best_endpoint['endpoint_excess']:best_endpoint=info
        if info['cov']>1e-9 or info['escort_difference']< -1e-9 or info['endpoint_excess']>1e-9:
            print('CANDIDATE',json.dumps(info),flush=True)
        if (it+1)%2000==0:
            print('PROGRESS',it+1,'seconds',time.monotonic()-start,
                  'best_score',json.dumps(best_score),'best_escort',json.dumps(best_escort),flush=True)
    out=dict(trials=trials,elapsed=time.monotonic()-start,best_cov=best_cov,best_score=best_score,
             best_escort=best_escort,best_endpoint=best_endpoint)
    print('FINAL',json.dumps(out),flush=True)
    return out

def optimize():
    all_results=[]
    for counts in [(3,3),(10,2),(3,20),(20,3),(3,3,3),(10,2,5),(4,10,10),(20,5,20),
                   (3,2,2,2),(5,5,5,5),(10,3,3,10),(30,10,10)]:
        k=len(counts)
        def f(z):
            a=np.r_[0,np.cumsum(np.exp(z))]
            info=values(counts,a)
            return -info['score']
        res=differential_evolution(f,[(-5,2)]*(k-1),seed=52341,popsize=14,maxiter=180,
                                   tol=1e-7,polish=True)
        info=values(counts,np.r_[0,np.cumsum(np.exp(res.x))])
        all_results.append(info)
        print('OPTIMUM',json.dumps(info),flush=True)
    return all_results

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--trials',type=int,default=12000)
    parser.add_argument('--optimize',action='store_true')
    args=parser.parse_args()
    out=optimize() if args.optimize else random_search(args.trials)
    name='optimized_clusters.json' if args.optimize else 'random_clusters.json'
    with open(name,'w') as fh:json.dump(out,fh,indent=2)
