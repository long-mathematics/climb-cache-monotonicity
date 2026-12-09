import json,time
import numpy as np
from scipy.optimize import differential_evolution
from group_entropy import evaluate,covariance
from search_clusters import values

def skew_optimization():
    results=[]
    seed=52341
    for counts in [(1,1,30),(1,30,1),(2,2,40),(1,3,100),(1,100,3),(3,100,2),
                   (1,1,1,40),(1,2,40,2),(2,30,2,30),(1,1,300)]:
        c=sum(counts)+1
        for scale in (.3,1.,3.,10.):
            # Fix the total spread, so optimization cannot simply go to uniformity.
            # A weak common shift is included as a variable.
            def decode(z):
                inside=np.sort(z[:-1])
                return np.r_[0.,inside,1.] * scale + z[-1]/c
            def f(z):
                info=values(counts,decode(z))
                if info['denom']<1e-10: return 1e3
                return -info['score']
            bounds=[(0.,1.)]*(len(counts)-2)+[(0.,2.)]
            res=differential_evolution(f,bounds,seed=seed,popsize=12,maxiter=100,
                                       tol=1e-6,polish=True)
            info=values(counts,decode(res.x))
            info.update(total_spread=scale,nfev=int(res.nfev))
            results.append(info)
            print('SKEW_OPT',json.dumps(info),flush=True)
            seed+=1
    with open('skew_optimized.json','w') as fh:json.dump(results,fh,indent=2)

def pair_examples():
    out=[]
    for counts,a in [([3,1,3],[0,.05,.1]),([2,2,1,1],[0,3,6,6.1])]:
        q,h=evaluate(counts,a)
        c=len(q);r=np.arange(1,c+1);m=q@r
        delta=h[0]-h
        normalized=delta[1:-1]/((r[1:-1]-1)*(c-r[1:-1]))
        pairs=[]
        for lo in range(2,(c+1)//2+1):
            hi=c+1-lo
            if hi<=lo:break
            paired_deficit=float(q[lo-1]*(lo-m)*delta[lo-1]+q[hi-1]*(hi-m)*delta[hi-1])
            pairs.append([lo,hi,paired_deficit,float(delta[hi-1]/delta[lo-1])])
        b=np.repeat(a,counts);mu=b.mean();b3=float(sum((b-mu)**3))
        info=dict(counts=counts,a=a,q=q.tolist(),H=h.tolist(),mean=float(m),cov=covariance(q,h),
                  normalized_deficit=normalized.tolist(),B3=b3,paired_deficit=pairs)
        out.append(info)
        print('PAIR_EXAMPLE',json.dumps(info),flush=True)
    with open('pair_obstructions.json','w') as fh:json.dump(out,fh,indent=2)

if __name__=='__main__':
    pair_examples()
    skew_optimization()
