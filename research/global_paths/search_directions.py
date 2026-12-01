"""Stable subset DP for partition sums and directional logarithmic derivatives."""
import argparse,json,time
from functools import lru_cache
from pathlib import Path
import numpy as np

@lru_cache(None)
def masks(c):
    a=np.arange(1<<c)
    return [(a[(a&(1<<r))==0],a[(a&(1<<r))!=0]) for r in range(c)]

def partition(z,rows,directions):
    # z: batch x N, directions: batch x N x D; items are processed once.
    z=np.asarray(z);rows=np.asarray(rows);directions=np.asarray(directions)
    batch,n=z.shape;c=len(rows);nd=directions.shape[-1]
    logz=np.full((batch,1<<c),-np.inf);logz[:,0]=0
    mean=np.zeros((batch,1<<c,nd))
    for i in range(n):
        old=logz.copy(); oldmean=mean.copy()
        for r,(src,dst) in enumerate(masks(c)):
            term=old[:,src]+rows[r]*z[:,i,None]
            new=np.logaddexp(logz[:,dst],term)
            with np.errstate(invalid='ignore',under='ignore'):
                frac=np.exp(term-new)
            frac=np.nan_to_num(frac)
            # If term is impossible its arbitrary conditional moment gets zero weight.
            m=oldmean[:,src,:]+rows[r]*directions[:,i,None,:]
            mean[:,dst,:]+=frac[:,:,None]*(m-mean[:,dst,:])
            logz[:,dst]=new
    return logz[:,-1],mean[:,-1,:]

def evaluate(z,rows=None):
    z=np.asarray(z,dtype=float); z=z-z.max(axis=1,keepdims=True)
    n=z.shape[1]
    if rows is None:rows=tuple(range(1,n))
    # Outward additive direction normalized to magnitude at most one:
    # d log p_i = -p_min/p_i, with common scaling irrelevant to H.
    d=np.stack((z,-np.exp(z.min(axis=1,keepdims=True)-z)),axis=-1)
    lz,ez=partition(z,rows,d)
    lg,eg=partition(z,tuple(rows)+(1,),d)
    lp=np.logaddexp.reduce(z,axis=1)
    q=np.exp(z-lp[:,None]); ep=np.einsum('bn,bnd->bd',q,d)
    advantage=ez+ep-eg
    # dH = miss * advantage. Positive scale factors preserve sign.
    return advantage,np.exp(lg-lz-lp)

def checks():
    import sys
    sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'scripts'))
    from check_exact import law
    from fractions import Fraction as F
    from math import log
    cases=0
    rng=np.random.default_rng(20261130)
    for n in range(2,7):
        for c in range(1,n):
            p=[F(int(x)) for x in rng.integers(1,10,n)]
            z=np.log(np.array(p,dtype=float))
            rows=tuple(range(1,c+1)); u=np.zeros(n);lm=rm=0
            dist=law(p,rows);H=0
            avgscore=np.zeros(2); hs=np.zeros(2)
            req=np.array(p,dtype=float);req/=req.sum()
            direct=np.stack((z-z.max(),-np.min(p)/np.array(p,dtype=float)),axis=-1).astype(float)
            for a,w in dist:
                w=float(w);h=sum(req[i] for i in a)
                score=sum((r+1)*direct[i] for r,i in enumerate(a))
                H+=w*h; avgscore+=w*score;hs+=w*h*score
                for i in a:u[i]+=w
            dh=hs-H*avgscore+np.einsum('n,n,nd->d',req,u-H,direct)
            advantage,miss=evaluate(z[None,:],rows)
            assert np.allclose(advantage[0]*miss[0],dh,rtol=1e-8,atol=1e-13),(n,c,advantage,dh)
            cases+=1
    return cases

def run(out,limit):
    rng=np.random.default_rng(20261130);results=[];worst=[];start=time.time()
    cases=0
    for c in [5,6,7,8,9,10,12]:
        for n in sorted(set([c+1,c+2,2*c+1,4*c])):
            if time.time()-start>limit:break
            zz=[]
            # Interior multiscale profiles, including perturbations of few-level laws.
            for scale in [.03,.15,.5,1.,3.,8.,20.]:
                for _ in range(12):
                    z=np.sort(rng.exponential(1,n))[::-1];z-=z[-1];z*=scale/max(z)
                    zz.append(z)
                for _ in range(8):
                    z=rng.choice([0,.01,.1,.5,1],size=n)*scale
                    z+=rng.normal(0,scale*.002,n)
                    zz.append(np.sort(z)[::-1])
            mins=[float('inf')]*2; minrecords=[None,None]
            for start_idx in range(0,len(zz),16):
                z=np.array(zz[start_idx:start_idx+16]);val,miss=evaluate(z,tuple(range(1,c+1)))
                cases+=len(z)
                for k in range(2):
                    i=int(np.argmin(val[:,k]))
                    if val[i,k]<mins[k]:
                        mins[k]=float(val[i,k]);minrecords[k]={'N':n,'C':c,'kind':['log_radial','radial'][k],'advantage':mins[k],'miss':float(miss[i]),'z':z[i].tolist()}
                for i in np.where((val < -1e-9).any(axis=1))[0]:
                    record={'N':n,'C':c,'z':z[i].tolist(),'advantage':val[i].tolist(),'miss':float(miss[i])}
                    print('NEGATIVE',json.dumps(record),flush=True)
                    Path(out+'.negative.json').write_text(json.dumps(record,indent=2))
                    return
            result={'C':c,'N':n,'cases':len(zz),'min_log_advantage':mins[0],'min_radial_advantage':mins[1]}
            results.append(result);worst.extend(minrecords)
            print(json.dumps(result),flush=True)
            Path(out).write_text(json.dumps({'completed_cases':cases,'profiles':results,'minima':worst,'elapsed_seconds':time.time()-start},indent=2))
        if time.time()-start>limit:break

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--out',default='search-results.json');parser.add_argument('--seconds',type=int,default=300);args=parser.parse_args()
    print('Independent direct-enumeration checks:',checks(),flush=True)
    run(args.out,args.seconds)
