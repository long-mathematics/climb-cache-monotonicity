"""Numerical verification of every step in the floor-foliation proof for product-form (CLIMB-type) caches.
Model: cache state = injective phi:[C]->[N], weight prod_r p_{phi(r)}^{b_r}; request law ~ p^rho.
CLIMB is b=(C,...,1), rho=1."""
import numpy as np, sys
from itertools import permutations
from scipy.special import logsumexp
rng=np.random.default_rng(int(sys.argv[1]) if len(sys.argv)>1 and __name__=="__main__" else 0)
_c={}
def tup(N,C):
    if (N,C) not in _c: _c[(N,C)]=np.array(list(permutations(range(N),C)),dtype=int).reshape(-1,C) if C else np.zeros((1,0),dtype=int)
    return _c[(N,C)]
def law(a,b):
    N=len(a); C=len(b); S=tup(N,C); lw=(a[S]*b).sum(1) if C else np.zeros(1)
    w=np.exp(lw-lw.max()); w/=w.sum(); return S,w
def incl(a,b):
    S,w=law(a,b); u=np.zeros(len(a))
    for r in range(len(b)): np.add.at(u,S[:,r],w)
    return u
def logI(a,b):
    S=tup(len(a),len(b)); return logsumexp((a[S]*b).sum(1)) if len(b) else 0.0
def hit(a,b,rho):
    u=incl(a,b); q=np.exp(rho*(a-a.max())); return (q*u).sum()/q.sum()
def rnd_b(C): return rng.exponential(size=C)*rng.choice([.3,1,3])+0.02 if rng.random()<.6 else np.arange(C,0,-1.0)

def main():
    # 1. recursion  odds_i = sum_r p_i^{b_r} / Y_{b_r}(W\i, b\r),   Y_rho(W,S)=I_W(S+rho)/I_W(S)=sum_j p_j^rho (1-u_j)
    err=0
    for t in range(300):
        N=int(rng.integers(3,7)); C=int(rng.integers(1,N)); a=rng.normal(size=N); b=rnd_b(C); u=incl(a,b)
        for i in range(N):
            ai=np.delete(a,i); od=0
            for r in range(C):
                br=np.delete(b,r); ur=incl(ai,br); Y=(np.exp(b[r]*ai)*(1-ur)).sum()
                err=max(err,abs(np.log(Y)-(logI(ai,b)-logI(ai,br))))
                od+=np.exp(b[r]*a[i])/Y
            err=max(err,abs(od/(1+od)-u[i]))
    print("1. recursion for inclusion probabilities: max abs error %.2e"%err)

    # 2. Lemma U (tied floor): u_i nondecreasing in s for every item above the floor
    # 3. Lemma V: u ordered like p
    # 4. Theorem: d/ds H >= 0 when the bottom block is tied  <=>  H(max(p,c)) nonincreasing in c
    badU=badV=badT=0; tot=0; minU=minT=0
    for t in range(6000):
        N=int(rng.integers(2,8)); C=int(rng.integers(1,N)); k=int(rng.integers(1,N)); b=rnd_b(C); rho=rng.exponential()+.05 if rng.random()<.6 else 1.0
        top=np.sort(rng.exponential(size=k)*rng.choice([1e-3,.1,1,3]))[::-1]; a=np.concatenate([top,np.zeros(N-k)])
        h=1e-5; e=np.zeros(N); e[:k]=h
        du=(incl(a+e,b)-incl(a-e,b))/(2*h); dH=(hit(a+e,b,rho)-hit(a-e,b,rho))/(2*h); u=incl(a,b); tot+=1
        if du[:k].min()<-1e-8: badU+=1
        if np.any(np.diff(u)>1e-10): badV+=1
        if dH<-1e-8: badT+=1
        minU=min(minU,du[:k].min()); minT=min(minT,dH)
    print("2. Lemma U violations %d/%d (min %.1e)   3. Lemma V violations %d   4. tied-floor gap derivative violations %d (min %.1e)"%(badU,tot,minU,badV,badT,minT))

    # 5. Whole floor paths c -> max(p,c): H nonincreasing, ends at C/N
    bad=0; tot=0
    for t in range(3000):
        N=int(rng.integers(2,8)); C=int(rng.integers(1,N)); b=rnd_b(C); rho=rng.exponential()+.05 if rng.random()<.6 else 1.0
        a=np.sort(rng.normal(size=N)*rng.choice([.2,1,3]))[::-1]
        cs=np.linspace(a.min(),a.max(),60); H=np.array([hit(np.maximum(a,c),b,rho) for c in cs]); tot+=1
        if np.any(np.diff(H)>1e-11) or abs(H[-1]-C/N)>1e-10: bad+=1
    print("5. floor paths H(max(p,c)): violations %d/%d"%(bad,tot))

    # 6. the ordering hypothesis matters: tied block NOT at the bottom
    bad=0; tot=0
    for t in range(3000):
        N=int(rng.integers(3,8)); C=int(rng.integers(1,N)); k=int(rng.integers(1,N)); b=np.arange(C,0,-1.0)
        a=np.concatenate([-rng.exponential(size=k)*2,np.zeros(N-k)])   # 'A' items below the tied block
        h=1e-5; e=np.zeros(N); e[:k]=h; du=(incl(a+e,b)-incl(a-e,b))/(2*h); tot+=1
        if du[:k].min()<-1e-8: bad+=1
    print("6. Lemma U with A below the tied block (hypothesis dropped): fails in %d/%d"%(bad,tot))

    # 7. general (untied) lower block: weak bound dlogY <= rho and sharp bound dlogY <= rho*theta (the conjecture)
    lY=lambda a,b,rho: logI(a,np.append(b,rho))-logI(a,b)
    bw=bs=tot=0
    for t in range(4000):
        N=int(rng.integers(3,7)); C=int(rng.integers(1,N)); k=int(rng.integers(1,N)); b=rnd_b(C); rho=rng.exponential()+.05
        a=np.sort(rng.normal(size=N)*rng.choice([.2,1,3]))[::-1]; h=1e-5; e=np.zeros(N); e[:k]=h
        d=(lY(a+e,b,rho)-lY(a-e,b,rho))/(2*h); q=np.exp(rho*(a-a.max())); th=q[:k].sum()/q.sum(); tot+=1
        bw+= d>rho+1e-6; bs+= d>rho*th+1e-6
    print("7. untied lower block: weak bound violated %d/%d, sharp bound (log-gap conjecture) violated %d/%d"%(bw,tot,bs,tot))

if __name__=='__main__':
    main()
