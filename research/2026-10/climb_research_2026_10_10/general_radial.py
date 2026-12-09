from collections import Counter, defaultdict, deque
from functools import lru_cache
from fractions import Fraction as F
from math import factorial, gcd
import json

@lru_cache(None)
def setparts(n):
    if not n:return ((),)
    out=[]
    for p in setparts(n-1):
        out.append(p+((n-1,),))
        for i in range(len(p)):
            q=list(p);q[i]=q[i]+(n-1,);out.append(tuple(q))
    return tuple(out)

def trim(p):return {k:v for k,v in p.items() if v}
def add(*args):
    out=defaultdict(int)
    for p in args:
        for k,v in p.items():out[k]+=v
    return trim(out)
def scale(p,c):return trim({k:v*c for k,v in p.items()})
def mul(p,q):
    out=defaultdict(int)
    for (k,n),v in p.items():
        for (l,m),w in q.items():out[(tuple(sorted(k+l,reverse=True)),n+m)]+=v*w
    return trim(out)
def deriv(p):
    out=defaultdict(int)
    for (lam,n),v in p.items():
        for j,a in enumerate(lam):
            q=list(lam);q.pop(j)
            if a>1:q.append(a-1)
            out[(tuple(sorted(q,reverse=True)),n+(a==1))]+=a*v
    return trim(out)
def injective(exps):
    out=defaultdict(int)
    for p in setparts(len(exps)):
        lam=tuple(sorted([sum(exps[i] for i in b) for b in p],reverse=True))
        c=1
        for b in p:c*=(-1)**(len(b)-1)*factorial(len(b)-1)
        out[(lam,0)]+=c
    return trim(out)
def multfac(lam):
    ans=1
    for k in Counter(lam).values():ans*=factorial(k)
    return ans
@lru_cache(None)
def ptom(lam):
    return {mu:c*multfac(mu) for mu,c in ptoaug(lam).items()}
@lru_cache(None)
def ptoaug(lam):
    if not lam:return {():1}
    out=defaultdict(int);r=lam[-1]
    for mu,c in ptoaug(lam[:-1]).items():
        out[tuple(sorted(mu+(r,),reverse=True))]+=c
        for j in range(len(mu)):
            nu=list(mu);nu[j]+=r
            out[tuple(sorted(nu,reverse=True))]+=c
    return dict(out)
def to_monomial(p):
    out=defaultdict(lambda:[0,0])
    for (lam,k),v in p.items():
        assert k<=1
        for mu,c in ptom(lam).items():out[mu][k]+=v*c
    return {mu:tuple(c) for mu,c in out.items() if any(c)}
def dimension_parts(m,C):
    out=[defaultdict(F) for _ in range(C+2)]
    for lam,(b,a) in m.items():
        ell=len(lam);f=multfac(lam)
        assert ell>=C,(ell,C,lam)
        if ell==C:
            assert b==-a*C,(lam,a,b)
            out[0][lam]+=F(a,f)
        else:
            k=ell-C-1
            out[k][lam]+=F(a*ell+b,f)
            out[k+1][lam]+=F(a,f)
    return [trim(p) for p in out if trim(p)]

def majorizes(a,b):
    return all(sum(a[:j])>=sum(b[:j]) for j in range(1,max(len(a),len(b))+1))

class Dinic:
    def __init__(self,n):self.g=[[] for _ in range(n)]
    def edge(self,a,b,c):
        x=[b,c,len(self.g[b])];y=[a,0,len(self.g[a])];self.g[a].append(x);self.g[b].append(y);return x
    def flow(self,s,t):
        total=0;n=len(self.g)
        while True:
            lev=[-1]*n;lev[s]=0;q=deque([s])
            while q:
                a=q.popleft()
                for b,c,_ in self.g[a]:
                    if c and lev[b]<0:lev[b]=lev[a]+1;q.append(b)
            if lev[t]<0:return total
            pos=[0]*n
            def dfs(a,f):
                if a==t:return f
                while pos[a]<len(self.g[a]):
                    e=self.g[a][pos[a]];b,c,r=e
                    if c and lev[b]==lev[a]+1:
                        z=dfs(b,min(f,c))
                        if z:e[1]-=z;self.g[b][r][1]+=z;return z
                    pos[a]+=1
                return 0
            while True:
                f=dfs(s,10**100)
                if not f:break
                total+=f

def certificate(p):
    den=1
    for v in p.values():den=den*v.denominator//gcd(den,v.denominator)
    pos=sorted([k for k,v in p.items() if v>0],reverse=True);neg=sorted([k for k,v in p.items() if v<0],reverse=True)
    graph=Dinic(len(pos)+len(neg)+2);S=len(pos)+len(neg);T=S+1
    supply=sum(int(p[k]*den) for k in pos);demand=sum(int(-p[k]*den) for k in neg)
    assert supply==demand,(supply,demand)
    for i,k in enumerate(pos):graph.edge(S,i,int(p[k]*den))
    for j,k in enumerate(neg):graph.edge(len(pos)+j,T,int(-p[k]*den))
    ee=[]
    for j,mu in enumerate(neg):
        for i,lam in reversed(list(enumerate(pos))):
            if majorizes(lam,mu):
                e=graph.edge(i,len(pos)+j,supply);ee.append((lam,mu,e))
    flow=graph.flow(S,T)
    if flow<supply:
        visited={S};q=[S]
        while q:
            i=q.pop()
            for j,c,_ in graph.g[i]:
                if c and j not in visited:visited.add(j);q.append(j)
        witness=([k for i,k in enumerate(pos) if i in visited],[k for j,k in enumerate(neg) if len(pos)+j in visited])
        residual_pos=[(pos[e[0]],e[1]) for e in graph.g[S] if e[1]]
        residual_neg=[(neg[j],e[1]) for j in range(len(neg)) for e in graph.g[len(pos)+j] if e[0]==T and e[1]]
        partial=[]
        for lam,mu,e in ee:
            f=supply-e[1]
            if f:partial.append((str(F(f,den)),lam,mu))
        return None,{'flow':flow,'supply':supply,'den':den,'cut':witness,'residual_pos':residual_pos,'residual_neg':residual_neg,'partial_certificate':partial}
    cert=[]
    for lam,mu,e in ee:
        f=supply-e[1]
        if f:cert.append((F(f,den),lam,mu))
    check=defaultdict(F)
    for f,la,mu in cert:check[la]+=f;check[mu]-=f
    assert trim(check)==p
    return cert,None

def run(C):
    exps=tuple(range(C,0,-1));Z=injective(exps)
    A=add(*[injective(tuple(a+(i==r) for i,a in enumerate(exps))) for r in range(C)])
    B=mul({((1,),0):1},Z)
    Q=add(mul(A,deriv(B)),scale(mul(B,deriv(A)),-1))
    mon=to_monomial(Q);pp=dimension_parts(mon,C)
    print('C=',C,'power terms',len(Q),'monomials',len(mon),'dimension blocks',len(pp))
    out={'C':C,'power_terms':[[list(k),n,v] for (k,n),v in sorted(Q.items())],'monomial_terms':[[list(k),a,b] for k,(b,a) in sorted(mon.items())],'blocks':[]}
    for j,p in enumerate(pp):
        cert,fail=certificate(p)
        print('block',j,'terms',len(p),'sum',sum(p.values()),'certificate',len(cert) if cert else None,'fail',fail)
        out['blocks'].append({'j':j,'terms':[[list(k),str(v)] for k,v in sorted(p.items())],'certificate':[[str(f),list(la),list(mu)] for f,la,mu in cert] if cert else None,'failure':fail})
    fn=f'/workspace/scratch/d4af1d50ce8c/repo_transfer/c{C}_radial_certificate.json'
    with open(fn,'w') as f:json.dump(out,f,indent=2)
    print(fn)
    return out

if __name__=='__main__':
    import sys
    run(int(sys.argv[1]) if len(sys.argv)>1 else 3)
