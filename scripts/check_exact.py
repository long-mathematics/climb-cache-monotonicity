"""Exact independent probability/identity checks and counterexamples (stdlib)."""
from fractions import Fraction as F
from itertools import permutations, combinations
from math import prod
import json,random


def law(p,b):
    states=[];z=0
    for labels in permutations(range(len(p)),len(b)):
        w=prod((p[i]**e for i,e in zip(labels,b)),start=F(1))
        states.append((labels,w));z+=w
    return [(labels,w/z) for labels,w in states]


def statistics(p,b,rho=1,top=()):
    n=len(p);u=[F(0)]*n;du=[F(0)]*n
    dist=law(p,b);es=F(0)
    for labels,w in dist:
        score=sum(e for i,e in zip(labels,b) if i in top);es+=w*score
        for i in labels:u[i]+=w;du[i]+=w*score
    du=[d-v*es for d,v in zip(du,u)]
    q=[v**rho for v in p];P=sum(q);H=sum(v*h for v,h in zip(q,u))/P
    dh=(sum(v*d for v,d in zip(q,du))+rho*sum(q[i]*u[i] for i in top)-rho*H*sum(q[i] for i in top))/P
    return H,u,du,dh


def checks():
    rng=random.Random(20261126);count=0
    for _ in range(150):
        n=rng.randint(2,6);c=rng.randint(1,n-1);k=rng.randint(1,n-1)
        p=[F(rng.randint(1,7)) for _ in range(k)]+[F(1)]*(n-k)
        b=[rng.randint(1,4) for _ in range(c)];rho=rng.randint(1,3)
        H,u,du,dh=statistics(p,b,rho,set(range(k)))
        assert all(x>=0 for x in du[:k]) and dh>=0
        assert dh>0 or max(p)==min(p)
        assert H>=F(c,n)
        for i in range(n):
            v=p[:i]+p[i+1:];odds=F(0)
            for r,e in enumerate(b):
                bp=b[:r]+b[r+1:];_,uv,_,_=statistics(v,bp)
                Y=sum(t**e*(1-x) for t,x in zip(v,uv))
                odds+=p[i]**e/Y
            assert u[i]/(1-u[i])==odds
        count+=1
    comparisons=0
    for _ in range(60):
        n=rng.randint(2,6);c=rng.randint(1,n-1)
        p=sorted([F(rng.randint(1,9)) for _ in range(n)],reverse=True)
        for beta in [1,2,3]:
            dist=law(p,[beta*r for r in range(1,c+1)])
            excess=[F(0)]*n;miss=F(0)
            for labels,w in dist:
                levels=[0]*n
                for r,i in enumerate(labels,1):levels[i]=r
                miss+=w*sum(p[i] for i in range(n) if levels[i]==0)
                for j in range(n):
                    excess[j]+=w*sum(p[i]-p[j] for i in range(j) if levels[j]>levels[i])
            assert all(excess[j]<=p[j]/beta for j in range(n))
            assert miss<=F(beta+1,beta)*sum(p[c:])
            comparisons+=1
    p=[F(4,5),F(9,50),F(1,100),F(1,100)]
    q=[F(9,10),F(2,25),F(1,100),F(1,100)]
    hp=statistics(p,[1,2,3])[0];hq=statistics(q,[1,2,3])[0]
    assert hq<hp # q majorizes p but has smaller hit probability.
    counter={'p':list(map(str,p)),'q':list(map(str,q)),'H_p':str(hp),'H_q':str(hq),'H_p_minus_H_q':str(hp-hq)}
    # Temperature bound is not a proof of temperature monotonicity.
    # Sharpness at beta=1: common fixed top weights and shrinking equal tail.
    sharp=[]
    for c in [1,2,3]:
        for den in [10,100,1000]:
            p=[F(i) for i in range(c,0,-1)]+[F(1,den)]*2
            H=statistics(p,list(range(1,c+1)))[0]
            ratio=(1-H)*sum(p)/sum(p[c:]);assert ratio<2
            sharp.append({'C':c,'epsilon':f'1/{den}','miss_ratio':str(ratio)})
    return {'exact_floor_and_recursion_cases':count,'exact_miss_comparisons':comparisons,
            'majorization_counterexample':counter,'sharpness_sequence':sharp}


if __name__=='__main__':print(json.dumps(checks(),indent=2))
