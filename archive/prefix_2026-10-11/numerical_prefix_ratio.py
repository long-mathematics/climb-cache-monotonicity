"""Modest numerical diagnostics, not positivity certificates.

Slot-subset DP processes item labels and records total omitted request
weight directly, avoiding the subtraction 1-hit for small misses.
For prefix tests it also differentiates every item log-weight through the
DP. NumPy is the only non-standard dependency.
"""
from pathlib import Path
import json,math,time
import numpy as np

ROOT=Path(__file__).resolve().parent


def evaluate(p,b,gradients=False):
    p=np.asarray(p,dtype=float)
    b=np.asarray(b,dtype=float)
    N=len(p);C=len(b);S=1<<C
    masks=np.arange(S)
    sources=[masks[(masks&(1<<r))==0] for r in range(C)]
    z=np.zeros(S);z[0]=1
    omitted=np.zeros(S)
    if gradients:
        dz=np.zeros((N,S));do=np.zeros((N,S))
    for i,pi in enumerate(p):
        nz=z.copy();no=omitted+pi*z
        if gradients:
            ndz=dz.copy();ndo=do+pi*dz
            ndo[i]+=pi*z
        for r,src in enumerate(sources):
            dst=src+(1<<r)
            w=pi**b[r]
            nz[dst]+=w*z[src]
            no[dst]+=w*omitted[src]
            if gradients:
                ndz[:,dst]+=w*dz[:,src]
                ndo[:,dst]+=w*do[:,src]
                ndz[i,dst]+=w*b[r]*z[src]
                ndo[i,dst]+=w*b[r]*omitted[src]
        z,omitted=nz,no
        if gradients:dz,do=ndz,ndo
    norm=z[-1]
    if norm==0:raise ArithmeticError('All final cache weights underflowed.')
    missing_weight=omitted[-1]/norm
    miss=missing_weight/p.sum()
    ratio=missing_weight/np.sort(p)[::-1][C:].sum()
    result=dict(miss=float(miss),static_miss=float(np.sort(p)[::-1][C:].sum()/p.sum()),miss_over_static=float(ratio))
    if gradients:
        log_gradient=miss*p/p.sum()-do[:,-1]/(norm*p.sum())+miss*dz[:,-1]/norm
        result['log_gradient']=log_gradient.tolist()
        result['prefix_log_derivatives']=np.cumsum(log_gradient)[:-1].tolist()
        result['scale_derivative_residual']=float(log_gradient.sum())
    return result


def crosscheck_enumeration():
    from itertools import permutations
    cases=[]
    for p,b in [([7,3,1],[1,2]),([10,8,3,1],[1,2,6]),([7,4,4,2,1],[1,3,5])]:
        p=np.array(p,dtype=float);N=len(p);C=len(b)
        rows=[]
        for chosen in permutations(range(N),C):
            weight=math.prod(p[j]**a for j,a in zip(chosen,b))
            missing=sum(p[j] for j in range(N) if j not in chosen)/p.sum()
            score=np.zeros(N)
            for j,a in zip(chosen,b):score[j]=a
            absent=np.array([j not in chosen for j in range(N)],dtype=float)
            rows.append((weight,missing,score,absent))
        Z=sum(w for w,*_ in rows)
        M=sum(w*m for w,m,*_ in rows)/Z
        grad=np.zeros(N)
        for w,m,score,absent in rows:
            grad+=w/Z*((M-absent)*p/p.sum()-(m-M)*score)
        result=evaluate(p,b,True)
        assert abs(result['miss']-M)<1e-12
        assert np.max(np.abs(np.array(result['log_gradient'])-grad))<1e-11
        cases.append(dict(p=p.tolist(),b=b,maximum_error=float(np.max(np.abs(np.array(result['log_gradient'])-grad)))))
    return cases


def main():
    rng=np.random.default_rng(2026101107)
    checks=crosscheck_enumeration()
    prefix=[];ratio_rows=[];start=time.monotonic()
    for trial in range(600):
        N=int(rng.integers(3,9));C=int(rng.integers(1,N))
        if trial<450:
            b=np.sort(rng.choice([1,2,3,6,12,24,60,100],size=C)).astype(float)
            exponent_kind='positive_integer'
        else:
            b=np.sort(np.exp(rng.uniform(-3,4,C)))
            exponent_kind='positive_real'
        spread=float(rng.choice([.05,.5,2,6,12]))
        logp=np.sort(rng.uniform(-spread,0,N))[::-1]
        p=np.exp(logp-logp[0])
        try:values=evaluate(p,b,True)
        except ArithmeticError:continue
        row=dict(N=N,b=b.tolist(),p=p.tolist(),exponent_kind=exponent_kind,**values)
        prefix.append(row)
        if min(values['prefix_log_derivatives']) < -1e-9:
            break
    for C in [3,4,6,8]:
        for N in [C+1,2*C,5*C,10*C]:
            profiles=[('zipf_'+str(a),np.arange(1,N+1,dtype=float)**(-a)) for a in [.3,.6,1,1.5,2,3,5]]
            profiles += [('random_'+str(j),np.exp(np.sort(rng.uniform(-rng.choice([1,3,6,12]),0,N))[::-1])) for j in range(5)]
            for name,p in profiles:
                p=p/p[0]
                values=evaluate(p,np.arange(1,C+1),False)
                ratio_rows.append(dict(N=N,C=C,profile=name,p=p.tolist(),**values))
    result=dict(provenance='Independent floating-point diagnostics only; no numerical sign is an inequality proof.',
                seed=2026101107,enumeration_crosschecks=checks,
                prefix_cases=prefix,ratio_cases=ratio_rows,
                summary=dict(prefix_systems=len(prefix),prefix_derivatives=sum(len(r['prefix_log_derivatives']) for r in prefix),
                             most_negative_prefix=min(min(r['prefix_log_derivatives']) for r in prefix),
                             negative_prefixes_below_minus_1e_minus_9=sum(v < -1e-9 for r in prefix for v in r['prefix_log_derivatives']),
                             ratio_systems=len(ratio_rows),maximum_ratio=max(r['miss_over_static'] for r in ratio_rows),
                             maximum_ratio_case=max(ratio_rows,key=lambda r:r['miss_over_static']),
                             elapsed_seconds=time.monotonic()-start))
    (ROOT/'numerical_prefix_ratio_results.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result['summary'],indent=2))


if __name__=='__main__':main()
