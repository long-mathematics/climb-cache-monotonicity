"""Reproducible numerical search. No result is a proof of the universal bound."""
import json
import time
from pathlib import Path
import numpy as np
from scipy.optimize import minimize, minimize_scalar
from thermal_dp import evaluate

rng=np.random.default_rng(20261010)
records=[]
for n in (8,10,12,14,16):
    start=time.time()
    def objective(x):
        a=np.r_[0.,x]
        g,h,_,_=evaluate(a)
        return g[0],h[1:]
    initial=[]
    for scale in (.1,.5,2.,8.,30.):
        initial.append(rng.normal(size=n-1)*scale)
        initial.append(rng.uniform(0,scale,n-1))
    if n>=14: initial=initial[:6]
    best=None
    for trial,x in enumerate(initial):
        fit=minimize(objective,x,jac=True,method='L-BFGS-B',
                     bounds=[(-100,100)]*(n-1),
                     options={'maxiter':180,'ftol':1e-13,'gtol':1e-9})
        record={'C':n,'trial':trial,'objective':float(fit.fun),
                'a':[0.]+fit.x.tolist(),'success':bool(fit.success),
                'iterations':int(fit.nit),'message':str(fit.message)}
        records.append(record)
        if best is None or fit.fun<best['objective']: best=record
        print(json.dumps({k:record[k] for k in ('C','trial','objective','iterations','success')}),flush=True)
    print('BEST',n,best['objective'],'others range',min(best['a'][1:]),max(best['a'][1:]),
          'seconds',time.time()-start,flush=True)
    Path('optimization_results.json').write_text(json.dumps(records,indent=2)+'\n')

diagnostics=[]
for n,trials in ((10,100),(12,60),(16,20),(18,8),(20,3)):
    min_gradient=100.; max_entropy_cov=-1e9; min_lc=1e9; ordering_failure=0
    for trial in range(trials):
        scale=float(rng.choice([.05,.2,.6,1,3,10,30]))
        a=np.sort(rng.choice([0.,.1,.3,1,2,8],size=n)+rng.uniform(0,.02,n))*scale
        g,h,q,entropy=evaluate(a)
        r=np.arange(1,n+1,dtype=float)
        mean=q@r
        ecov=np.sum(q*(r-mean)*entropy)
        with np.errstate(divide='ignore',invalid='ignore'):
            lq=np.log(q)
            lc=2*lq[1:-1]-lq[:-2]-lq[2:]
        lc=lc[np.isfinite(lc)]
        min_gradient=min(min_gradient,float(np.min(g)))
        max_entropy_cov=max(max_entropy_cov,float(ecov))
        if len(lc): min_lc=min(min_lc,float(np.min(lc)))
        if np.min(np.diff(g))<-1e-8: ordering_failure+=1
    record={'C':n,'trials':trials,'min_gradient':min_gradient,
            'max_min_tag_entropy_cov':max_entropy_cov,
            'min_rank_logconcavity_curvature':min_lc,
            'gradient_ordering_failures':ordering_failure}
    diagnostics.append(record)
    print('DIAGNOSTIC',json.dumps(record),flush=True)
    Path('structural_diagnostics.json').write_text(json.dumps(diagnostics,indent=2)+'\n')
