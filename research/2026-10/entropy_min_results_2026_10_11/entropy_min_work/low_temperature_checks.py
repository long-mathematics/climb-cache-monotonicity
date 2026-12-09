"""High-precision convergence checks for the tied-minimum theorem.

These computations support implementation checks; the proof is the finite-sum
argument in low_temperature_tied_proof.tex.
"""
import json
import mpmath as mp
from high_precision_group import evaluate,covariance

profiles=[([1,3],['0','1'],2,'(0,0,1,1,1)'),
          ([2,1,1,1],['0','1','1.01','2'],3,'(0,0,0,1,1.01,2)')]
results=[]
for counts,a,k,name in profiles:
    for t in [10,30,100,300,1000]:
        # Resolve both an exp(-t) signal and an exp(-2t) correction after
        # subtracting upper-block entropies, with over 80 digits to spare.
        dps=max(120,int(2*t/mp.log(10))+120)
        mp.mp.dps=dps
        aa=[mp.mpf(x)*t for x in a]
        q,h=evaluate(counts,aa,dps)
        cov=covariance(q,h)
        leading=-mp.mpf(k-1)/(2*k)*(t+1)*mp.exp(-t)
        ratio=cov/leading
        row=dict(profile=name,t=t,decimal_precision=dps,
                 covariance=mp.nstr(cov,90),leading_term=mp.nstr(leading,90),
                 ratio=mp.nstr(ratio,90),relative_error=mp.nstr(ratio-1,90))
        results.append(row)
        print(name,'t=',t,'dps=',dps,'ratio=',mp.nstr(ratio,30),
              'relative error=',mp.nstr(ratio-1,12),flush=True)
with open('low_temperature_checks.json','w') as fh:json.dump(results,fh,indent=2)
