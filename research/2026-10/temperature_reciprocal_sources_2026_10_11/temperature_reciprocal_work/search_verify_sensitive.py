"""Independent high-precision checks of the most suspicious search outputs."""
from pathlib import Path
import sys,json
import mpmath as mp
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'entropy_min_work'))
from high_precision_group import evaluate
mp.mp.dps=160

def cv(q,h,k):
    f=[mp.mpf(min(r,k)) for r in range(1,len(q)+1)]
    mh=mp.fsum(qr*(hr-h[0]) for qr,hr in zip(q,h))
    mf=mp.fsum(qr*fr for qr,fr in zip(q,f))
    return mp.fsum(qr*(fr-mf)*(hr-h[0]-mh) for qr,fr,hr in zip(q,f,h))

def one(row,kind):
    counts=row['counts'];a=[mp.mpf(str(x)) for x in row['a']];alpha=mp.mpf(str(row['alpha']))
    q,h=evaluate(counts,a,160)
    w=[x**alpha for x in q];w=[x/mp.fsum(w) for x in w]
    n=len(q)
    if kind=='best_entropy':
        k=row['entropy_k'];value=cv(q,h,k)
    elif kind=='best_escort_entropy':
        k=row['escort_entropy_k'];value=cv(w,h,k)
    else:
        k=row['finite_k'];qa,_=evaluate(counts,[x*alpha for x in a],160)
        value=mp.fsum((min(r,k)-1)*(x-y) for r,(x,y) in enumerate(zip(qa,w),1))
    out=dict(counts=counts,a=row['a'],alpha=row['alpha'],k=k,value=mp.nstr(value,110))
    print(kind,json.dumps(out),flush=True)
    if kind=='best_finite':assert value>0
    else:assert value<0
    return out

if __name__=='__main__':
    source=json.loads((Path(__file__).parent/'search_icv.json').read_text())
    out={key:one(source[key],key) for key in ['best_entropy','best_finite','best_escort_entropy']}
    (Path(__file__).parent/'search_sensitive_high_precision.json').write_text(json.dumps(out,indent=2))
