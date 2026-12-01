"""Exact one-variable ray certificates; fmpz_poly dynamic programs."""
import argparse, json, math, time
from collections import defaultdict
from pathlib import Path
from flint import fmpz_poly

T=fmpz_poly([0,1]); ONE=fmpz_poly([1]); ZERO=fmpz_poly([])

def grouped_partition(values,counts,rows,radial=False):
    # State: occupied item count in each equal-strength group.
    # Each row picks one of counts[g]-used[g] distinct item labels.
    states={(0,)*len(counts):ONE}
    weights={(r,g): (fmpz_poly([1,int(a)])**r if radial else T**(int(a)*r))
             for r in set(rows) for g,a in enumerate(values)}
    for r in rows:
        new={}
        for used,poly in states.items():
            for g,ct in enumerate(counts):
                left=ct-used[g]
                if left<=0:continue
                nxt=list(used);nxt[g]+=1;nxt=tuple(nxt)
                term=poly*weights[r,g]*left
                new[nxt]=new.get(nxt,ZERO)+term
        states=new
    return sum(states.values(),ZERO)

def numerator(values,counts,c,radial=False):
    rows=tuple(range(1,c+1))
    z=grouped_partition(values,counts,rows,radial)
    g=grouped_partition(values,counts,rows+(1,),radial)
    P=sum((ct*(fmpz_poly([1,a]) if radial else T**a) for a,ct in zip(values,counts)),ZERO)
    f=z*P
    d=g*f.derivative()-f*g.derivative() # H'=(G F'-F G')/F^2
    return f,g,d

def certify(values,counts,c,radial=False):
    f,g,d=numerator(values,counts,c,radial)
    # Radial domain t>0; logarithmic domain t>1.
    test=d if radial else d(ONE+T)
    coeff=[int(x) for x in test.coeffs()]
    neg=sum(x<0 for x in coeff)
    nz=sum(x!=0 for x in coeff)
    from hashlib import sha256
    digest=sha256(','.join(map(str,coeff)).encode()).hexdigest()
    return {'C':c,'N':sum(counts),'values':list(values),'multiplicities':list(counts),'kind':'radial' if radial else 'log_radial','degree':d.degree(),'shifted_nonzero':nz,'negative_coefficients':neg,'min_nonzero':str(min((x for x in coeff if x),default=0)),'sha256':digest},d

def checks():
    from itertools import permutations
    for c in range(1,5):
        a=[0,1,2,2,3];ct=[1,1,2,1];vals=[0,1,2,3]
        for rad in [False,True]:
            z=grouped_partition(vals,ct,tuple(range(1,c+1)),rad)
            direct=sum((math.prod((fmpz_poly([1,a[i]])**r if rad else T**(a[i]*r) for r,i in enumerate(labels,1))) for labels in permutations(range(5),c)),ZERO)
            assert z==direct
    return 8

if __name__=='__main__':
    start=time.time();out=Path(__file__).with_name('results')/'ray_certificates.json';records=[]
    print('Independent grouped enumeration checks:',checks(),flush=True)
    for c in [5,6,8,10,12,16,20,24,32]:
        for values,counts in [([0,1,2],[1,1,c-1]),([0,1,2],[c,c,c]),([0,1,3],[c,2*c,3*c]),([0,1,2,4],[1,c//2,c//2,c])]:
            if sum(counts)<=c:continue
            for radial in [False,True]:
                rec,d=certify(values,counts,c,radial);records.append(rec)
                print(json.dumps(rec),flush=True)
                out.write_text(json.dumps({'records':records,'elapsed_seconds':time.time()-start},indent=2))
                if rec['negative_coefficients']:
                    Path(str(out)+'.negative').write_text(str(d))
                    raise AssertionError(rec)
        if time.time()-start>500:break
