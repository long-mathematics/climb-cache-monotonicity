"""Independent arbitrary-precision multiset DP for tiny diagnostic values.

Uses unnormalized weights and first energy moments, rather than the C++
log-mixture implementation. Results are high-precision checks, not symbolic
certificates for a general inequality.
"""
import json
import mpmath as mp

def evaluate(counts,aa,dps=100):
    mp.mp.dps=dps
    a=[mp.mpf(str(x)) for x in aa]
    strides=[];total=1
    for count in counts:
        strides.append(total);total*=count+1
    c=sum(counts)+1
    levels=sorted([mp.mpf(0)]+[x for x,count in zip(a,counts) for _ in range(count)])
    digits=[tuple((s//stride)%(count+1) for stride,count in zip(strides,counts)) for s in range(total)]
    ranks=[sum(row) for row in digits]
    edge={(r,j):r*(a[j]-levels[r-1]) for r in range(1,c+1) for j in range(len(a))}
    w={key:mp.exp(value) for key,value in edge.items()}
    f=[mp.mpf(0)]*total;fe=f.copy();b=f.copy();be=f.copy()
    f[0]=mp.mpf(1);b[-1]=mp.mpf(1)
    for s in range(1,total):
        r=ranks[s]
        for j,stride in enumerate(strides):
            if digits[s][j]:
                p=s-stride;weight=w[r,j];ee=edge[r,j]
                f[s]+=f[p]*weight
                fe[s]+=(fe[p]+ee*f[p])*weight
    for s in range(total-2,-1,-1):
        r=ranks[s]+2
        for j,stride in enumerate(strides):
            if digits[s][j]<counts[j]:
                p=s+stride;weight=w[r,j];ee=edge[r,j]
                b[s]+=b[p]*weight
                be[s]+=(be[p]+ee*b[p])*weight
    z=[mp.mpf(0)]*c;ze=z.copy()
    for s in range(total):
        r=ranks[s]+1;ee=-r*levels[r-1];weight=mp.exp(ee)
        zz=f[s]*b[s]*weight
        z[r-1]+=zz
        ze[r-1]+=(fe[s]*b[s]+f[s]*be[s]+ee*f[s]*b[s])*weight
    allz=sum(z)
    q=[zz/allz for zz in z]
    h=[mp.log(zz)-ee/zz for zz,ee in zip(z,ze)]
    return q,h

def covariance(q,h):
    mean=sum((r+1)*qr for r,qr in enumerate(q))
    return sum(qr*(r+1-mean)*(hr-h[0]) for r,(qr,hr) in enumerate(zip(q,h)))

if __name__=='__main__':
    with open('random_clusters.json') as fh:scans=json.load(fh)
    best=scans['best_cov']
    q,h=evaluate(best['counts'],best['a'],120)
    cov=covariance(q,h)
    print('Spurious positive double-precision candidate:',best)
    print('120-digit covariance:',mp.nstr(cov,90))
    assert cov<0
    best=scans['best_escort']
    q,h=evaluate(best['counts'],best['a'],150)
    beta=mp.mpf(str(best['beta']))
    qb,hb=evaluate(best['counts'],[mp.mpf(str(v))*beta for v in best['a']],150)
    escort=[qr**beta for qr in q];escort=[qr/sum(escort) for qr in escort]
    diff=sum((r+1)*(qr-qq) for r,(qr,qq) in enumerate(zip(qb,escort)))
    print('Spurious negative double-precision escort candidate:',best)
    print('150-digit escort mean difference:',mp.nstr(diff,90))
    assert diff>0
    results=dict(covariance_candidate={**scans['best_cov'], 'high_precision_covariance':mp.nstr(cov,100)},
                 escort_candidate={**scans['best_escort'],'high_precision_difference':mp.nstr(diff,100)},
                 note='Inputs interpreted as the displayed exact decimal strings; arbitrary-precision numerical checks, not a universal theorem.')
    with open('nearzero_high_precision.json','w') as fh:json.dump(results,fh,indent=2)
