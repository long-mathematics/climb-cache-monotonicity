"""Direct finite group-word enumeration with 60-digit interval arithmetic.

This is independent of both dynamic-programming implementations.
"""
from collections import Counter
from itertools import permutations
import mpmath as mp

mp.iv.dps = 60

def verify(levels, denominator):
    c=len(levels)+1
    words=set(permutations(levels))
    histograms=[]
    for r in range(1,c+1):
        slots=[s for s in range(1,c+1) if s!=r]
        histograms.append(Counter(sum(x*s for x,s in zip(w,slots)) for w in words))
    maximum=max(max(hist) for hist in histograms)
    energies={e for hist in histograms for e in hist}
    weights={e:mp.iv.exp(mp.iv.mpf(e-maximum)/denominator) for e in energies}
    z=[sum(n*weights[e] for e,n in hist.items()) for hist in histograms]
    ez=[sum(n*weights[e]*mp.iv.mpf(e-maximum)/denominator for e,n in hist.items()) for hist in histograms]
    zz=sum(z)
    q=[zr/zz for zr in z]
    h=[mp.iv.log(zr)-er/zr for zr,er in zip(z,ez)]
    mean=sum((r+1)*qr for r,qr in enumerate(q))
    delta=[h[0]-hr for hr in h]
    cov=-sum(qr*(r+1-mean)*dr for r,(qr,dr) in enumerate(zip(q,delta)))
    return q,h,mean,delta,cov,len(words)

q,h,mean,delta,cov,num=verify((0,0,0,1,2,2,2),20)
pair=q[1]*(2-mean)*delta[1]+q[6]*(7-mean)*delta[6]
assert pair<mp.iv.mpf('-0.00010472960857')
assert pair>mp.iv.mpf('-0.00010472960858')
print('C8, 140 group words per rank, mean:',mean)
print('C8, mirrored pair deficit contribution:',pair)
print('C8, total entropy covariance:',cov)

q,h,mean,delta,cov,num=verify((0,0,30,30,60,61),10)
normalized=[delta[r-1]/((r-1)*(7-r)) for r in range(2,7)]
assert normalized[1]>normalized[0]
assert normalized[1]>normalized[2]
assert normalized[3]>normalized[2]
assert normalized[3]>normalized[4]
print('C7, 180 group words per rank, normalized entropy deficits:')
for val in normalized:print(val)
print('C7, total entropy covariance:',cov)
print('All outward interval sign assertions passed.')
