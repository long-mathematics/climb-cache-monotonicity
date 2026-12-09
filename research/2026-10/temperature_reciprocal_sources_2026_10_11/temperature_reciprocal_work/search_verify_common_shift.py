"""Integer weights and outward interval arithmetic for a C5 obstruction."""
from pathlib import Path
from itertools import permutations
from fractions import Fraction as F
import json
import mpmath as mp

mp.iv.dps=80
levels=(0,1,1,2);base=8;C=5
words=set(permutations(levels))
Z=[];E=[]
for r in range(1,C+1):
    ranks=[s for s in range(1,C+1) if s!=r]
    es=[sum(b*s for b,s in zip(w,ranks)) for w in words]
    Z.append(sum(base**e for e in es))
    E.append(sum(e*base**e for e in es))
q=[F(z,sum(Z)) for z in Z]

def ivrat(x):return mp.iv.mpf(x.numerator)/mp.iv.mpf(x.denominator)
h=[mp.iv.log(z)-mp.iv.log(base)*ivrat(F(e,z)) for z,e in zip(Z,E)]
d=[h[0]-x for x in h];d[0]=d[-1]=mp.iv.mpf(0)
c=[]
for k in range(3,2*C):
    c.append(sum(ivrat((s-r)*q[r-1]*q[s-1])*(d[s-1]-d[r-1])
                 for r in range(1,C+1) for s in range(r+1,C+1) if r+s==k))
assert c[0]>0 and c[1]>0 and c[2]<0 and c[4]>0 and c[5]<0 and c[6]<0
# Reflection gives c_6=0 exactly and c_7=−c_5/64.
assert Z[0]==base**4*Z[4] and Z[1]==base**2*Z[3]
assert 0 in c[3] and 0 in c[4]+c[2]/base**2
ps=[];acc=mp.iv.mpf(0)
for value in c:
    acc+=value;ps.append(acc);assert acc>0
out=dict(C=C,competitors='(0, log 8, log 8, log 64)',group_words=len(words),
         integer_cofactors=Z,coefficients=[str(x) for x in c],prefix_sums=[str(x) for x in ps],
         exact_reflection='c_6=0, c_7=−c_5/64',interval_decimal_digits=80)
Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2))
print(json.dumps(out,indent=2))
