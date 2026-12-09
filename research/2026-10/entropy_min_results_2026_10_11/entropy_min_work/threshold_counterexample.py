"""Exact rank law and interval-certified entropy-threshold counterexample.

Full parameter vector is (0,0,log(11/10),log(11/10)); the tag is the
first coordinate. This refutes the proposed inequality for every entropy
threshold, not E_min itself.
"""
from fractions import Fraction as F
import json
import mpmath as mp

mp.iv.dps=70

# If r,s are the two zero-valued ranks, their joint weight is proportional
# to (10/11)^(r+s). Multiplying the individual weights by a common factor
# gives the following exact integers.
v=[1331,1210,1100,1000]
s=sum(v)
denominator=s*s-sum(x*x for x in v)
q=[F(x*(s-x),denominator) for x in v]
mean=sum((r+1)*p for r,p in enumerate(q))
assert q==[F(40051,146302),F(37741,146302),F(35410,146302),F(33100,146302)]
assert mean==F(354163,146302)

# Given the tagged rank, the other zero-valued item's rank has probability
# proportional to v_s for s != r. The two positive labeled items can be
# interchanged uniformly; their conditional entropy is log(2).
h=[]
for r in range(4):
    probs=[mp.iv.mpf(x)/(s-v[r]) for j,x in enumerate(v) if j!=r]
    h.append(mp.iv.log(2)-sum(p*mp.iv.log(p) for p in probs))

threshold=F(17847,10000)
threshold_iv=mp.iv.mpf(threshold.numerator)/threshold.denominator
assert h[1]<threshold_iv
assert h[0]>threshold_iv and h[2]>threshold_iv and h[3]>threshold_iv

# The threshold event is exactly {R=2}; its covariance is rational.
threshold_cov=q[1]*(2-mean)
assert threshold_cov==F(-2323298219,21404275204)
assert threshold_cov<0

qi=[mp.iv.mpf(p.numerator)/p.denominator for p in q]
mi=mp.iv.mpf(mean.numerator)/mean.denominator
entropy_cov=sum(p*(r+1-mi)*(hr-h[0]) for r,(p,hr) in enumerate(zip(qi,h)))
assert entropy_cov<0

result=dict(
    full_parameters=['0','0','log(11/10)','log(11/10)'],
    tagged_coordinate=1,
    exact_rank_pmf=[str(p) for p in q],
    exact_mean_rank=str(mean),
    entropy_definition='Shannon entropy of the remaining labeled ranks, in nats',
    entropy_intervals=[str(hr) for hr in h],
    exact_threshold=str(threshold),
    threshold_event_ranks=[2],
    exact_threshold_covariance=str(threshold_cov),
    threshold_covariance_decimal=float(threshold_cov),
    actual_entropy_covariance_interval=str(entropy_cov),
    conclusion='The universal threshold inequality is false. This example still satisfies E_min.',
    method='Exact rational rank law; 70-digit outward interval arithmetic for logarithms and conditional entropies.'
)
for key,value in result.items():print(key,':',value)
with open('threshold_counterexample.json','w') as fh:json.dump(result,fh,indent=2)
