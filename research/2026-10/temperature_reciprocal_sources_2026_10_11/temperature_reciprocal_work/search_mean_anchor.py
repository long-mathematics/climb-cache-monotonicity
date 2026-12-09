"""Quick direct-enumeration checks requested for the power-mean formulation."""
from pathlib import Path
from itertools import permutations
from fractions import Fraction as F
import numpy as np,json
from scipy.special import softmax

def exact_schur_counterexample():
    R=list(permutations(range(1,5)))
    weights=[11**r[2]*10**(4-r[2])*8**r[3] for r in R]
    Z=sum(weights)
    means=[F(sum(w*r[j] for w,r in zip(weights,R)),Z) for j in range(4)]
    covariance=[F(sum(w*r[0]*r[j] for w,r in zip(weights,R)),Z)-means[0]*means[j] for j in range(4)]
    difference=covariance[2]-covariance[1]
    assert difference==F(-49430854675,15151914362116)<0
    return dict(full_parameters='(0,0,log(11/10),log8)',tag=0,integer_partition=Z,
                tag_mean=str(means[0]),K01=str(covariance[1]),K02=str(covariance[2]),difference=str(difference))

def quick_geometric_check():
    rng=np.random.default_rng(90547);worst=None;trials=0
    for C in range(3,8):
        R=np.array(list(permutations(range(1,C+1))),dtype=float)
        profiles=[np.linspace(0,3,C-1),np.r_[np.zeros(C-2),3],np.r_[0,np.repeat(3,C-2)]]
        for _ in range(45):
            b=np.sort(np.exp(rng.uniform(-4,3,C-1)))
            if rng.random()<.7:b-=b[0]
            profiles.append(b)
        for b in profiles:
            p=softmax(R@np.r_[0,b]);m=float(p@R[:,0])
            r=np.arange(1,C+1);g=float(softmax(-np.mean(b)*r)@r)
            row=dict(C=C,b=b.tolist(),tag_mean=m,geometric_mean=g,gap=m-g)
            if worst is None or row['gap']<worst['gap']:worst=row
            trials+=1
    return dict(trials=trials,capacity_range=[3,7],smallest_difference=worst,
                note='Floating-point diagnostic, not a proof of the geometric-mean lower bound.')

if __name__=='__main__':
    out=dict(schur_counterexample=exact_schur_counterexample(),geometric_check=quick_geometric_check())
    Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2))
    print(json.dumps(out,indent=2))
