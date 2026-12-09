"""Independent exact rational check of the C=7 polynomial obstruction.

This refutes only the auxiliary bound Q >= 0 obtained by dropping
favorable covariance terms. It does not refute the thermal inequality.
No numerical package is required. Run: python3 verify_obstruction.py
"""
from collections import defaultdict
from fractions import Fraction
from itertools import permutations
from pathlib import Path
import json


def verify():
    v=(5,8,8,8,9,12,20)
    c=len(v)
    z=0
    first=0
    hist=[defaultdict(int) for _ in range(c-1)]
    for r in permutations(range(1,c+1)):
        weight=1
        for value,rank in zip(v,r):
            weight*=value**(2*rank)
        z+=weight
        first+=weight*r[0]
        for k in range(1,c):
            height=sum(r[k:])-(c-k)*(c-k+1)//2
            hist[k-1][(r[0],height)]+=weight

    numerator=Fraction((2*first-z)*z)
    for k,h in enumerate(hist):
        # Unlike the discovery implementation's prefix-sum calculation,
        # this directly sums all negative pairs of histogram cells.
        negative=sum(
            (r-s)*(t-u)*wr*ws
            for (r,t),wr in h.items()
            for (s,u),ws in h.items()
            if (r-s)*(t-u)<0
        )
        factor=Fraction(v[k+1],v[k])-Fraction(v[k],v[k+1])
        numerator+=factor*negative

    q=numerator/(z*z)
    expected=Fraction(
        -2811774980753680070330994040466316942793584575526041708075,
        665556342180518098606495122464273505379330087086272889618084
    )
    assert q==expected
    lower=Fraction(-422469865067,10**14)
    upper=Fraction(-422469865066,10**14)
    assert lower<q<upper<0
    return {
        "item_square_roots":v,
        "item_weights":[x*x for x in v],
        "tag":1,
        "normalized_Q_numerator":str(q.numerator),
        "normalized_Q_denominator":str(q.denominator),
        "exact_enclosure":[str(lower),str(upper)],
        "normalized_Q_decimal_for_orientation":float(q),
        "mean_rank_numerator":str(first),
        "mean_rank_denominator":str(z),
        "scope":"Counterexample to the auxiliary polynomial lower bound only."
    }


if __name__=="__main__":
    result=verify()
    print(json.dumps(result,indent=2))
    Path(__file__).with_name("independent_obstruction_results.json").write_text(
        json.dumps(result,indent=2)+"\n"
    )
