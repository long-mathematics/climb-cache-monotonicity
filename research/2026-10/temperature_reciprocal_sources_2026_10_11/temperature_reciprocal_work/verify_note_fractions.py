"""Exact rational audit of the main note's C4 and fixed-background examples."""
from fractions import Fraction as F
from pathlib import Path
import json

def main():
    x=4
    Z=[sum(x**s for s in range(1,5) if s!=r) for r in range(1,5)]
    E=[sum(s*x**s for s in range(1,5) if s!=r) for r in range(1,5)]
    local_derivative=2*F(E[1],Z[1])-F(E[0],Z[0])-F(E[2],Z[2])
    assert local_derivative==F(-313,13041)<0
    local_ratio=F(Z[1]**2,Z[0]*Z[2])
    assert local_ratio==F(729,644)>1
    w=[F(196,535),F(169,535),F(121,535),F(49,535)]
    v=[F(28,85),F(27,85),F(23,85),F(7,85)]
    gaps=[sum(min(r,k)*(v[r-1]-w[r-1]) for r in range(1,5)) for k in [2,3,4]]
    assert gaps==[F(336,9095),F(656,9095),F(572,9095)]
    assert v[-1]<w[-1]
    finite_ratio=local_ratio/F(26**2,28*22)**2
    assert finite_ratio==F(617463,656903)<1
    c=F(101,20);s=F(99,20)
    numerator=200*c+2*c*c-1;denominator=100+101*c
    fixed_ratio=numerator/denominator
    fixed_derivative=2*s*((200+4*c)/numerator-101/denominator)
    assert fixed_ratio==F(70667,40670)
    assert fixed_derivative==F(119999022,287402689)>0
    upper=fixed_derivative*F(5,2)
    lower=4*(fixed_ratio-1)/(fixed_ratio+1)
    assert upper==F(299997555,287402689)<F(119988,111337)==lower
    out=dict(local_defect_exponential=str(local_ratio),
             local_derivative_over_log4=str(local_derivative),
             capped_mean_differences=list(map(str,gaps)),
             finite_defect_exponential=str(finite_ratio),
             fixed_background_ratio=str(fixed_ratio),
             fixed_derivative_over_log10=str(fixed_derivative),
             fixed_derivative_upper_bound=str(upper),
             fixed_defect_lower_bound=str(lower),
             note='All quantities checked using exact rational arithmetic; log bounds are proved in the note.')
    Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2))
    print('All main-note rational examples verified exactly.')

if __name__=='__main__':main()
