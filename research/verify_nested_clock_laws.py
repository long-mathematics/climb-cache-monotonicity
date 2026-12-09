"""Verify section 3 by exact enumeration for nested initial segments of up to six labels."""
from fractions import Fraction
from itertools import combinations_with_replacement, product
from math import prod
families=0
for capacity in range(1,6):
    for sizes in combinations_with_replacement(range(1,7),capacity):
        if any(size<j for j,size in enumerate(sizes,1)):
            continue
        good=sum(len(set(x))==capacity for x in product(*(range(a) for a in sizes)))
        total=prod(sizes)
        event=prod(Fraction(a-j,a) for j,a in enumerate(sizes))
        assert Fraction(good,total)==event
        # P=Q conditioned on the injection event. The log likelihood ratio is log(1/event).
        likelihood=Fraction(total,good)
        assert likelihood==1/event
        tv=(good*(Fraction(1,good)-Fraction(1,total))+Fraction(total-good,total))/2
        assert tv==1-event
        families+=1
print("PASS:",families,"nested families, event probabilities, TV and likelihood ratios")
