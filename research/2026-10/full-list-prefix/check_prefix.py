"""Recreate the requested-rank numerators from all six orders."""
from itertools import permutations
from math import prod
import sympy as sp

x = sp.symbols("x1:4")
g = sp.symbols("g1:4")
gap = {x[i]:sum(g[i:]) for i in range(3)}
ranks = [sum(prod(order[i]**(2-i) for i in range(3))*order[r] for order in permutations(x)) for r in range(3)]
total = sum(ranks)
for c in (1,2):
    hit=sum(ranks[:c])
    for m in (1,2):
        def derivative(v):
            return sum(t*v.diff(t) for t in x[:m])
        numerator=derivative(hit)*total-hit*derivative(total)
        coefficients=sp.Poly(numerator.subs(gap),*g).coeffs()
        assert all(t>=0 for t in coefficients)
        if c==2:
            a,b,z=x
            factor=(a*a-b*z)*(b+z) if m==1 else (a+b)*(a*b-z*z)
            assert sp.expand(numerator-2*a*b*z*factor*sum(x)**2)==0


def slot_count(order, rank):
    return sum((3-i+(i==rank)) for i,item in enumerate(order,1) if item==1)


assert [slot_count(p,r) for p,r in (((2,1,3),1),((1,2,3),2),((1,2,3),1),((2,1,3),2))]==[1,2,3,2]
before=(slot_count((2,3,1),1),slot_count((1,2,3),2))
after=(before[0]+1,before[1]-1)
assert before==(0,2) and after==(1,1)
print("Four ordered-gap expansions, two exact factors and two failed reflections")
