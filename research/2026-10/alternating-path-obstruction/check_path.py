"""Differentiate the two assignment weights along a simultaneous popularity shift."""
from itertools import product
from math import prod


def weight_and_derivative(point, exponents):
    w = prod(t**e for t,e in zip(point,exponents))
    derivative = sum(e*(w//t) for t,e in zip(point,exponents) if e)
    return w, derivative


def contribution(x, y, z, a, b):
    point = (x,y,z)
    u,du = weight_and_derivative(point,(a,0,b))
    v,dv = weight_and_derivative(point,(0,b,a))
    return u*dv-v*du


assert [contribution(2,1,5,a,b) for a,b in ((4,1),(1,4))] == [-20000,18125]
for x,y,z in product(range(1,7), repeat=3):
    expected = 3*z**4*(x**4*y-x*y**4) + z**5*(x**4-4*x**3*y+4*x*y**3-y**4)
    assert contribution(x,y,z,4,1)+contribution(x,y,z,1,4)==expected
print("216 comparisons; the witness contributes -20000 + 18125 = -1875")
