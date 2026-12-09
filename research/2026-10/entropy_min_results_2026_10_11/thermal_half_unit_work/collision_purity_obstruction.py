"""Exact rational collision-purity covariance reversal at C=7."""
from fractions import Fraction
from math import factorial

C = 7
y = Fraction(10, 11)
z = [y**r for r in range(1, C+1)]
T = sum(z)
T2 = sum(v*v for v in z)
q = [v*(T-v)/(T*T-T2) for v in z]
K = [(T2-v*v)/((T-v)**2*factorial(C-2)) for v in z]
mean = sum((r+1)*q[r] for r in range(C))
covariance = sum(q[r]*(r+1-mean)*K[r] for r in range(C))
expected = -Fraction(3029773202033278791815724569957666213,
                     21499712736814374311526698091542752023140088)
assert sum(q) == 1
assert covariance == expected and covariance < 0
print("Exact covariance:", covariance)
print("Approximate covariance:", float(covariance))
