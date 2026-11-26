"""Exact direct-injection checks of both all-N prefix-family identities."""
from fractions import Fraction as F
from itertools import permutations
from math import factorial
from pathlib import Path
import json


def elementary(values):
    e = [F(1)]+[F(0)]*len(values)
    for j, value in enumerate(values):
        for k in range(j+1, 0, -1):
            e[k] += value*e[k-1]
    return e


def minors(w, i, j, rank):
    e = elementary([value for k, value in enumerate(w) if k not in (i,j)])
    get = lambda k: e[k] if 0 <= k < len(e) else F(0)
    return get(rank), get(rank)**2-get(rank-1)*get(rank+1)


def direct(p, b):
    N, s = len(p), sum(p)
    I = J = 0
    dI, dJ = [0]*N, [0]*N
    for phi in permutations(range(N), len(b)):
        weight = 1
        for label, exponent in zip(phi, b):
            weight *= p[label]**exponent
        reward = sum(p[label] for label in phi)
        I += weight
        J += weight*reward
        for label, exponent in zip(phi, b):
            dI[label] += exponent*weight
            dJ[label] += weight*(exponent*reward+p[label])
    G = s*I
    numerators = [dJ[i]*G-J*(p[i]*I+s*dI[i]) for i in range(N)]
    assert sum(numerators) == 0
    return [F(sum(numerators[:h]), G*G) for h in range(N+1)]


equal_profiles = equal_prefixes = two_profiles = two_prefixes = 0
for N in range(2, 7):
    for C in range(1, N+1):
        p = tuple([5,3,2,1,1,1][:N])
        for d in [1,2,4]:
            derivatives = direct(p, [d]*C)
            w = [F(x**d) for x in p]
            Z, s = elementary(w)[C], sum(p)
            for h in range(N+1):
                request = response = F(0)
                for i in range(h):
                    for j in range(h,N):
                        E,Q = minors(w,i,j,C-1)
                        request += p[i]*p[j]*(w[i]-w[j])*E
                        response += (p[i]-p[j])*w[i]*w[j]*Q
                predicted = (Z*request+d*s*response)/(s*Z)**2
                assert derivatives[h] == predicted
                assert predicted >= 0
                equal_prefixes += 1
            equal_profiles += 1
        profiles = set([tuple(range(1,C+1)), (1,)*(C-1)+(7,)])
        for b in profiles:
            for h in range(1,N):
                u,v = 5,2
                p = (u,)*h+(v,)*(N-h)
                derivatives = direct(p,b)
                w = [F(u,v)**br for br in b]+[F(1)]*(N-C)
                Z,s = elementary(w)[h],sum(p)
                request = response = F(0)
                for i in range(C):
                    for j in range(C,N):
                        E,Q = minors(w,i,j,h-1)
                        request += (w[i]-1)*E
                        response += b[i]*w[i]*Q
                predicted = u*v*request/(s*s*Z)+(u-v)*response/(s*Z*Z)
                assert derivatives[h] == predicted
                for m in range(N+1):
                    factor = F(m,h) if m <= h else F(N-m,N-h)
                    assert derivatives[m] == factor*predicted
                    assert derivatives[m] >= 0
                    two_prefixes += 1
                two_profiles += 1

result = {"status":"all exact direct-injection identity checks passed",
          "N_range":[2,6],
          "equal_exponent_profiles":equal_profiles,
          "equal_exponent_prefixes":equal_prefixes,
          "two_level_profiles":two_profiles,
          "two_level_prefixes":two_prefixes,
          "includes_full_cache_and_zero_total_prefix_boundaries":True}
path = Path(__file__).with_name("prefix_families_checks.json")
path.write_text(json.dumps(result,indent=2)+"\n")
print(json.dumps(result,indent=2))
