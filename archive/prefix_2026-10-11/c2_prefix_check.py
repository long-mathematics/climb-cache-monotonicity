"""Symbolic identities and exact direct-state checks for the C=2 proof."""
from itertools import combinations, combinations_with_replacement, permutations
from pathlib import Path
import json
import sympy as sp


def symbolic_checks():
    s, P2, P3, P4, t = sp.symbols("s P2 P3 P4 t")
    F = s * P3 + P2 ** 2 - 2 * P4
    G = s ** 2 * P2 - s * P3
    delta = lambda f: sum(sp.diff(f, z) * dz for z, dz in
                          [(s, t), (P2, 2*t**2), (P3, 3*t**3), (P4, 4*t**4)])
    A = (F + G) * P3 - 2 * F * s * P2
    B = 4 * G * P2 - 2 * F * s**2
    Q = A + B*t + 3*s*(F+G)*t**2 - 8*G*t**3
    assert sp.expand(G*delta(F) - F*delta(G) - t*Q) == 0
    assert sp.expand(s*P2*F - P3*G - s*(P2**3-2*P2*P4+P3**2)) == 0
    x, y, z = sp.symbols("x y z")
    Z3 = x*x*(y+z) + x*(y*y+z*z) + y*z*(y+z)
    factored = (y+z)*(x*((x*x-y*y)+(x*x-z*z)) + y*z*((x-y)+(x-z)))
    assert sp.expand((2*x-y-z)*Z3-x*x*(y-z)**2-factored) == 0
    return 3


def check_profile(p):
    N, s = len(p), sum(p)
    P2, P3, P4 = [sum(x**k for x in p) for k in [2, 3, 4]]
    Z = J = 0
    DZ = [0]*N
    DJ = [0]*N
    for i, j in permutations(range(N), 2):
        weight, reward = p[i]**2*p[j], p[i]+p[j]
        Z += weight
        J += weight*reward
        for label, exponent in [(i, 2), (j, 1)]:
            DZ[label] += weight*exponent
            DJ[label] += weight*(reward*exponent+p[label])
    assert Z == s*P2-P3
    assert J == s*P3+P2**2-2*P4
    G, F = s*Z, J
    direct = [DJ[i]*G - J*(p[i]*Z+s*DZ[i]) for i in range(N)]
    A = (F+G)*P3 - 2*F*s*P2
    B = 4*G*P2 - 2*F*s*s
    cubic = [x*(A+B*x+3*s*(F+G)*x*x-8*G*x**3) for x in p]
    assert direct == cubic
    assert A < 0
    assert sum(direct) == 0
    prefix = [sum(direct[:h]) for h in range(1, N)]
    nonconstant = p[0] != p[-1]
    if N == 2 or not nonconstant:
        assert not any(direct)
    else:
        assert all(x > 0 for x in prefix)
        signs = [1 if x > 0 else (-1 if x < 0 else 0) for x in direct]
        assert signs == sorted(signs, reverse=True)
        x = p[0]
        lower0 = lower1 = 0
        for y, z in combinations(p[1:], 2):
            lower0 += x*y*z*(Z*(2*x-y-z)*(x+y+z)-s*x*x*(y-z)**2)
            lower1 += s*x*y*z*(y+z)*(x*((x*x-y*y)+(x*x-z*z))+y*z*(2*x-y-z))
        assert direct[0] >= lower0 >= lower1 > 0
    return len(prefix)


def main():
    identities = symbolic_checks()
    count = prefix_count = 0
    for N in range(2, 9):
        for small in combinations_with_replacement([1, 2, 3, 5], N):
            p = tuple(reversed(small))
            prefix_count += check_profile(p)
            count += 1
    for p in [(1000000,700,150,10,2,1), (1000000,1,1),
              (1000000,999999,1), (1000000,1000000,1,1),
              (100,10,1), (100,100,10,10,1,1)]:
        prefix_count += check_profile(p)
        count += 1
    result = {"status": "all symbolic identities and exact state-enumeration checks passed",
              "symbolic_identities": identities,
              "profiles": count,
              "prefix_derivatives": prefix_count,
              "N_range": [2, 8],
              "checks": ["partition and hit numerator", "common cubic identity",
                         "negative cubic constant", "homogeneous derivative sum",
                         "strict prefix signs and single sign change",
                         "both exact largest-coordinate lower bounds",
                         "uniform and full-cache boundaries"]}
    path = Path(__file__).with_name("c2_prefix_checks.json")
    path.write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
