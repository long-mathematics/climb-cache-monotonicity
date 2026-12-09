"""Exact independent checks of the two explicit entropy obstructions."""
from fractions import Fraction as F
from itertools import permutations
from math import factorial
import json


def cubic_from_conditional_moments(b, alpha):
    """Expand finite conditional sums, without using the closed coefficient."""
    c = len(b) + 1
    rows = []
    for r in range(1, c + 1):
        ranks = [s for s in range(1, c + 1) if s != r]
        es = [sum(x*y for x, y in zip(b, p)) for p in permutations(ranks)]
        e1, e2, e3 = [F(sum(e**k for e in es), factorial(c-1))
                      for k in (1, 2, 3)]
        k2 = e2-e1**2
        k3 = e3-3*e1*e2+2*e1**3
        rows.append((e1, -alpha*k2/2, -alpha*(alpha+1)*k3/6))
    ebar = sum(x[0] for x in rows)/c
    mid = F(c+1, 2)
    dq = [(x[0]-ebar)/c for x in rows]
    dm = sum((i+1)*p for i, p in enumerate(dq))
    return (sum((i+1-mid)*x[2] for i, x in enumerate(rows))/c
            + sum((i+1-mid)*p*x[1] for i, (p, x) in enumerate(zip(dq, rows)))
            - dm*sum(x[1] for x in rows)/c)


def main():
    b = (0, 1, 1, 1, 1, 1)
    shannon = cubic_from_conditional_moments(b, F(1))
    renyi2 = cubic_from_conditional_moments(b, F(2))
    assert shannon == -F(91, 324)
    assert renyi2 == F(7, 54)

    ranks = (1, 2, 4)
    weights = {r: 2**r for r in ranks}
    total = 2*sum(weights.values())
    q = [F(sum(weights[s] for s in ranks if s != r), total) for r in ranks]
    assert q == [F(5, 11), F(9, 22), F(3, 22)]
    mean = sum(r*p for r, p in zip(ranks, q))
    assert mean == F(20, 11)
    # H entries in the basis (log2, log3, log5), obtained from two weights.
    hlog = [(-F(8, 5), F(0), F(1)),
            (-F(8, 3), F(2), F(0)),
            (-F(2, 3), F(1), F(0))]
    coeff = [sum(p*(r-mean)*h[k] for p, r, h in zip(q, ranks, hlog))
             for k in range(3)]
    assert coeff == [F(24, 121), F(54, 121), -F(45, 121)]
    assert 2**8*3**18 > 5**15
    result = {
        "C7_shannon_cubic": str(shannon),
        "C7_renyi2_cubic": str(renyi2),
        "nonconsecutive_q": list(map(str, q)),
        "nonconsecutive_mean": str(mean),
        "covariance_log2_log3_log5_coefficients": list(map(str, coeff)),
        "positive_integer_comparison": [2**8*3**18, 5**15],
        "status": "all exact Fraction / integer checks passed",
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
