"""Rigorous enclosures of the two failed generalizations in Section 5."""
from itertools import permutations

from flint import arb, ctx


def gradient(fields, ranks):
    # Evaluate E[R_1] + Cov(R_1, S) without numerical differentiation.
    rows = [(perm[0], sum(x*r for x, r in zip(fields, perm)))
            for perm in permutations(ranks)]
    rows = [(r, s, arb(s).exp()) for r, s in rows]
    z = sum(w for _, _, w in rows)
    mean = sum(s*w for _, s, w in rows) / z
    return sum(r*w*(1+s-mean) for r, s, w in rows) / z


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    ctx.prec = 200
    spread = gradient([-6, 1, -1], [1, 2, 3])
    tied = gradient([-6, 0, 0], [1, 2, 3])
    uneven = gradient([0, arb(1)/6], [1, 13])
    assert 977 < 1000*spread < 978
    assert 987 < 1000*tied < 988
    assert uneven < 0
    print('Spread:', spread, '\nTied:', tied, '\nUneven ranks:', uneven)
