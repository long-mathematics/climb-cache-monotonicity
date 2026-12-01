"""All-exponent Zipf certificates: exact polynomials and Arb prefix signs.

The certificate is sufficient, not necessary. A failed prefix does not disprove
monotonicity. Every computed coefficient is checked; hashes identify the tables.
Requires python-flint==0.9.0. No floating-point sampling enters the certificate.
"""
import argparse
import hashlib
import json
import math
import time
from pathlib import Path

from flint import Ordering, arb, ctx, fmpz_mpoly_ctx


def prime_model(n):
    primes = [p for p in range(2, n + 1)
              if all(p % j for j in range(2, math.isqrt(p) + 1))]
    ring = fmpz_mpoly_ctx.get([f'p{p}' for p in primes], Ordering.lex)
    items = []
    for i in range(1, n + 1):
        q, v = ring.constant(1), i
        for p, x in zip(primes, ring.gens()):
            while v % p == 0:
                q *= x
                v //= p
        items.append(q)
    return primes, ring, items


def partition(items, rows):
    """Item-by-item injection DP; all rows remain labelled, including ties."""
    ring = items[0].context()
    states = [ring.constant(0)] * (1 << len(rows))
    states[0] = ring.constant(1)
    for item in items:
        old, states = states, states.copy()
        powers = [item ** e for e in rows]
        for mask, poly in enumerate(old):
            if not poly:
                continue
            for r, power in enumerate(powers):
                if not mask & (1 << r):
                    states[mask | (1 << r)] += poly * power
    return states[-1]


def construct(n, c):
    assert 1 <= c < n
    primes, ring, items = prime_model(n)
    z = partition(items, tuple(range(1, c + 1)))
    g = partition(items, tuple(range(1, c + 1)) + (1,))
    f = z * sum(items, ring.constant(0))
    k = f - g
    # d/d alpha = -sum(log(p_j) X_j d/dX_j).
    ds = [k * x * g.derivative(j) - g * x * k.derivative(j)
          for j, x in enumerate(ring.gens())]
    return primes, z, f, g, ds


def ordered_coefficients(primes, ds):
    coefficients = {}
    for j, d in enumerate(ds):
        for e, a in d.terms():
            if e not in coefficients:
                coefficients[e] = [0] * len(primes)
            coefficients[e][j] = int(a)
    return sorted((math.prod(p ** k for p, k in zip(primes, e)), a)
                  for e, a in coefficients.items())


def check_prefixes(primes, ordered):
    logs = [arb(p).log() for p in primes]
    cumulative = [0] * len(primes)
    positive = negative = uncertain = zero = 0
    digest = hashlib.sha256()
    first_failure = None
    for m, a in ordered:
        digest.update((str(m) + ':' + ','.join(map(str, a)) + '\n').encode())
        cumulative = [x + y for x, y in zip(cumulative, a)]
        if not any(cumulative):
            zero += 1
            continue
        value = sum((x * l for x, l in zip(cumulative, logs)), arb(0))
        if value > 0:
            positive += 1
        else:
            if value < 0:
                negative += 1
            else:
                uncertain += 1
            if first_failure is None:
                first_failure = {'product': str(m),
                                 'log_prime_coefficients': cumulative.copy(),
                                 'enclosure': str(value)}
    assert not any(cumulative), 'Uniform derivative must vanish exactly'
    return {'derivative_products': len(ordered), 'positive_prefixes': positive,
            'exact_zero_prefixes': zero, 'negative_prefixes': negative,
            'uncertain_prefixes': uncertain, 'first_failure': first_failure,
            'coefficient_sha256': digest.hexdigest(),
            'passed': negative == uncertain == 0 and positive > 0}


def certify(n, c):
    start = time.monotonic()
    primes, z, f, g, ds = construct(n, c)
    result = check_prefixes(primes, ordered_coefficients(primes, ds))
    return {'N': n, 'C': c, 'primes': primes, 'precision_bits': ctx.prec,
            'Z_terms': len(z), 'F_terms': len(f), 'G_terms': len(g),
            **result, 'elapsed_seconds': time.monotonic() - start}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--max-n', type=int, default=10)
    parser.add_argument('--extra', nargs='*', default=[], help='Extra N:C pairs')
    parser.add_argument('--precision', type=int, default=160)
    parser.add_argument('--out', type=Path,
                        default=Path(__file__).parent / 'results/dirichlet.json')
    args = parser.parse_args()
    ctx.prec = args.precision
    pairs = [(n, c) for n in range(2, args.max_n + 1) for c in range(1, n)]
    pairs += [tuple(map(int, pair.split(':'))) for pair in args.extra]
    records = []
    args.out.parent.mkdir(parents=True, exist_ok=True)
    for n, c in dict.fromkeys(pairs):
        record = certify(n, c)
        records.append(record)
        print(json.dumps(record), flush=True)
        args.out.write_text(json.dumps({'records': records}, indent=2) + '\n')
        assert record['passed'], record


if __name__ == '__main__':
    main()
