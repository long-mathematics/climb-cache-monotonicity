"""Independent exact all-N audit of the C=2,3,4,5 radial certificates.

Uses partial matchings of slots in injective monomial sums, with exact
integer/Fraction arithmetic. No power sums, optimizer, or sampled x values.
Run from any directory: python /path/to/verify_independent.py
"""
from pathlib import Path
from collections import defaultdict
from fractions import Fraction as F
import json
from orbit_algebra import core, plus, multfac, maj

HERE = Path(__file__).resolve().parent


def c2_data():
    pairs = [
        [(2, '52', '322'), (6, '43', '322')],
        [(1, '421', '4111'), (2, '331', '3211'),
         (1, '511', '2221'), (3, '421', '2221'), (6, '322', '2221')],
        [(1, '3211', '22111'), (2, '31111', '22111'), (2, '2221', '22111')],
    ]
    blocks = []
    for j, rows in enumerate(pairs):
        cert = [(str(c), list(map(int, a)), list(map(int, b))) for c, a, b in rows]
        terms = defaultdict(F)
        for c, a, b in cert:
            terms[tuple(a)] += F(c)
            terms[tuple(b)] -= F(c)
        blocks.append({'j': j, 'certificate': cert,
                       'terms': [(list(l), str(c)) for l, c in terms.items() if c]})
    return {'C': 2, 'blocks': blocks}


def verify(c):
    if c == 2:
        data = c2_data()
    else:
        name = f'c{c}_complete_radial_certificate.json' if c == 5 else f'c{c}_radial_certificate.json'
        data = json.loads((HERE / name).read_text())
    q = core(c)
    if 'monomial_terms' in data:
        reference = {tuple(l): (F(a, multfac(l)), F(b, multfac(l)))
                     for l, a, b in data['monomial_terms'] if a or b}
        assert q == reference, ('stationary-derivative polynomial mismatch', c)
    reconstruction = {}
    pairs = squares = 0
    for block in data['blocks']:
        j = block['j']
        terms = defaultdict(F)
        for coefficient, a, b in block['certificate']:
            coefficient = F(coefficient)
            a, b = tuple(a), tuple(b)
            assert coefficient > 0 and a != b and maj(a, b)
            terms[a] += coefficient
            terms[b] -= coefficient
            pairs += 1
        for a, b, mu in block.get('midpoint_terms', []):
            a, b, mu = tuple(a), tuple(b), tuple(mu)
            assert len(a) == len(b) == len(mu)
            assert sum(a) == sum(b) == sum(mu)
            assert all(x + y == 2*z for x, y, z in zip(a, b, mu))
            nu = tuple(min(x, y) for x, y in zip(a, b))
            da = tuple(x-y for x, y in zip(a, nu))
            db = tuple(x-y for x, y in zip(b, nu))
            assert da.count(2) == db.count(2) == 1
            assert set(da) <= {0, 2} and set(db) <= {0, 2}
            terms[a] += 1
            terms[b] += 1
            terms[mu] -= 2
            squares += 1
        terms = {l: v for l, v in terms.items() if v}
        assert terms == {tuple(l): F(v) for l, v in block['terms'] if F(v)}
        for l, v in terms.items():
            assert len(l) in (c+j, c+j+1)
            # M_l = I_l/(N)_len(l). Thus multiplication by
            # (N)_(C+1+j) is either N-len(l) or 1.
            term = (v, -len(l)*v) if len(l) == c+j else (F(0), v)
            reconstruction = plus(reconstruction, {l: term})
    assert reconstruction == q, ('all-N normalized reconstruction mismatch', c)
    assert data['blocks'][0]['certificate'], 'Strictness requires a positive block-zero comparison.'
    print(f'C={c}: independent all-N audit PASS; {len(q)} orbit terms, '
          f'{pairs} Muirhead differences, {squares} averaged squares.', flush=True)


if __name__ == '__main__':
    for capacity in (2, 3, 4, 5):
        verify(capacity)
