"""Portable expanded-flow audit; Python standard library only.

No flow solver or kernel-generator code is imported. The mass construction
below independently counts labelled red/blue overlap matchings, and sums over
subsets of components assigned to the upper block before attaching labels.

Mathematical baseline: Christopher D. Long, CLIMB cache monotonicity,
long-mathematics/climb-cache-monotonicity, commit
7ae3c934f1d36e4ff5e536b0338e217347740415, scripts/certify.py and the
labelled-placement definitions in paper/climb_cache_monotonicity.tex.

The enumeration here reverses the matching construction and computes orbit
masses directly, rather than using the generator's per-exponent factorial
scores. Optional independent point probes start from labelled placements.
"""
import argparse
from collections import Counter, defaultdict
from functools import lru_cache
import hashlib
from itertools import combinations, permutations
import json
from math import comb, factorial, prod
from pathlib import Path


if not __debug__:
    raise RuntimeError("Proof checks require Python assertions. Remove -O or PYTHONOPTIMIZE.")


@lru_cache(None)
def raw_shape_scores(capacity, support):
    """Sum unnormalized component scores over each labelled overlap pattern."""
    overlap = 2*capacity + 1 - support
    assert 0 <= overlap <= capacity
    blue = tuple(range(1, capacity+1)) + (1,)
    grouped = defaultdict(Counter)
    for increment in range(capacity):
        red = list(range(1, capacity+1))
        red[increment] += 1
        # Blue subset first, then an ordered assignment of distinct red rows.
        for blue_rows in combinations(range(capacity+1), overlap):
            blue_set = frozenset(blue_rows)
            for red_rows in permutations(range(capacity), overlap):
                red_to_blue = dict(zip(red_rows, blue_rows))
                components = []
                for r, red_power in enumerate(red):
                    if r in red_to_blue:
                        blue_power = blue[red_to_blue[r]]
                        components.append((red_power+blue_power-1, red_power-blue_power))
                    else:
                        components.append((red_power-1, red_power))
                components.extend((blue_power-1, -blue_power)
                                  for b, blue_power in enumerate(blue) if b not in blue_set)
                assert len(components) == support
                shape = tuple(sorted((power for power, _ in components), reverse=True))
                for power, score in components:
                    grouped[shape][power] += score
    return {shape: dict(scores) for shape, scores in grouped.items() if any(scores.values())}


def upper_counts(counts, needed):
    """Choose how many components of each exponent go to the upper block."""
    powers = sorted(counts, reverse=True)
    def visit(position, left, chosen):
        if position == len(powers):
            if left == 0:
                yield tuple(chosen)
            return
        count = counts[powers[position]]
        for number in range(min(count, left)+1):
            yield from visit(position+1, left-number, chosen+[number])
    return powers, visit(0, needed, [])


def independent_masses(capacity, support, cut):
    result = {}
    label_factor = factorial(cut)*factorial(support-cut)
    for shape, scores in raw_shape_scores(capacity, support).items():
        counts = Counter(shape)
        assert sum(scores.values()) == 0
        powers, choices = upper_counts(counts, cut)
        for chosen in choices:
            ways = [comb(counts[power], count) for power, count in zip(powers, chosen)]
            total_ways = prod(ways)
            score_sum = 0
            # Sum the score of every chosen component over all upper subsets.
            # A specific component of power t is chosen C(n_t-1,k_t-1) times.
            for power, count, factor in zip(powers, chosen, ways):
                if count:
                    score_sum += (scores.get(power, 0)*comb(counts[power]-1, count-1)
                                  *(total_ways//factor))
            mass = label_factor*score_sum
            if mass:
                upper = tuple(power for power, count in zip(powers, chosen) for _ in range(count))
                lower = tuple(power for power, count in zip(powers, chosen)
                              for _ in range(counts[power]-count))
                result[upper+lower] = mass
    assert sum(result.values()) == 0
    return result


@lru_cache(None)
def labelled_permanent(values, exponents):
    """Sum over all bijections, retaining labels on repeated-exponent rows."""
    table = {0: 1}
    for exponent in exponents:
        update = defaultdict(int)
        for used, weight in table.items():
            for index, value in enumerate(values):
                bit = 1 << index
                if not used & bit:
                    update[used | bit] += weight*value**exponent
        table = update
    return table[(1 << len(values))-1]


def orbit_eval(capacity, support, cut, values):
    denominator = factorial(cut)*factorial(support-cut)
    result = 0
    for state, mass in independent_masses(capacity, support, cut).items():
        assert mass % denominator == 0
        result += ((mass//denominator)
                   *labelled_permanent(tuple(values[:cut]), state[:cut])
                   *labelled_permanent(tuple(values[cut:]), state[cut:]))
    return result


def placement_table(rows, values, cut):
    """Exact partition and upper Euler derivative, grouped by occupied labels."""
    table = {0: (1, 0)}
    for exponent in rows:
        update = defaultdict(lambda: [0, 0])
        for used, (weight, derivative) in table.items():
            for index, value in enumerate(values):
                bit = 1 << index
                if not used & bit:
                    factor = value**exponent
                    row_score = exponent if index < cut else 0
                    term = update[used | bit]
                    term[0] += weight*factor
                    term[1] += (derivative+row_score*weight)*factor
        table = update
    return table


def direct_eval(capacity, support, cut, values):
    rows = tuple(range(1, capacity+1))
    miss = placement_table(rows+(1,), values, cut)
    hit = defaultdict(lambda: [0, 0])
    for increment in range(capacity):
        bumped = list(rows)
        bumped[increment] += 1
        for used, (weight, derivative) in placement_table(bumped, values, cut).items():
            hit[used][0] += weight
            hit[used][1] += derivative
    full = (1 << support)-1
    overlap = 2*capacity+1-support
    answer = 0
    for used, (weight, derivative) in hit.items():
        selected = [index for index in range(support) if used & (1 << index)]
        for shared in combinations(selected, overlap):
            other = (full ^ used) | sum(1 << index for index in shared)
            miss_weight, miss_derivative = miss[other]
            answer += derivative*miss_weight-weight*miss_derivative
    denominator = prod(values)
    assert answer % denominator == 0
    return answer//denominator


def edge_type(u, v, cut):
    """Recognize moves via exact multiset differences, not solver transitions."""
    a, b = Counter(u[:cut]), Counter(u[cut:])
    c, d = Counter(v[:cut]), Counter(v[cut:])
    upper_loss, upper_gain = list((a-c).elements()), list((c-a).elements())
    lower_loss, lower_gain = list((b-d).elements()), list((d-b).elements())
    if (len(upper_loss) == len(upper_gain) == len(lower_loss) == len(lower_gain) == 1
            and upper_loss[0] == upper_gain[0] + 1
            and lower_loss[0] + 1 == lower_gain[0]):
        return 'cross_block'
    for label, loss, gain, unchanged in [
        ('upper_balance', upper_loss, upper_gain, b == d),
        ('lower_balance', lower_loss, lower_gain, a == c),
    ]:
        if unchanged and len(loss) == len(gain) == 2:
            hi, lo = max(loss), min(loss)
            if hi >= lo + 2 and sorted(gain) == sorted([hi-1, lo+1]):
                return label
    raise AssertionError(('invalid expanded edge', u, v))


def verify(path, probes=False):
    document = json.loads(path.read_text())
    record = document['result']
    c, n, cut = (record[k] for k in ['capacity', 'support', 'cut'])
    assert all(type(i) is int for i in (c, n, cut))
    assert 1 <= c < n <= 2*c and 1 <= cut < n
    expected_degree = c*(c+1)+2-n
    assert record['degree'] == expected_degree
    masses = independent_masses(c, n, cut)
    balances = defaultdict(int)
    counts = Counter()
    for u, v, amount in document['witness']:
        assert type(amount) is int and amount > 0
        u, v = tuple(u), tuple(v)
        for state in (u, v):
            assert len(state) == n
            assert all(type(e) is int and e >= 0 for e in state)
            assert sum(state) == expected_degree
            assert state[:cut] == tuple(sorted(state[:cut], reverse=True))
            assert state[cut:] == tuple(sorted(state[cut:], reverse=True))
        counts[edge_type(u, v, cut)] += 1
        balances[u] += amount
        balances[v] -= amount
    assert {u: mass for u, mass in balances.items() if mass} == masses
    required = sum(mass for mass in masses.values() if mass > 0)
    assert required == record['flow'] == record['required_flow']
    assert record['passed'] and record['deficit'] == 0
    assert len(document['witness']) == record['positive_transfers']
    if n == c+1:
        assert counts['cross_block'] > 0, 'Minimal-support strictness requires a cross edge'
    result = dict(capacity=c, support=n, cut=cut, positive_transfers=sum(counts.values()),
                  edge_counts=dict(counts), nonzero_masses=len(masses),
                  positive_mass=required, exact_balances=True,
                  witness_sha256=hashlib.sha256(path.read_bytes()).hexdigest())
    if probes:
        values = [list(range(n, 0, -1)), [2**(n-i) for i in range(n)]]
        for p in values:
            orbit = orbit_eval(c, n, cut, p)
            placement = direct_eval(c, n, cut, p)
            assert orbit == placement and orbit > 0
            labelled_permanent.cache_clear()
        result['independent_placement_points'] = len(values)
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('witness', type=Path, nargs='+')
    parser.add_argument('--probes', action='store_true')
    parser.add_argument('--require-capacity', type=int,
                        help='Require all cuts and all nonmaximal supports for this capacity')
    parser.add_argument('--out', type=Path)
    args = parser.parse_args()
    results = []
    for path in args.witness:
        result = verify(path, args.probes)
        results.append(result)
        print(json.dumps(result), flush=True)
    if args.require_capacity is not None:
        c = args.require_capacity
        expected = {(c, support, cut) for support in range(c+1, 2*c+1)
                    for cut in range(1, support)}
        actual = {(r['capacity'], r['support'], r['cut']) for r in results}
        assert len(results) == len(expected) and actual == expected, ('coverage mismatch', expected-actual, actual-expected)
    if args.out:
        args.out.write_text(json.dumps(results, indent=2) + '\n')
