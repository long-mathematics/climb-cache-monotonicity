"""Replay the December 5 bundle and expand the maximal-support formula exactly."""
import argparse
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, permutations
import json
from math import factorial
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile

from verify_expanded import independent_masses, verify

HERE = Path(__file__).resolve().parent
BUNDLE = HERE / 'CLIMB_Zipf_Certificates_2026-12-05.zip'
SHA = '3008c7d6ef1c07ff7122a2718d6356acefe870f66a2d64e2979d3182c4e2b196'
ROOT = 'climb_zipf_research_2026-12-05/'
BASE = '7ae3c934f1d36e4ff5e536b0338e217347740415'


def maximal(c, cut):
    """Equation (11), grouped into block orbits without using matching scores."""
    m = 2*c+1
    masses = Counter()
    assignments = factorial(cut)*factorial(m-cut)
    for r in range(1, c+1):
        ordinary = [t-1 for t in range(1, c+1) if t != r for _ in range(2)]
        # i is upper and j lower. Allocate the remaining labelled slots,
        # including z, by choosing exactly cut-1 upper slots.
        for selected in combinations(range(m-2), cut-1):
            for i, j, z, coeff in [(r, r-1, 0, r), (r-1, r, 0, -r),
                                   (r, 0, r-1, 1), (0, r, r-1, -1)]:
                up, low = [i], [j]
                for pos, power in enumerate(ordinary + [z]):
                    (up if pos in selected else low).append(power)
                state = tuple(sorted(up, reverse=True) + sorted(low, reverse=True))
                masses[state] += coeff*assignments
    return {state: value for state, value in masses.items() if value}


def mass_hash(masses, cut):
    # Original generator orders first by upper degree, then reverse lex.
    h = sha256()
    for e in sorted(masses, key=lambda e: (sum(e[:cut]), tuple(-i for i in e))):
        h.update((','.join(map(str, e)) + ':' + str(masses[e]) + '\n').encode())
    return h.hexdigest()


def mixed_covariance():
    # Direct enumeration of the six ordered placements in equation (29).
    p = [27, Fraction(27, 8), 1]
    placements = [(p[i]*p[j]**2, int(2 in (i, j)), (i == 0)+2*(j == 0))
                  for i, j in permutations(range(3), 2)]
    z = sum(w for w, _, _ in placements)
    cov = (sum(w*a*b for w, a, b in placements)/z
           - sum(w*a for w, a, _ in placements)*sum(w*b for w, _, b in placements)/z**2)
    assert cov == Fraction(5589, 868624)
    return str(cov)


def audit(probes):
    assert sha256(BUNDLE.read_bytes()).hexdigest() == SHA
    cases = [(m, k) for m in range(7, 13) for k in range(1, m)]
    counts = Counter()
    records = []
    with ZipFile(BUNDLE) as archive, TemporaryDirectory() as tmp:
        names = archive.namelist()
        assert len(names) == len(set(names)) and archive.testzip() is None
        witness_dir = ROOT + 'witnesses/'
        manifest = json.loads(archive.read(witness_dir + 'capacity6-master-manifest.json'))
        assert manifest['baseline_commit'] == BASE
        assert manifest['capacity'] == 6 and manifest['finite_certificates'] == len(cases)
        assert manifest['analytic_maximal_support'] == 13
        assert manifest['analytic_maximal_support_cuts'] == 12
        assert manifest['proper_primitive_kernels_at_capacity6'] == 63
        files = {witness_dir + f'expanded-6-{m}-{k}.json' for m, k in cases}
        assert files == {n for n in names if n.startswith(witness_dir + 'expanded-')}
        saved = json.loads(archive.read(ROOT + 'verification-capacity6.json'))
        assert len(saved) == len(manifest['records']) == len(cases)
        for (m, k), entry, prior in zip(cases, manifest['records'], saved):
            name = f'expanded-6-{m}-{k}.json'
            assert name == entry['file']
            data = archive.read(witness_dir + name)
            assert sha256(data).hexdigest() == entry['file_sha256']
            assert all(entry[key] == value for key, value in json.loads(data)['result'].items())
            path = Path(tmp) / name
            path.write_bytes(data)
            result = verify(path, probes)
            path.unlink()
            assert (result['capacity'], result['support'], result['cut']) == (6, m, k)
            assert {key: v for key, v in result.items()
                    if key != 'independent_placement_points'} == prior
            assert mass_hash(independent_masses(6, m, k), k) == entry['mass_sha256']
            edges = result['edge_counts']
            assert edges['cross_block'] == entry['cross_transfers'] > 0
            assert edges.get('upper_balance', 0) + edges.get('lower_balance', 0) == entry['balancing_transfers']
            counts.update(edges)
            records.append(result)
            print(f'm={m}, cut={k} passed', flush=True)
        assert counts == dict(cross_block=2001580, lower_balance=147762, upper_balance=98443)
        assert sum(counts.values()) == manifest['positive_transfers']
        assert counts['cross_block'] == manifest['cross_transfers']
        assert sum(counts.values())-counts['cross_block'] == manifest['balancing_transfers']
        for probe in json.loads(archive.read(ROOT + 'support/verification-portable-probes.json')):
            if probes:
                assert probe in records
    analytic = []
    for k in range(1, 13):
        rhs = maximal(6, k)
        assert rhs and rhs == independent_masses(6, 13, k)
        analytic.append(dict(cut=k, nonzero_masses=len(rhs), mass_sha256=mass_hash(rhs, k)))
    return dict(bundle_sha256=SHA, edge_counts=dict(counts), total_transfers=sum(counts.values()),
                nonzero_masses=sum(x['nonzero_masses'] for x in records),
                placement_points=sum(x.get('independent_placement_points', 0) for x in records),
                mixed_covariance=mixed_covariance(), support_13=analytic, witnesses=records)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--probes', action='store_true', help='Compare every witness at two exact points')
    parser.add_argument('--out', type=Path)
    args = parser.parse_args()
    report = audit(args.probes)
    if args.out:
        args.out.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({k: v for k, v in report.items() if k not in ('witnesses', 'support_13')}))
    print('All 51 witnesses and all 12 maximal-support identities passed.')
