"""Recompute case counts, overlap, and duplicate-hash checks from saved JSON."""
from collections import Counter
from itertools import combinations
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parent
POLYNOMIAL_FILES = ['large_gap_results.json','small_case_results.json','stress_gap_results.json']
NOISE_FILES = ['noise_minor_results.json','noise_localization_results.json']


def polynomial_key(row):
    return (row['kind'],row['N'],tuple(sorted(row['b'])),row.get('m',row.get('rho')))


def noise_key(row):
    return (row['N'],tuple(sorted(row['b'])),row['rho'])


def counts(keys):
    return dict(sorted(Counter(k[0] for k in keys).items()))


def polynomial_accounting():
    sets = {}
    union = {}
    reports = {}
    for filename in POLYNOMIAL_FILES:
        rows = json.loads((ROOT/filename).read_text())['records']
        keys = [polynomial_key(row) for row in rows]
        unique = {}
        for row,key in zip(rows,keys):
            if key in union:
                assert row['coefficient_sha256'] == union[key]['coefficient_sha256']
            union[key] = row
            unique[key] = row
        sets[filename] = set(keys)
        multiplicities = Counter(keys)
        reports[filename] = dict(
            run_count=len(rows),distinct_case_count=len(unique),
            run_counts_by_kind=counts(keys),distinct_counts_by_kind=counts(unique),
            repeated_cases=[dict(key=list(key),runs=n) for key,n in multiplicities.items() if n>1],
            nonzero_gap_coefficients_across_runs=sum(row['gap_monomials'] for row in rows),
            largest_gap_polynomial=max(row['gap_monomials'] for row in rows),
            negative_coefficients_across_runs=sum(row['negative_monomials'] for row in rows),
            independently_recomputed_derivative_cases=sum(row.get('independent_derivative_check',False) for row in rows))
    overlaps = []
    for left,right in combinations(POLYNOMIAL_FILES,2):
        overlap = sets[left]&sets[right]
        overlaps.append(dict(files=[left,right],distinct_overlap=len(overlap),counts_by_kind=counts(overlap)))
    return dict(
        scope='Core A_m and radial Q; no noise minors included here.',
        case_identity='(kind,N,sorted positive cache exponent tuple,m for core or rho for Q)',
        files=reports,pairwise_overlaps=overlaps,
        triple_overlap=len(set.intersection(*sets.values())),
        union=dict(distinct_case_count=len(union),counts_by_kind=counts(union),
                   nonzero_gap_coefficients_across_distinct_cases=sum(row['gap_monomials'] for row in union.values()),
                   negative_coefficients=sum(row['negative_monomials'] for row in union.values())),
        all_duplicate_polynomial_hashes_agree=True)


def noise_accounting():
    reports = {}
    cases = {}
    minors = {}
    case_sets = {}
    minor_sets = {}
    for filename in NOISE_FILES:
        data = json.loads((ROOT/filename).read_text())
        rows = data['records']
        cs = set()
        ms = set()
        for row in rows:
            key = noise_key(row)
            cs.add(key)
            cases[key] = row
            for minor in row['minor_records']:
                mk = key+(minor['k'],)
                if mk in minors:
                    assert minor['coefficient_sha256'] == minors[mk]['coefficient_sha256']
                minors[mk] = minor
                ms.add(mk)
        case_sets[filename] = cs
        minor_sets[filename] = ms
        records = [minor for row in rows for minor in row['minor_records']]
        reports[filename] = dict(
            planned_cases=data.get('planned_cases',len(rows)),recorded_cases=len(rows),
            distinct_cases=len(cs),fully_checked_passing_cases=sum(not row['negative_minors'] and len(row['minor_records'])==row['total_degree'] for row in rows),
            failing_cases_stopped_at_first_negative=sum(row['negative_minors']>0 for row in rows),
            adjacent_minors_computed=len(records),zero_polynomial_minors=sum(not minor['gap_monomials'] for minor in records),
            negative_minors=sum(minor['negative_monomials']>0 for minor in records),
            negative_coefficients=sum(minor['negative_monomials'] for minor in records),
            nonzero_coefficients_across_computed_minors=sum(minor['gap_monomials'] for minor in records))
    overlap_cases = case_sets[NOISE_FILES[0]]&case_sets[NOISE_FILES[1]]
    overlap_minors = minor_sets[NOISE_FILES[0]]&minor_sets[NOISE_FILES[1]]
    return dict(
        scope='Our explicitly defined adjacent noise minors; separate from A_m/Q and not attributed to Claude.',
        files=reports,overlapping_cases=len(overlap_cases),overlapping_minors=len(overlap_minors),
        union=dict(distinct_cases=len(cases),distinct_computed_minors=len(minors),
                   fully_checked_passing_cases=sum(not row['negative_minors'] and len(row['minor_records'])==row['total_degree'] for row in cases.values()),
                   failing_cases=sum(row['negative_minors']>0 for row in cases.values()),
                   negative_minors=sum(row['negative_monomials']>0 for row in minors.values()),
                   negative_coefficients=sum(row['negative_monomials'] for row in minors.values()),
                   nonzero_coefficients_across_distinct_minors=sum(row['gap_monomials'] for row in minors.values())),
        all_duplicate_minor_hashes_agree=True)


if __name__ == '__main__':
    result = dict(polynomial_checks=polynomial_accounting(),noise_checks=noise_accounting())
    (ROOT/'audit_accounting.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))
