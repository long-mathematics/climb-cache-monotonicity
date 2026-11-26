"""Deduplicate the exact saved prefix-polynomial audits."""
from collections import Counter
from itertools import combinations
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parent
FILES=['prefix_claimed_results.json','prefix_small_results.json','prefix_stress_results.json']


def key(row):return row['N'],tuple(sorted(row['b'])),row['rho'],row['h']


if __name__=='__main__':
    sets={};reports={};union={}
    for name in FILES:
        data=json.loads((ROOT/name).read_text())
        rows=[row for system in data['systems'] for row in system['records']]
        keys=[key(row) for row in rows]
        for row,k in zip(rows,keys):
            if k in union:assert union[k]['coefficient_sha256']==row['coefficient_sha256']
            union[k]=row
        sets[name]=set(keys)
        reports[name]=dict(system_runs=len(data['systems']),prefix_polynomial_runs=len(rows),
                           distinct_prefix_polynomials=len(set(keys)),
                           nonzero_coefficients_across_runs=sum(row['gap_monomials'] for row in rows),
                           negative_coefficients=sum(row['negative_monomials'] for row in rows),
                           minimum_nonzero_coefficient=min(row['minimum_nonzero_coefficient'] for row in rows),
                           largest_expanded_polynomial=max(row['gap_monomials'] for row in rows),
                           independent_original_and_gap_derivative_checks=sum(row.get('independent_original_and_gap_derivative_check',False) for row in rows))
    overlaps=[dict(files=[a,b],prefix_polynomials=len(sets[a]&sets[b])) for a,b in combinations(FILES,2)]
    out=dict(definition='K_h=G L_h F-F L_h G; identity=(N,sorted cache exponent tuple,rho,h).',
             files=reports,pairwise_overlaps=overlaps,triple_overlap=len(set.intersection(*sets.values())),
             union=dict(distinct_systems=len({k[:3] for k in union}),distinct_prefix_polynomials=len(union),
                        nonzero_coefficients=sum(row['gap_monomials'] for row in union.values()),
                        negative_coefficients=sum(row['negative_monomials'] for row in union.values())),
             all_duplicate_hashes_agree=True)
    (ROOT/'prefix_audit_accounting.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))
