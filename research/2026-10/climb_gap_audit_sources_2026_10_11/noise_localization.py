"""Reproduce the small localization scan around the first noise counterexample."""
from pathlib import Path
import json
from noise_minor_audit import check_noise

ROOT=Path(__file__).resolve().parent

if __name__=='__main__':
    rows=[]
    for M in range(2,9):
        row=check_noise(5,(1,M,M),1)
        rows.append(row)
        print(M,row['negative_minors'],[(a['k'],a['first_negative']) for a in row['minor_records'] if a['negative_monomials']],flush=True)
    (ROOT/'noise_localization_results.json').write_text(json.dumps(dict(
        purpose='Localize the first discovered N5 b=(1,8,8) adjacent noise-minor counterexample within b=(1,M,M), 2<=M<=8. Not an exhaustive minimality claim.',
        records=rows),indent=2)+'\n')
