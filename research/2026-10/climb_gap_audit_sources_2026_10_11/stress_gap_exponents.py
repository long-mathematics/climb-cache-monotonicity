"""Selected exact stress cases with large, repeated, and separated exponents."""
from pathlib import Path
import json,time
from gap_polynomial_audit import check_case

ROOT=Path(__file__).resolve().parent
cases=[]
for N in [4,5]:
    maximum=32 if N==4 else 12
    for M in [4,8,12,20,32]:
        if M>maximum:continue
        for b in [(1,M),(1,1,M),(1,2,M),(1,M,M),(2,3,M)]:
            if len(b)>=N:continue
            for m in range(1,N):cases.append(('core',N,b,m,1))
for b in [(1,1,1,8),(1,1,2,8),(1,2,3,8),(1,1,8,8),(1,3,5,7)]:
    for m in range(1,5):cases.append(('core',5,b,m,1))
for b in [(1,1,6),(1,2,5),(1,3,5)]:
    for m in range(1,6):cases.append(('core',6,b,m,1))
for M in [1,2,4,8,16,32]:
    for rho in [1,2,3,8,16,32]:cases.append(('Q',3,(1,M),None,rho))
for M in [4,8,12]:
    for rho in [1,2,4,8]:cases.append(('Q',4,(1,2,M),None,rho))
for C in [2,3,4]:cases.append(('Q',C+1,tuple(range(1,C+1)),None,1))

records=[];start=time.monotonic()
for kind,N,b,m,rho in cases:
    row=check_case(kind,N,b,m,rho,independent=False)
    records.append(row)
    print(json.dumps(row),flush=True)
    out=dict(description='Selected arbitrary-exponent core and Q stress cases. All reported coefficients are exact integers.',
             planned_cases=len(cases),completed_cases=len(records),elapsed_seconds=time.monotonic()-start,records=records)
    (ROOT/'stress_gap_results.json').write_text(json.dumps(out,indent=2))
    if row['negative_monomials']:break
