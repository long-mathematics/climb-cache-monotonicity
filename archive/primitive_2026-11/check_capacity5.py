import sys,json,time
from pathlib import Path
from primitive_orbits import orbit_data,kernels_from_orbits
sys.path.insert(0,str(Path(__file__).resolve().parent))
from verify_climb_support_lift import gap_substitution,polynomial_hash,direct_support_kernels
from math import factorial,comb
records=[]
for m in map(int,sys.argv[1:] or ['6','7']):
 C=5;t=time.perf_counter();data=orbit_data(C,m);qs=kernels_from_orbits(C,m,data)
 print('C=5 m=',m,'orbits=',len(data),'kernel_terms=',[len(q) for q in qs], 'construction_seconds',time.perf_counter()-t,flush=True)
 if m==6:
  assert qs==direct_support_kernels(m,C)
  print('independent F/G check passed',flush=True)
 for ell,q in enumerate(qs,1):
  st=time.perf_counter();ex=gap_substitution(q,m)
  neg=[(e,c) for e,c in ex.items() if c<0]
  D=C*(C+1)+2-m;h=2*C+1-m
  A=factorial(m)//factorial(m-C)*comb(C,h)*factorial(C+1)
  coeff=A*C*(C+1)//(m*(m-1))
  for j in range(1,m):
   e=[0]*m;e[j-1]=1;e[-1]=D-1
   assert ex.get(tuple(e),0)==coeff*(m*min(ell,j)-ell*j)
  rec={'C':C,'m':m,'ell':ell,'orbits':len(data),'terms':len(ex),'negative':len(neg),'min_nonzero':min(ex.values()),'sha256':polynomial_hash(ex)}
  records.append(rec)
  print(rec,'seconds',time.perf_counter()-st,flush=True)
  if neg:print('EXAMPLE',neg[0],flush=True);break
  Path('capacity5_results.json').write_text(json.dumps(records,indent=2))
