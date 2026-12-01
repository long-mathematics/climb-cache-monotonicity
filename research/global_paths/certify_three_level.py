"""Exact three-level certificates. Powers of multiplicities are converted
to falling factorials using Stirling numbers of the second kind.
"""
import json,time
from collections import defaultdict
from functools import lru_cache
from pathlib import Path
from hashlib import sha256
from flint import fmpz_mpoly_ctx,Ordering

@lru_cache(None)
def stirling(n):
 if n==0:return (1,)
 old=stirling(n-1)
 return tuple((old[k-1] if k else 0)+(k*old[k] if k<len(old) else 0) for k in range(n+1))

def falling_basis(poly,indices):
 d={e:int(a) for e,a in poly.terms()}
 for idx in indices:
  out=defaultdict(int)
  for e,a in d.items():
   for k,s in enumerate(stirling(e[idx])):
    if s:
     ee=list(e);ee[idx]=k;out[tuple(ee)]+=a*s
  d={e:a for e,a in out.items() if a}
 return d

def construct(c,kind):
 names=['x','s','n0','n1','n2'] if kind in ['radial','loggap'] else ['x','n0','n1','n2']
 ctx=fmpz_mpoly_ctx.get(names,Ordering.lex);v=ctx.gens();x=v[0];counts=v[-3:];zero=ctx.constant(0);one=ctx.constant(1)
 if kind=='loggap':p=[one,one+x,one+x+v[1]]
 elif kind=='radial':p=[one,one+x,one+(one+v[1])*x]
 else:p=[one,one+x,(one+x)**int(kind)]
 states={(0,0,0):one};zs=[]
 for r in list(range(1,c+1))+[1]:
  new={}
  for used,poly in states.items():
   for j in range(3):
    nxt=list(used);nxt[j]+=1;nxt=tuple(nxt)
    term=poly*(counts[j]-used[j])*(p[j]**r)
    new[nxt]=new.get(nxt,zero)+term
  states=new;zs.append(sum(states.values(),zero))
 z,g=zs[-2:];f=z*sum((n*q for n,q in zip(counts,p)),zero)
 d=(one+x+v[1])*(g*f.derivative(1)-f*g.derivative(1)) if kind=='loggap' else g*f.derivative(0)-f*g.derivative(0)
 converted=falling_basis(d,range(len(names)-3,len(names)))
 h=sha256()
 for e,a in sorted(converted.items(),reverse=True):h.update((','.join(map(str,e))+':'+str(a)+'\n').encode())
 neg=[(e,a) for e,a in converted.items() if a<0]
 rec={'C':c,'kind':kind,'variables':names,'monomial_terms':len(d),'falling_basis_nonzero':len(converted),'negative_coefficients':len(neg),'min_nonzero':str(min(converted.values())),'sha256':h.hexdigest(),'negative_examples':[(e,str(a)) for e,a in neg[:3]]}
 # A full-support contribution uses at most 2C+1 distinct labels.
 assert max(sum(e[2:]) for e in converted)<=2*c+1 if kind=='loggap' else True
 return rec,d,converted

if __name__=='__main__':
 import argparse
 parser=argparse.ArgumentParser();parser.add_argument('--max-capacity',type=int,default=9)
 parser.add_argument('--output',type=Path,default=Path(__file__).with_name('results')/'three_level_certificates.json')
 args=parser.parse_args();records=[];start=time.time()
 for c in range(1,args.max_capacity+1):
  rec,d,converted=construct(c,'loggap')
  assert rec['negative_coefficients']==0,rec
  records.append(rec);print(json.dumps(rec),flush=True)
  args.output.parent.mkdir(parents=True,exist_ok=True)
  args.output.write_text(json.dumps({'records':records,'elapsed_seconds':time.time()-start},indent=2)+'\n')
