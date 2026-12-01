"""Floating-point product-threshold screening; not a positivity certificate."""
import sys,json,math,time,argparse
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from certify_dirichlet import prime_model,partition
import numpy as np

def construct(n,c):
 ps,ring,items=prime_model(n)
 rows=tuple(range(1,c+1));z=partition(items,rows);g=partition(items,rows+(1,));k=z*sum(items,ring.constant(0))-g
 return ps,k,g

def data(poly,ps):
 rows=sorted((math.prod(p**k for p,k in zip(ps,e)),int(a),e) for e,a in poly.terms())
 return rows,np.array([math.log(m) for m,a,e in rows]),np.array([a for m,a,e in rows],dtype=float)

def scan(n,c):
 start=time.time();ps,k,g=construct(n,c);print('constructed',n,c,len(k),len(g),round(time.time()-start,2),flush=True)
 ka,x,w=data(k,ps);gb,y,v=data(g,ps)
 cnt=np.r_[0,np.cumsum(v)];mom=np.r_[0,np.cumsum(v*y)]
 rcnt=np.r_[np.cumsum(v[::-1])[::-1],0];rmom=np.r_[np.cumsum((v*y)[::-1])[::-1],0]
 lo=x[0]+y[0];hi=x[-1]+y[-1];cuts=np.linspace(lo+1e-6,hi-1e-6,201)
 worst=(float('inf'),None)
 for cut in cuts:
  ix=np.searchsorted(y,cut-x,side='right')
  if cut<(lo+hi)/2:val=np.sum(w*(mom[ix]-x*cnt[ix]));mass=np.sum(w*cnt[ix])
  else:val=-np.sum(w*(rmom[ix]-x*rcnt[ix]));mass=np.sum(w*rcnt[ix])
  ratio=val/max(1,mass)
  if ratio<worst[0]:worst=(ratio,float(cut))
  if ratio<-1e-7:
   print('CANDIDATE',n,c,cut,ratio,flush=True)
   (Path(__file__).parent/'results/threshold_candidate.json').write_text(json.dumps({'N':n,'C':c,'log_cut':float(cut),'ratio':float(ratio)}))
   return {'N':n,'C':c,'negative':True,'min_conditional_score':float(ratio),'log_cut':float(cut)}
 return {'N':n,'C':c,'K_terms':len(k),'G_terms':len(g),'thresholds':len(cuts),'negative':False,'min_conditional_score':float(worst[0]),'log_cut':worst[1],'elapsed_seconds':time.time()-start}
def main():
 parser=argparse.ArgumentParser(description=__doc__)
 parser.add_argument('--out',type=Path,default=Path(__file__).parent/'results/threshold_search.json')
 args=parser.parse_args();records=[]
 for n,c in [(11,8),(11,9),(11,10),(12,7),(12,8),(12,9),(12,10)]:
  r=scan(n,c);records.append(r);print(json.dumps(r),flush=True)
  args.out.write_text(json.dumps({'arithmetic':'floating-point screening only; not a proof','records':records},indent=2)+'\n')
  if r['negative']:raise SystemExit('Floating-point candidate requires exact confirmation')

if __name__=='__main__':main()
