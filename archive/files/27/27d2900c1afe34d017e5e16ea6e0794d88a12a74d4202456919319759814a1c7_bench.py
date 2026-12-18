import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
import numpy as np, time, json, csv
from pathlib import Path
import root_reference as root
P=Path(__file__).parent
# A candidate lexicographic scheduling contract. ROOT label 0 is never used as a scalar key;
# keys are calculated from realized states under R03 conditions.
class Work:
 def __init__(self,m,fields,q,regime):
  self.m=m;self.a,self.b,self.v,self.w,self.c,_=fields;self.q=q;self.regime=regime;self.calls=[0,0,0]
 def key(self,k,ix):
  self.calls[k]+=len(ix)
  if k==0:
   x=abs(self.b[ix]+self.c[ix]);return x if self.regime=='continuous' else np.zeros_like(x) if self.regime=='all_tied' else np.floor(8*x)
  if k==1:
   # second key: realized A with model-specific internal geometry
   if self.m=='A': inner=np.zeros(len(ix))
   elif self.m=='B': inner=abs(self.v[ix,0])/np.sqrt(2)
   elif self.m=='C': inner=np.linalg.norm(root.tri(self.v[ix],self.q),axis=(1,2))/np.sqrt(3)
   else: inner=np.linalg.norm(self.v[ix],axis=1)
   x=self.a[ix]+self.c[ix]+inner
   return np.zeros_like(x) if self.regime=='all_tied' else np.floor(32*x) if self.regime=='coarse2' else x
  R,*_=root.compute(self.m,self.a[ix],self.b[ix],self.v[ix],self.w[ix],self.c[ix],self.q)
  # all four operations with the same law as R03; normalized squared Frobenius norm
  return np.sum(abs(R)**2,axis=(1,2,3))/R.shape[-1]

def eager(w):
 ix=np.arange(len(w.a));ks=[w.key(k,ix) for k in range(3)];return np.lexsort((ix,ks[2],ks[1],ks[0]))

def staged(w):
 ix=np.arange(len(w.a));a=w.key(0,ix);order=np.argsort(a,kind='stable');s=a[order];ties=s[1:]==s[:-1]
 for k in [1,2]:
  if not ties.any():break
  pos=np.flatnonzero(np.r_[ties,False]|np.r_[False,ties]);grp=np.r_[0,np.cumsum(~ties)][pos];ids=order[pos];x=w.key(k,ids)
  # only tied prefix groups are refined; original ID is stable tie breaker
  perm=np.lexsort((ids,x,grp));order[pos]=ids[perm];g=grp[perm];z=x[perm]
  ties=np.zeros(len(order)-1,dtype=bool);ties[pos[:-1][(np.diff(pos)==1)&(g[1:]==g[:-1])&(z[1:]==z[:-1])]]=True
 return order

def eval_case(m,fields,q,regime,repeats=7):
 w=Work(m,fields,q,regime);e=eager(w);ec=w.calls.copy();w=Work(m,fields,q,regime);s=staged(w);sc=w.calls.copy();assert np.array_equal(e,s),(m,regime)
 # outputs are compared exactly, not only aggregate values
 ts=[[],[]]
 for i in range(repeats):
  for j in ([0,1] if i%2==0 else [1,0]):
   w=Work(m,fields,q,regime);t=time.perf_counter_ns();(eager,staged)[j](w);ts[j].append((time.perf_counter_ns()-t)/1e6)
 return dict(model=m,regime=regime,N=len(fields[0]),eager_calls=ec,staged_calls=sc,eager_ms=float(np.median(ts[0])),staged_ms=float(np.median(ts[1])),times=ts)

def main():
 rows=[]
 for m in root.MODES:
  for N in [8192,32768]:
   fields=root.fields(root.dirs(N),.347,.02,23)
   for r in ['continuous','coarse','coarse2','all_tied']:
    row=eval_case(m,fields,.02,r);rows.append(row);print(m,N,r,row['staged_calls'],round(row['eager_ms'],3),round(row['staged_ms'],3),flush=True)
 # replay R03 actual feedback trajectory, prior q for each step. No new feedback law.
 with (P/'history.csv').open() as f: histories=list(csv.DictReader(f))
 replay=[]
 for m in root.MODES:
  h=[x for x in histories if x['model']==m and x['N']=='128' and x['T']=='256' and x['frequency']=='23' and x['feedback']=='True'];assert len(h)==256
  for r in ['continuous','coarse2']:
   ec=np.zeros(3,dtype=int);sc=ec.copy();et=st=0.;q=0.;d=root.dirs(128)
   for j,x in enumerate(h):
    fields=root.fields(d,(j+.5)/256,q,23);w=Work(m,fields,q,r);t=time.perf_counter_ns();a=eager(w);et+=time.perf_counter_ns()-t;ec+=w.calls;w=Work(m,fields,q,r);t=time.perf_counter_ns();b=staged(w);st+=time.perf_counter_ns()-t;sc+=w.calls;assert np.array_equal(a,b);q=float(x['q'])
   row=dict(model=m,regime=r,steps=len(h),N=128,eager_calls=ec.tolist(),staged_calls=sc.tolist(),eager_ms=et/1e6,staged_ms=st/1e6);replay.append(row);print('REPLAY',row,flush=True)
 out={'benchmarks':rows,'replay':replay,'exact_order_matches':len(rows)+sum(x['steps'] for x in replay),'cpu':'AMD EPYC 9V74; NumPy; single BLAS thread','notes':'Synthetic ties all_tied only force first two keys equal. Continuous and coarse use actual ROOT R03 field samples. Priority law is new example, not a validated physical law. Timings include key computation and sort, exclude shared field generation. Replay is archived trajectory, not feedback modified by SORT.'}
 (P/'results.json').write_text(json.dumps(out,indent=2))
if __name__=='__main__':main()
