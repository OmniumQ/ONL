import numpy as np, pandas as pd, math, time, itertools
from pathlib import Path
from onl_as_reference import select,schedule,reference,solve
D=Path(__file__).parent;rng=np.random.default_rng(1201);rows=[]
# FFT orthonormal transform, exact norm equality; switching cost comparison on a common candidate state
for n in [64,256,1024]:
 for seed in range(4):
  t=np.arange(n)/n;old={0};om={0}
  for k in range(12):
   x=np.sin(2*np.pi*(3+k//4)*t)+.2*np.cos(2*np.pi*12*t+.6*k)+.01*rng.normal(size=n)
   y=np.fft.fft(x,norm='ortho');v=dict(enumerate(y));delta=.015*np.linalg.norm(x)
   for mode,prev in [('onl',old),('magnitude',om)]:
    start=time.perf_counter_ns();s=select(v,prev,delta,2.,mode);ys=np.zeros(n,complex);ii=list(s);ys[ii]=y[ii];z=np.fft.ifft(ys,norm='ortho');elapsed=time.perf_counter_ns()-start
    loss=np.linalg.norm(y-ys);err=np.linalg.norm(x-z);rows.append(dict(task='FFT',n=n,seed=seed,step=k,method=mode,rank=len(s),switches=len(s^prev),cost=len(s)+2*len(s^prev),error=err,bound=delta,passed=err<=delta+1e-10 and abs(err-loss)<1e-10,runtime_ns=elapsed))
    if mode=='onl':old=s
    else:om=s
# exact NN screening in moving orthogonal coordinates; per-query error certificate from omitted tail
for d in [4,5,16,64,256]:
 for c in range(12):
  X=rng.normal(size=(128,d));q=rng.normal(size=d);Q,_=np.linalg.qr(rng.normal(size=(d,d)));A=(X-q)@Q;dist=np.linalg.norm(A,axis=1);order=np.argsort(np.mean(A*A,axis=0))[::-1];partial=np.zeros(len(X));active=np.arange(len(X));best=np.min(dist);# reference only for test, algorithm uses upper bound from one full candidate
  incumbent=0;ub=np.dot(A[0],A[0]);scalars=d;removed=0
  for j in order:
   partial[active]+=A[active,j]**2;scalars+=len(active);active=active[partial[active]<=ub+1e-12]
   if len(active)==1:break
  # exact remaining candidates; no approximate pruning, no use of reference in decision
  full=np.sum(A[active]**2,axis=1);scalars+=len(active)*d;idx=active[np.argmin(full)];err=abs(np.linalg.norm(X[idx]-q)-best)
  rows.append(dict(task='1-NN',n=d,seed=c,step=0,method='ONL certified screening',rank=len(active),switches=0,cost=scalars,error=err,bound=1e-10,passed=err<1e-10,runtime_ns=0,baseline_cost=len(X)*d))
# real sorting runtimes: portfolio of equivalent integer sorting methods. Selection overhead included.
def countsort(a):
 lo=int(a.min());hi=int(a.max());return np.repeat(np.arange(lo,hi+1),np.bincount(a-lo,minlength=hi-lo+1))
def tim(a):return np.array(sorted(a.tolist()),dtype=a.dtype)
def nps(a):return np.sort(a,kind='stable')
methods=[tim,nps,countsort];names=['TimSort','NumPy stable','Counting'];measure=[];online=[]
for c in range(36):
 n=[512,4096,32768][c%3];span=[32,4096,1000000][(c//3)%3];a=rng.integers(-span,span+1,n);a=np.sort(a) if c%4==0 else a
 ref=np.sort(a);cs=[]
 for name,f in zip(names,methods):
  times=[]
  for _ in range(3):
   t=time.perf_counter_ns();v=f(a);times.append(time.perf_counter_ns()-t);assert np.array_equal(v,ref)
  cs.append(float(np.median(times)))
 # choose from inexpensive observed features, no future knowledge
 t=time.perf_counter_ns();width=int(a.max())-int(a.min())+1;idx=2 if width<=min(n//2,65536) else 1;v=methods[idx](a);elapsed=time.perf_counter_ns()-t
 online.append(dict(case=c,n=n,span=span,chosen=names[idx],elapsed_ns=elapsed,passed=np.array_equal(v,ref),tim_ns=cs[0],numpy_ns=cs[1],count_ns=cs[2]));measure.append(cs)
# offline optimal switching schedule vs greedy and fixed; modeled transition overhead, not observed time
cost=np.array(measure);switch=100000.;M=len(names);dp=cost[0].copy();back=[]
for c in cost[1:]:
 a=dp[:,None]+switch*(1-np.eye(M));back.append(a.argmin(axis=0));dp=c+a.min(axis=0)
state=int(dp.argmin());path=[state]
for p in back[::-1]:state=int(p[state]);path.append(state)
path=path[::-1];greedy=cost.argmin(axis=1);local=[];prev=None
for c in cost:
 j=int(np.argmin(c+(0 if prev is None else switch*(np.arange(M)!=prev))));local.append(j);prev=j
calc=lambda p:float(sum(cost[i,j] for i,j in enumerate(p))+switch*sum(a!=b for a,b in zip(p,p[1:])))
# randomized DP verification vs exhaustive schedules
verify=[]
for c in range(80):
 m=3;T=5;C=rng.integers(0,40,(T,m));gamma=int(rng.integers(0,20));d=C[0].astype(float)
 for u in C[1:]:d=u+(d[:,None]+gamma*(1-np.eye(m))).min(axis=0)
 exhaustive=min(sum(C[i,j] for i,j in enumerate(p))+gamma*sum(a!=b for a,b in zip(p,p[1:])) for p in itertools.product(range(m),repeat=T));verify.append(dict(case=c,cost=d.min(),exhaustive=exhaustive,passed=d.min()==exhaustive))
summary={'offline':calc(path),'greedy':calc(greedy),'local':calc(local),'fixed':float(cost.sum(axis=0).min()),'switch_ns_model':switch,'offline_switches':sum(a!=b for a,b in zip(path,path[1:])),'greedy_switches':int(sum(a!=b for a,b in zip(greedy,greedy[1:])))}
import json
(D/'portfolio_summary.json').write_text(json.dumps(summary,indent=2));pd.DataFrame(online).to_csv(D/'sorting_benchmark.csv',index=False);pd.DataFrame(verify).to_csv(D/'portfolio_optimum.csv',index=False)
# Combined ONL dynamic source, nonlinear and stochastic arbitrary angles: R7 independently exercised with new inputs 2/3/4/5 geometric labels, finite internal even mod counts. No claim of physical angle.
for n in [4,6,8,10,64,256]:
 for lam in [0.,.5]:
  for seed in [701,702]:
   initial,dat=schedule(n,48,'local',seed);ref,_=reference(n,initial,dat,lam,.01)
   for mode in ['onl','magnitude']:
    r,_=solve(n,initial,dat,lam,.01,.005,2.,mode,ref);rows.append(dict(task='coupled discrete Hilbert',n=n,seed=seed,step=lam,method=mode,rank=r['rank_avg'],switches=r['switches'],cost=r['cost'],error=r['error'],bound=r['bound'],passed=r['passed'],runtime_ns=r['runtime_s']*1e9))
r=pd.DataFrame(rows);r.to_csv(D/'adaptive_tests.csv',index=False);print(r.groupby(['task','method']).agg(tests=('passed','size'),passed=('passed','sum'),cost=('cost','mean'),switches=('switches','mean'),maxerror=('error','max'),runtime=('runtime_ns','mean')).to_string());print('portfolio',summary,'verified',sum(v['passed'] for v in verify));print(pd.DataFrame(online)[['elapsed_ns','tim_ns','numpy_ns','count_ns']].sum());print('screening',r[r.task=='1-NN'].cost.sum(),r[r.task=='1-NN'].baseline_cost.sum())
