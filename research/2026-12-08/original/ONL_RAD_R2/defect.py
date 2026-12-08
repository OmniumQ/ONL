import numpy as np,time,csv
from scipy.linalg import svd
from pathlib import Path
rng=np.random.default_rng(1026); rows=[]
for n in [64,128,256,512]:
 for r,k in [(4,6),(8,12),(16,24)]:
  U=np.linalg.qr(rng.normal(size=(n,r)))[0];V=np.linalg.qr(rng.normal(size=(n,r)))[0];L=rng.normal(size=(n,k))/np.sqrt(n);R=rng.normal(size=(n,k))/np.sqrt(n)
  def dense():
   G=L@R.T;N=G-U@(U.T@G);N-=N@V@V.T;return N,svd(N,full_matrices=False,compute_uv=False)
  def fact():
   a=L-U@(U.T@L);b=R-V@(V.T@R);q,x=np.linalg.qr(a,mode='reduced');p,y=np.linalg.qr(b,mode='reduced');u,s,v=svd(x@y.T,full_matrices=False);return q@u,s,p@v.T
  times=[]
  for f in [dense,fact]:
   f();ts=[]
   for i in range(3):
    t=time.perf_counter();out=f();ts.append(time.perf_counter()-t)
   times.append(np.median(ts))
  N,s=dense();a,b,c=fact();err=np.linalg.norm(N-(a*b)@c.T)/np.linalg.norm(N);se=np.max(abs(s[:k]-b));assert err<1e-12 and se<1e-12
  rows.append(dict(n=n,r=r,k=k,dense_seconds=times[0],factor_seconds=times[1],speedup=times[0]/times[1],relative_residual=err,singular_error=se,dense_elements=n*n,factor_elements=2*n*k+k*k))
with (Path(__file__).parent/'defect.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
print('defect',len(rows),'max error',max(x['relative_residual'] for x in rows));print(*[x for x in rows if x['n']==512],sep='\n')
