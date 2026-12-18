import numpy as np,json,time
from pathlib import Path
from run import data,fields,closed,macro,bench
P=Path(__file__).parent;N,T=64,256;D,_=data(N,T);a,b,v,w,al,be,ga=fields(D,1,True);r2=np.sum(w*w,axis=1);q=r2/(b*b);dot=np.sum(v*w,axis=1);cross=1j*np.cross(v,w);mu=al/3;nu=be/3;k=ga/9;m=mu[:,None]*v;n=nu[:,None]*w
# Uniform component-wise bound: division numerator coefficients times J0/J2 remainder.
coef0=np.maximum(abs(a*b),np.max(abs(b[:,None]*m),axis=1));coef2=np.maximum(3*abs(k*dot),np.max(abs(3*(a*nu)[:,None]*w+3*k[:,None]*cross),axis=1));target=1e-10
# J0 tail after L terms <= q^L/[b² (2L+1)(1-q)]; J2 tail <= same.
L=np.ones(len(D),dtype=int)
while True:
 bound=(coef0+coef2)*q**L/(b*b*(2*L+1)*(1-q));mask=bound>target
 if not np.any(mask):break
 L[mask]+=1

def evaluate(adaptive=True):
 J0=np.zeros(len(D));J2=np.zeros(len(D));terms=np.ones(len(D));
 if adaptive:
  for l in np.unique(L):
   ix=np.flatnonzero(L==l);qq=q[ix];p=np.ones(len(ix));j0=np.zeros(len(ix));j2=np.zeros(len(ix))
   for j in range(l):j0+=p/(2*j+1);j2+=p/(2*j+3);p*=qq
   J0[ix]=j0/b[ix]**2;J2[ix]=j2/b[ix]**2
 else:
  for j in range(int(L.max())):J0+=terms/(2*j+1);J2+=terms/(2*j+3);terms*=q
  J0/=b*b;J2/=b*b
 return np.column_stack((a*b*J0-3*k*J2*dot,(b*J0)[:,None]*m-(3*a*nu*J2)[:,None]*w-(3*k*J2)[:,None]*cross))
ref=closed(D)[:,3];A=evaluate();F=evaluate(False);res={'nodes':len(D),'target':target,'q_min':float(q.min()),'q_max':float(q.max()),'terms_min':int(L.min()),'terms_max':int(L.max()),'terms_mean':float(L.mean()),'terms_adaptive':int(L.sum()),'terms_uniform':int(len(L)*L.max()),'saved_fraction':float(1-L.mean()/L.max()),'max_bound':float(bound.max()),'observed_error':float(np.max(abs(A-ref))),'uniform_error':float(np.max(abs(F-ref))),'adaptive_division_kernel_ms':bench(evaluate),'uniform_division_kernel_ms':bench(lambda:evaluate(False)),'note':'Term counts exclude selector, data generation, coefficient setup; timings only division kernel with precomputed inputs and L. Bounds analytic real arithmetic, no interval certification.'};(P/'native_results.json').write_text(json.dumps(res,indent=2));print(json.dumps(res,indent=2))
