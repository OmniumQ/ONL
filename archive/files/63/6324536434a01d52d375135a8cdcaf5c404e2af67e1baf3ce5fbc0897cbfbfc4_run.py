import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np, pandas as pd, scipy.sparse as sp
from scipy.sparse.linalg import spsolve
from scipy.linalg import eigh
from scipy.integrate import quad
from pathlib import Path
from time import perf_counter
import math
import maze_previous as old
from onl_as import select
from onl_sort import Source,Model
P=Path(__file__).resolve().parent; mu=.1
axis=np.array([.31,-.47,.826]);axis/=np.linalg.norm(axis)
def build(mode,strength):
 if mode=='ONL': n=np.array([[1.,0,0],[-1.,0,0]]); layer=np.array([0,0])
 elif mode=='OMNL':
  v=np.array([.32,.83,.46]);v/=np.linalg.norm(v);n=np.array([[1.,0,0],[-1.,0,0],v,-v]);layer=np.array([0,0,1,1])
 else:
  j=np.arange(6);z=(j+.5)/6;phi=j*np.pi*(3-np.sqrt(5));v=np.c_[np.sqrt(1-z*z)*np.cos(phi),np.sqrt(1-z*z)*np.sin(phi),z];n=np.stack([v,-v],axis=1).reshape(-1,3);layer=np.zeros(len(n),int)
 m=len(n);g=1+strength*(n@axis);W=.25*(1+n@n.T)/m
 if mode=='ONL':W[0,1]=W[1,0]=.15
 if mode=='OMNL':W+=.12*(layer[:,None]!=layer[None,:]);W[0,1]=W[1,0]=.15;W[2,3]=W[3,2]=.15
 np.fill_diagonal(W,0);K=np.diag(W.sum(1))-W;ig=1/np.sqrt(g);lam,V=eigh(ig[:,None]*(mu*np.eye(m)+K)*ig[None,:]);w=(V.T@ig)**2/m
 return n,layer,g,K,lam,w

def kernel(a,b,c,lam,w,chart=None):
 d=a+b+c
 def integrand(t):
  z=math.exp(-t);p0=(1-z)**2*(z+2)/2;p1=-math.expm1(-3*t);p2=(2+3*z+z**3)/2
  return p0**a*p1**b*p2**c*float(w@np.exp(-lam*t))
 if chart is None: v,e=quad(integrand,0,np.inf,epsabs=2e-10,epsrel=2e-10,limit=250)
 else:
  o,h,s=chart
  def fn(x):return integrand(abs((x-o)/h))/h
  v,e=quad(fn,o,np.inf,epsabs=2e-10,epsrel=2e-10,limit=250) if s==1 else quad(fn,-np.inf,o,epsabs=2e-10,epsrel=2e-10,limit=250)
 return v/3.**d,e/3.**d

def lgraph(n,es):
 m=len(es);D=sp.csr_matrix((np.tile([-1.,1.],m),(np.repeat(np.arange(m),2),es.ravel())),shape=(m,n));return (D.T@D).tocsc()
def mixture(L,b,lam,w):return sum((wi*spsolve(L+li*sp.eye(L.shape[0],format='csc'),b) for li,wi in zip(lam,w)),start=np.zeros(len(b)))
def main():
 models={}; specs=[];checks=[];charts=[];products=[];paths=[];rows=[];asrows=[];schur=[];negative=[]
 for mode in ['ONL','OMNL','OONL']:
  for strength in [0.,.45,.85]:
   n,layer,g,K,lam,w=build(mode,strength);models[mode,strength]=(n,layer,g,K,lam,w);m=len(g)
   checks.append(dict(mode=mode,strength=strength,channels=m,gmin=min(g),gmax=max(g),row_sum_error=max(abs(K.sum(1))),lambda_min=min(lam),weight_sum=sum(w),mass=sum(w/lam),mass_error=abs(sum(w/lam)-1/mu)))
   for i in range(m):specs.append(dict(mode=mode,strength=strength,channel=i,layer=int(layer[i]),nx=n[i,0],ny=n[i,1],nz=n[i,2],g=g[i],eigenvalue=lam[i],spectral_weight=w[i]))
   if mode=='OMNL':
    for z in [0.,.1,1.,3.,10.,100.]:
     A=mu*np.eye(m)+K+z*np.diag(g);b=np.ones(m)/m;C=A[:2,:2]-A[:2,2:]@np.linalg.solve(A[2:,2:],A[2:,:2]);q=b[:2]-A[:2,2:]@np.linalg.solve(A[2:,2:],b[2:]);x=np.linalg.solve(C,q);y=np.linalg.solve(A[2:,2:],b[2:]-A[2:,:2]@x);ref=np.linalg.solve(A,b);schur.append(dict(strength=strength,lambda_graph=z,error=np.max(abs(np.r_[x,y]-ref))))
   for tol in [1e-6,1e-3,1e-2]:
    chosen=select(dict(enumerate(np.sqrt(w/lam))),set(range(m)),math.sqrt(tol/mu),.25,'onl');ii=np.array(sorted(chosen),int);drop=set(range(m))-chosen;bound=sum(w[k]/lam[k] for k in drop);full,_=kernel(8,0,0,lam,w);approx,_=kernel(8,0,0,lam[ii],w[ii]);ss=[Source((float(bound>tol/mu+1e-12)*1e9+len(ii),0.,0.),(0.,0.,0.),(len(ii),0),0),Source((float(m),0.,0.),(0.,0.,0.),(m,1),0)];order=Model(ss,0).sort();asrows.append(dict(mode=mode,strength=strength,tolerance=tol,kept=len(ii),total=m,bound=bound,actual_abs_error=abs(full-approx),relative_field_error=abs(full-approx)/full,selected='AS' if order[0]==0 else 'full'))
   for d in [1,3,6,16,32,64,128]:
    start=perf_counter();v,err=kernel(d,0,0,lam,w);elapsed=(perf_counter()-start)*1000;end,_=kernel(0,0,d,lam,w);oldv,_=kernel(d,0,0,np.array([mu]),np.array([1.]));products.append(dict(mode=mode,strength=strength,d=d,implicit_vertices=str(3**d),start_field=v,end_field=end,relative_to_unit_rate=v/oldv,quad_est=err,shortest_steps=2*d,field_ms=elapsed))
    if strength==.45 and d in [6,64,128]:
     last=v;st=perf_counter()
     for k in range(1,2*d+1):
      a=max(d-k,0);b=k if k<=d else 2*d-k;c=max(k-d,0);f,e=kernel(a,b,c,lam,w);paths.append(dict(mode=mode,d=d,step=k,a=a,b=b,c=c,field=f,increasing=f>last));last=f
     print('path',mode,d,round((perf_counter()-st)*1000,2),flush=True)
   for a,b,c in [(4,0,0),(2,1,1),(0,0,4)]:
    v,_=kernel(a,b,c,lam,w)
    for o,h,s in [(2.75,.4,1),(2.75,.4,-1),(-3.4,2.6,1),(-3.4,2.6,-1)]:
     q,e=kernel(a,b,c,lam,w,(o,h,s));charts.append(dict(mode=mode,strength=strength,a=a,b=b,c=c,o=o,h=h,sign=s,field=q,ref=v,relative_error=abs(q-v)/v))
 for shape in [(3,3),(3,3,3),(3,3,3,3),(3,3,3,3,3),(8,8)]:
  for kind in ['open','tree','cyclic','cut','random']:
   N,es=old.grid(shape,kind,47);L=lgraph(N,es);b=np.eye(1,N,N-1).ravel();adj=old.adjlist(N,es)
   for mode in ['ONL','OMNL','OONL']:
    n,layer,g,K,lam,w=models[mode,.45];m=len(g);ts=perf_counter();f=mixture(L,b,lam,w);srcms=(perf_counter()-ts)*1000;path=None
    if f[0]>0:
     path=[0]
     while path[-1]!=N-1:
      u=path[-1];v=max(adj[u],key=lambda k:f[k]) if adj[u] else u
      if f[v]<=f[u] or len(path)>N:break
      path.append(v)
    ts=perf_counter();A=sp.kron(sp.csc_matrix(mu*np.eye(m)+K),sp.eye(N,format='csc'),format='csc')+sp.kron(sp.diags(g,format='csc'),L,format='csc');b0=np.tile(b/m,m);x=spsolve(A,b0);f0=x.reshape(m,N).sum(axis=0);classicms=(perf_counter()-ts)*1000
    bp,*_=old.bfs(N,es,0,N-1);valid=(path is None) if bp is None else old.valid(path,es,0,N-1)
    perm=np.random.default_rng(91).permutation(N);fp=mixture(L[perm,:][:,perm].tocsc(),b[perm],lam,w);pe=max(abs(fp-f[perm]));prod_error=np.nan
    if kind=='open' and set(shape)=={3}:
     k,_=kernel(len(shape),0,0,lam,w);prod_error=abs(k-f[0])/k
    rows.append(dict(shape='x'.join(map(str,shape)),kind=kind,mode=mode,N=N,channels=m,reachable=bp is not None,valid=valid,length=len(path)-1 if path else -1,shortest=len(bp)-1 if bp else -1,relative_error=np.linalg.norm(f-f0)/np.linalg.norm(f0),permutation_error=pe,mass_error=abs(f.sum()-1/mu),product_error=prod_error,source_ms=srcms,classical_full_ms=classicms))
 for z in [-1,-.9,-.75,-.6,-.5,-.25,0,.25,.5,.75,1]:
  p0=(1-z)**2*(z+2)/6;p1=(1-z**3)/3;p2=(2+3*z+z**3)/6
  negative.append(dict(z=z,p0=p0,p1=p1,p2=p2,all_nonnegative=min(p0,p1,p2)>=0,ordered=p0<p1<p2))
 for name,r in [('models',checks),('direction_spectrum',specs),('signed_charts',charts),('product',products),('paths',paths),('explicit_comparison',rows),('AS_SORT',asrows),('OMNL_schur',schur),('negative_substitution',negative)]:pd.DataFrame(r).to_csv(P/(name+'.csv'),index=False)
 print(pd.DataFrame(rows).groupby('mode').agg(valid=('valid','sum'),n=('valid','size'),rel=('relative_error','max'),perm=('permutation_error','max'),mass=('mass_error','max'),product=('product_error','max'),src_ms=('source_ms','sum'),classic_ms=('classical_full_ms','sum')).to_string());print('charts max',max(r['relative_error'] for r in charts));print('schur max',max(r['error'] for r in schur));print(pd.DataFrame(products).query('d==64 or d==128').to_string(index=False))
if __name__=='__main__':main()
