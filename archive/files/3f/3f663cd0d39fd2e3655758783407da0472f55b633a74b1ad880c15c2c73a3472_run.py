from pathlib import Path
import numpy as np,pandas as pd,json,math
from scipy.linalg import expm,eigh
from scipy.integrate import solve_ivp,quad
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
import mpmath as mp
D=Path(__file__).parent;rng=np.random.default_rng(20261206);rows=[];maps=defaultdict(set);data=defaultdict(list)
def topics(M=(),G=(),Q=()):return [('MAT',x) for x in M]+[('GR',x) for x in G]+[('QFT',x) for x in Q]
def test(f,case,err,threshold,ts=(),**kw):
 id=f'{f}_{len(rows):04d}';rows.append(dict(id=id,family=f,case=str(case),error=float(err),tolerance=float(threshold),passed=bool(np.isfinite(float(err)) and err<=threshold)));data[f].append(dict(id=id,case=str(case),**kw))
 for t in ts:maps[t].add(id)
# Fixed local source charts: exact field transported by translation.
for a in [F(0),F(19,9),F(-7,3),F(10**20,3)]:
 for x,y,z in [(F(2),F(-3),F(5)),(F(1,7),F(2,9),F(-1,11))]:
  add=lambda u,v:u+v-a;mul=lambda u,v:a+(u-a)*(v-a);u,v,w=a+x,a+y,a+z
  err=max(abs(add(add(u,v),w)-add(u,add(v,w))),abs(mul(mul(u,v),w)-mul(u,mul(v,w))),abs(mul(u,add(v,w))-add(mul(u,v),mul(u,w))),abs(mul(u,a+1)-u))
  test('fixed_source',a,err,0,topics(M=(1,2,3,6,9,10,11)),source=str(a),x=str(x),y=str(y),z=str(z),local_sum=str(add(u,v)),local_product=str(mul(u,v)))
# Moving source coordinate x=s+A u; nonorthogonal A, time dependent.
for n in (2,3,4,8,16,32):
 B=rng.normal(size=(n,n));B=B/np.linalg.norm(B,2)*.35;s0=rng.normal(size=n);v=rng.normal(size=n);u0=rng.normal(size=n);L=rng.normal(size=(n,n))/n-1.2*np.eye(n)
 for lam in (0.,.6):
  def chart(t):return s0+.2*np.sin(t)*v,np.eye(n)+np.sin(t)*B,.2*np.cos(t)*v,np.cos(t)*B
  def field(t,x):return L@x-lam*np.tanh(x)**3+.1*np.cos(2*t)*v
  def fu(t,u):
   s,A,ds,dA=chart(t);return np.linalg.solve(A,field(t,s+A@u)-ds-dA@u)
  def wrong(t,u):
   s,A,_,_=chart(t);return np.linalg.solve(A,field(t,s+A@u))
  s,A,_,_=chart(0);x0=s+A@u0; ref=solve_ivp(field,(0,2),x0,rtol=2e-12,atol=2e-14,method='DOP853');out=solve_ivp(fu,(0,2),u0,rtol=2e-12,atol=2e-14,method='DOP853');bad=solve_ivp(wrong,(0,2),u0,rtol=2e-12,atol=2e-14,method='DOP853');s,A,_,_=chart(2);x=s+A@out.y[:,-1];err=np.linalg.norm(x-ref.y[:,-1])/max(1,np.linalg.norm(ref.y[:,-1]));errbad=np.linalg.norm(s+A@bad.y[:,-1]-ref.y[:,-1])/max(1,np.linalg.norm(ref.y[:,-1]))
  test('moving_chart',f'{n}/{lam}',err,1e-9,topics(M=(4,5,87,91,97),G=(21,22,24,32,185,194,195),Q=(189,190)),dimension=n,nonlinearity=lam,error_without_connection=errbad,nfev_direct=ref.nfev,nfev_chart=out.nfev,reference=json.dumps(ref.y[:,-1].tolist()),transformed=json.dumps(x.tolist()))
# Joint asymptotics; fixed observer energy, angle epsilon^q; double vs high precision.
mp.mp.dps=220
for j in (3,6,12,16,20,50,100,150):
 e=10.**(-j);E=mp.mpf(10)**(-j)
 for q in (.25,.5,1.,2.):
  a=e**q;r=4*(e*(2-e)+(1-e)**2*np.sin(a/2)**2);ref=float(4*(E*(2-E)+(1-E)**2*mp.sin(E**q/2)**2));naive=2*(e*(2-e))+2*(1-(1-e)**2*np.cos(a))
  test('common_limit',f'{j}/{q}',abs(r/ref-1),1e-12,topics(M=(87,97),G=(1,2,6,16,17,18,183,184),Q=(1,2,6,8,9,108)),epsilon=e,angle=a,stable=r,reference=ref,naive=naive,naive_relative_error=abs(naive/ref-1))
# Multiple coherent source directions in same center fiber.
for n in (2,3,4,8,16,32):
 for r in (1,2,4):
  V=(rng.normal(size=(n,r))+1j*rng.normal(size=(n,r)))/np.sqrt(n);K=V@V.conj().T;z=rng.normal(size=n)+1j*rng.normal(size=n);z/=np.linalg.norm(z);ev=np.linalg.eigvalsh(K);rank=np.linalg.matrix_rank(K,tol=1e-10);val=np.vdot(z,K@z).real;ref=np.linalg.norm(V.conj().T@z)**2
  test('multi_source',f'{n}/{r}',max(abs(val-ref),max(0,-ev[0]),abs(rank-min(n,r))),1e-10,topics(M=(4,5,7,94,97),Q=(12,16,19,179,181)),n=n,sources=r,rank=rank,energy=val,dephased_energy=np.dot(K.diagonal().real,abs(z)**2),min_eigen=ev[0])
# Coupled linear/nonlinear, time varying coherent sources, Stratonovich multiplicative phase noise.
for n in (2,4,8,16):
 V=rng.normal(size=(n,3))+1j*rng.normal(size=(n,3));V/=np.linalg.norm(V,axis=0);Hs=np.array([np.outer(v,v.conj()) for v in V.T]);H0=np.diag(np.linspace(.2,1,n));z=rng.normal(size=n)+1j*rng.normal(size=n);z/=np.linalg.norm(z);sig=np.linspace(.1,.6,n)
 def H(t):return H0+sum((.3+.2*np.sin((j+1)*t+.4*j))*h for j,h in enumerate(Hs))
 def propagate(N,lam,noise=None):
  h=1/N;y=z.copy() if noise is None else np.repeat(z[:,None],noise.shape[1],axis=1);drift=0.
  for i in range(N):
   phase=lam*abs(y)**2*h/2
   if noise is not None:phase=phase+sig[:,None]*noise[i][None,:]/2
   y*=np.exp(-1j*phase);y=expm(-1j*h*H((i+.5)*h))@y;phase=lam*abs(y)**2*h/2
   if noise is not None:phase=phase+sig[:,None]*noise[i][None,:]/2
   y*=np.exp(-1j*phase);drift=max(drift,float(np.max(abs(np.sum(abs(y)**2,axis=0)-1))))
  return y,drift
 for lam in (0.,.5,2.):
  sol=solve_ivp(lambda t,y:-1j*(H(t)@y+lam*abs(y)**2*y),(0,1),z,rtol=3e-13,atol=3e-15,method='DOP853');ref=sol.y[:,-1];errs=[]
  for N in (16,32,64,128):
   y,dr=propagate(N,lam);err=np.linalg.norm(y-ref);errs.append(err);test('coupled_deterministic',f'{n}/{lam}/{N}',dr,1e-10,topics(M=(4,87,91,97),Q=(11,12,61,173,174,187,188,190)),n=n,lam=lam,steps=N,state_error=err,norm_drift=dr)
  order=np.log2(errs[-2]/errs[-1]);test('deterministic_convergence',f'{n}/{lam}',max(0,1.9-order),.05,topics(M=(87,),Q=(174,)),order=order,finest_error=errs[-1])
 fine=512;paths=128;dw=rng.normal(size=(fine,paths))/np.sqrt(fine);lam=.7;ref,dr=propagate(fine,lam,dw);np.savez_compressed(D/f'mixed_paths_n{n}.npz',increments=dw,initial=z,H0=H0,source_matrices=Hs,sigma=sig,reference=ref,nonlinearity=lam);errs=[]
 for N in (16,32,64,128,256):
  y,dr=propagate(N,lam,dw.reshape(N,fine//N,paths).sum(axis=1));err=float(np.sqrt(np.mean(np.sum(abs(y-ref)**2,axis=0))));errs.append(err);test('coupled_stochastic',f'{n}/{N}',dr,1e-10,topics(M=(83,87,94,97),Q=(12,16,187,190)),n=n,steps=N,paths=paths,reference_steps=fine,rms_path_error=err,norm_drift=dr,mean_population=float(np.mean(abs(y[0])**2)))
 test('mixed_refinement',n,max(0,errs[-1]-errs[0]),0,topics(M=(83,87)),first=errs[0],last=errs[-1])
# Exact SDE GBM benchmark, common paths; EM vs Milstein.
for sig in (.2,.6,1.):
 fine=512;paths=4096;drift=.3;dw=rng.normal(size=(fine,paths))/np.sqrt(fine);truth=np.exp((drift-.5*sig**2)+sig*dw.sum(axis=0));np.savez_compressed(D/f'gbm_paths_{sig}.npz',increments=dw,exact=truth,drift=drift,sigma=sig);errs=[]
 for N in (16,32,64,128,256):
  w=dw.reshape(N,fine//N,paths).sum(axis=1);h=1/N;em=np.prod(1+drift*h+sig*w,axis=0);mi=np.prod(1+drift*h+sig*w+.5*sig**2*(w*w-h),axis=0);e1=np.sqrt(np.mean((em-truth)**2));e2=np.sqrt(np.mean((mi-truth)**2));errs.append((e1,e2));test('stochastic_exact',f'{sig}/{N}',max(0,e2-e1),0,topics(M=(83,84,85,87,99)),sigma=sig,steps=N,paths=paths,em_rmse=e1,milstein_rmse=e2,exact_mean=float(truth.mean()),analytic_mean=np.exp(drift))
 o1=np.log2(errs[-2][0]/errs[-1][0]);o2=np.log2(errs[-2][1]/errs[-1][1]);test('stochastic_order',sig,max(0,.35-o1,.75-o2),.15,topics(M=(83,87)),em_order=o1,milstein_order=o2)
# Infinite normalized geometric state and certified dimension.
for r in (.2,.5,.8,.95,.99):
 for tol in (1e-3,1e-6,1e-9,1e-12):
  N=int(np.ceil(np.log(tol)/np.log(r)));tail=r**N;prev=r**(N-1);test('infinite_adaptive',f'{r}/{tol}',max(0,tail-tol,tol-prev),1e-15,topics(M=(41,51,52,87,97),Q=(41,194,195)),ratio=r,tol=tol,N=N,tail=tail,previous_tail=prev,fixed_N=128,fixed_error=r**128)
# Certified linear projection residual, nearest-neighbor Hamiltonian.
for n in (8,16,32,64):
 H=np.diag(np.arange(n)*.1)+.2*(np.eye(n,k=1)+np.eye(n,k=-1));z=np.zeros(n);z[0]=1;t=2.;full=expm(-1j*t*H)@z
 for tol in (1e-3,1e-6,1e-9):
  for m in range(2,n+1):
   bound=0. if m==n else .2*t*np.exp(.4*t)*(.4*t)**(m-1)/math.factorial(m-1)
   if bound<=tol:break
  ev,U=eigh(H[:m,:m]);c=U.conj().T@z[:m];approx=np.zeros(n,complex);approx[:m]=U@(np.exp(-1j*t*ev)*c);err=np.linalg.norm(full-approx)
  test('adaptive_projection',f'{n}/{tol}',max(0,err-bound-1e-13,bound-tol),1e-14,topics(M=(4,51,87,88),G=(186,187,199),Q=(106,179,194)),n=n,selected=m,tol=tol,bound=bound,actual_error=err,dense_cost_proxy_ratio=(m/n)**3)
# Interval screening and switching-cost dynamic programming.
for j in range(100):
 typ=j%4;c=rng.integers(0,10**12,size=8,dtype=np.int64)
 if typ==1:c[1]=c[0];c[2:]+=10**12
 if typ==2:c=10**11+rng.integers(0,100,size=8)
 if typ==3:c[1]=c[0]+1;c[2:]+=10**12
 active=np.arange(8);work=0
 for p in (1,2,4,8,12):
  step=10**(12-p);low=c[active]//step*step;high=(c[active]+step-1)//step*step;work+=len(active)*p;active=active[low<=min(high)]
  if len(active)==1:break
 exact=np.flatnonzero(c==min(c));test('source_selection',j,0 if np.array_equal(active,exact) else 1,0,topics(M=(87,88,92),G=(199,)),kind=typ,work=work,fixed_work=96,costs=json.dumps(c.tolist()),selected=json.dumps(active.tolist()),precision=p)
for j in range(30):
 c=rng.integers(0,100,size=(6,3));sw=20;v=c[0].copy();paths=[(i,) for i in range(3)]
 for row in c[1:]:
  w=v[:,None]+sw*(1-np.eye(3,dtype=int))+row;ind=w.argmin(axis=0);paths=[paths[i]+(k,) for k,i in enumerate(ind)];v=w.min(axis=0)
 def cost(p):return sum(c[i,k] for i,k in enumerate(p))+sw*sum(a!=b for a,b in zip(p,p[1:]))
 opt=int(v.min());exact=min(cost(p) for p in product(range(3),repeat=6));chosen=paths[int(v.argmin())];test('dynamic_selection',j,abs(opt-exact),0,topics(M=(88,91,92)),costs=json.dumps(c.tolist()),switch_cost=sw,optimal=opt,greedy=cost(c.argmin(axis=1)),fixed=int(c.sum(axis=0).min()),path=json.dumps(chosen))
# Direction, nonlinear harmonics and winding by integration.
for a in (0.,.2,.4,.8):
 for w in (1.,3.,10.):
  def z(t):return np.cos(w*t)+a*np.cos(2*w*t)+1j*np.sin(w*t)
  def dz(t):return -w*np.sin(w*t)-2*a*w*np.sin(2*w*t)+1j*w*np.cos(w*t)
  T=2*np.pi/w;wind=quad(lambda t:(dz(t)/z(t)).imag,0,T,epsabs=1e-11)[0]/(2*np.pi);mean=quad(lambda t:z(t).real**3,0,T,epsabs=1e-11)[0]/T
  test('direction_integral',f'{a}/{w}',max(abs(wind-1),abs(mean-.75*a)),1e-9,topics(G=(153,154,192),Q=(161,186,187),M=(87,97)),a=a,omega=w,winding=wind,nonlinear_mean=mean,linear_mean=quad(lambda t:z(t).real,0,T)[0]/T)
for fam,rec in data.items():pd.DataFrame(rec).to_csv(D/(fam+'.csv'),index=False)
t=pd.DataFrame(rows);t.to_csv(D/'tests.csv',index=False);inv=pd.read_csv(D/'inventory_R2.csv');inv['R3_test_ids']=[';'.join(sorted(maps[(r.domain,r.no)])) for r in inv.itertuples()];inv['R3_status']=np.where(inv.R3_test_ids!='','REPRESENTATIVE_TEST','NOT_TESTED_R3');inv.to_csv(D/'inventory500.csv',index=False,encoding='utf-8-sig');summary={'seed':20261206,'test_count':len(t),'passed':int(t.passed.sum()),'families':t.groupby('family').passed.agg(['count','sum']).to_dict('index'),'coverage':inv.groupby(['domain','R3_status']).size().unstack(fill_value=0).to_dict('index')};(D/'summary.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary,indent=2));print('failed',t[~t.passed].to_string(index=False))
