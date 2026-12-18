from pathlib import Path
import numpy as np,pandas as pd,mpmath as mp,json
from scipy.integrate import quad,solve_ivp
from scipy.linalg import expm
P=Path(__file__).parent;B=P/'inputs' if (P/'inputs').exists() else Path('/mnt/data');mp.mp.dps=200; rng=np.random.default_rng(20261207);rows=[]
def chk(g,t,e,tol=1e-10):
 e=float(abs(e));rows.append(dict(group=g,test=t,error=e,tolerance=tol,passed=bool(np.isfinite(e) and e<=tol)))
def save(n,d):pd.DataFrame(d).to_csv(P/(n+'.csv'),index=False)
# Diagnose prior spectral outlier without modifying original tolerance or result. Stable rational form of Schur inverse.
a=[]
for r in pd.read_csv(P/'positive_spectral_completion.csv').itertuples():
 m,g,p=map(lambda x:mp.mpf(str(x)),[r.m_over_M,r.g,r.p_over_M]);z=p*p;Z=1+g*g;ref=1/(m*m+z-g*g/Z*z*z/(1+z));x=float(z);gg=float(g);mm=float(m);stable=1/(mm*mm+x-(gg*gg/(1+gg*gg))*x*x/(1+x));err=float(abs(mp.mpf(stable)/ref-1));chk('spectral_stable','rationalized Schur',err,1e-14);a.append(dict(m=float(m),g=gg,p=float(p),stable=stable,reference=mp.nstr(ref,30),relative_error=err))
save('spectral_precision',a)
# Archived old ultra-relativistic mass & angles: invariant and directional near-source limit.
a=[]
for r in pd.read_csv(B/'ONL_D1_R9/collision.csv').itertuples():
 eps=mp.power(10,-r.k);theta=eps**r.q;ref=4*(eps*(2-eps)+(1-eps)**2*mp.sin(theta/2)**2);e=10.**(-r.k);val=4*(e*(2-e)+(1-e)**2*np.sin(e**r.q/2)**2);err=float(abs(mp.mpf(val)/ref-1));chk('relativity','collision invariant',err,1e-14);a.append(dict(k=r.k,q=r.q,s_over_E2=val,relative_error=err,archive_error=abs(val-r.s_over_E2)/val))
save('relativistic_recheck',a)
# Higgs-like mass scaling at fixed E, not a physical variation of vacuum in current universe.
a=[]
for scale in [1,.1,.01,.001,1e-6,1e-12,1e-30,0]:
 ratio=.00051099895*scale;d=ratio*ratio;proper=ratio;speedgap=d/(1+np.sqrt(1-d));a.append(dict(vev_ratio=scale,mass_GeV=ratio,proper_time_ratio=proper,one_minus_beta=speedgap,trace_ratio=d))
 chk('relativity','stable speed gap identity',abs(speedgap*(2-speedgap)-d),1e-20)
save('mass_time_scaling',a)
# R10 trace: same conventional classical gas, no trace anomaly in this model.
for r in pd.read_csv(B/'ONL_D1_R10/trace.csv').itertuples():
 e=r.epsilon;chk('relativity','trace near source',abs(e*(2-e)-r.trace_over_rho)/r.trace_over_rho,1e-14)
# Old compactification heat trace with Poisson duality, exact known formula for u small.
a=[]
for r in pd.read_csv(B/'ONL_DENEY1_R3/spectral_dimension.csv').itertuples():
 u=r.sigma_over_R2;n=r.compact_dimensions
 if u<1:
  k=np.arange(-30,31);v=np.pi**2/u;w=np.exp(-v*k*k);add=1-2*v*np.dot(k*k,w)/sum(w)
 else:
  k=np.arange(-100,101);w=np.exp(-u*k*k);add=2*u*np.dot(k*k,w)/sum(w)
 d=4+n*add;chk('spectral_dimension','Poisson dual heat kernel',d-r.spectral_dimension,1e-10);a.append(dict(compact_dimensions=n,u=u,spectral_dimension=d))
save('heat_kernel',a)
# Vacuum cancellation preserved, not predicted, directional data kept separately. Old actual thresholds.
a=[]
for r in pd.read_csv(B/'ONL_DENEY1_R3/vacuum.csv').itertuples():
 m=mp.mpf(str(r.mass_GeV));T=r.N*3*m**4/(128*mp.pi**2);rho=mp.mpf('2.51927378557971977e-47');err=float(abs((T+rho-T)/rho-1));chk('vacuum','high precision cancellation',err,1e-100);a.append(dict(N=r.N,mass_GeV=float(m),threshold=mp.nstr(T,30),target=mp.nstr(rho,20),ratio=mp.nstr(T/rho,20),float_residual=float(T+rho)-float(T),relative_error=err))
save('vacuum_recheck',a)
# Strict one-way closed unitary constraint. General unequal blocks, one-way forbidden finite dimension.
a=[]
for n in [3,5,10,20,64]:
 for k in [1,n//2,n-1]:
  X=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n));U,_=np.linalg.qr(X);l=np.linalg.norm(U[:k,k:],'fro')**2;r=np.linalg.norm(U[k:,:k],'fro')**2;chk('unitarity','one way block identity',l-r,1e-11);a.append(dict(n=n,k=k,forward=l,backward=r,abs_diff=abs(l-r)))
save('one_way',a)
# Noise-energy ledger on initial coherent state, unlike zero energy state in run.py.
a=[];H=np.array([[0,1,0],[1,0,.5],[0,.5,0.]]);D=np.diag([1.,0,-1]);psi=np.array([1.,1.,0.])/np.sqrt(2);rho0=np.outer(psi,psi).astype(complex);E0=np.trace(H@rho0).real
for sig in [0,.1,.5,1,3]:
 def f(t,y):
  rho=y[:9].reshape(3,3);c=D@rho-rho@D;L=-sig**2/2*(D@c-c@D);return np.r_[(-1j*(H@rho-rho@H)+L).ravel(),np.trace(H@L)]
 sol=solve_ivp(f,(0,4),np.r_[rho0.ravel(),0j],rtol=1e-11,atol=1e-13,method='DOP853');rho=sol.y[:9,-1].reshape(3,3);E=np.trace(H@rho).real;noise=sol.y[-1,-1].real;chk('probability','energy exchange ledger',E-E0-noise,1e-10);chk('probability','density positivity',max(0,-np.linalg.eigvalsh(rho)[0]));a.append(dict(sigma=sig,initial_energy=E0,final_energy=E,noise_exchange=noise,trace=np.trace(rho).real))
save('stochastic_energy',a)
# Finite source-coupling infinite tower: bounded B and exact Schur tail upper bound.
a=[]
for r in [.5,.8,.95]:
 for x in [.001,.1,1,10]:
  # C_j=j+1, b_j=g sqrt(1-r^2) r^j; |B|=g.
  g=.5;ref=mp.nsum(lambda j:mp.mpf(str(g))**2*(1-mp.mpf(str(r))**2)*mp.mpf(str(r))**(2*j)/(mp.mpf(str(x))+j+1),[0,mp.inf]);
  for N in [4,16,64,128]:
   j=np.arange(N);s=np.sum(g*g*(1-r*r)*r**(2*j)/(x+j+1));bound=g*g*r**(2*N)/(x+N+1);err=float(abs(ref-mp.mpf(s)));chk('infinite','Schur tail plus rounding',max(0,err-bound),1e-15);a.append(dict(r=r,x=x,N=N,tail_error=err,bound=bound))
save('infinite_schur',a)
save('extra_checks',rows);df=pd.DataFrame(rows);print(df.groupby('group').passed.agg(['count','sum']));print(df[~df.passed]);print('total',len(df),int(df.passed.sum()))
