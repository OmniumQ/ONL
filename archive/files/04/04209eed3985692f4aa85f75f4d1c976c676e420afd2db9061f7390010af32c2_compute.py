from pathlib import Path
import csv,json,math
import numpy as np
from scipy.integrate import solve_ivp,quad
from scipy.linalg import expm
import mpmath as mp
P=Path(__file__).parent
A=.35; T=2*np.pi; H0=67.4*1000/3.085677581491367e22;c=299792458.;G=6.67430e-11;hb=1.054571817e-34
L=3*.685; D0=3*.265; B0=3*.05

def write(n,r):
 with (P/n).open('w',newline='',encoding='utf-8-sig') as f:
  w=csv.DictWriter(f,fieldnames=list(r[0]));w.writeheader();w.writerows(r)
def bg(t):return np.exp(2*A*np.sin(t/2)**2),A*np.sin(t),A*np.cos(t)
# theta=H0*t; densities in reduced Planck mass squared times H0 squared. Q classical mean field; C=DM+DE+baryon+reconstructed other.
rows=[];paths=[]
for lam in [0.,1.,4.]:
 for b in [0.,.1,.3]:
  def rhs(t,y):
   ph,v,d=y;a,h,hd=bg(t)
   return [v,-3*h*v-ph-lam*ph**3-b*d,(-3*h+b*v)*d]
  sol=solve_ivp(rhs,[0,3*T],[.2,.1,D0],rtol=2e-11,atol=2e-13,dense_output=True,method='DOP853',max_step=.08);assert sol.success
  t=np.linspace(0,3*T,3001);ph,v,d=sol.sol(t);a,h,hd=bg(t);V=.5*ph**2+lam/4*ph**4;rq=.5*v*v+V;pq=.5*v*v-V;rb=B0/a**3
  ro=3*h*h-rq-d-rb-L;po=-2*hd-3*h*h-pq+L;j=b*v*d;dmd=D0*a**-3*np.exp(b*(ph-.2))
  qprime=v*(-3*h*v-b*d);dp=(-3*h+b*v)*d;bp=-3*h*rb;con=6*h*hd-qprime-dp-bp+3*h*(ro+po)
  rows.append(dict(lam=lam,b=b,other_min=float(ro.min()),other_max=float(ro.max()),NEC_other_min=float((ro+po).min()),transfer_min=float(j.min()),transfer_max=float(j.max()),DM_exact_error=float(np.max(abs(d-dmd))),other_conservation_max=float(np.max(abs(con))),Q_start=float(rq[0]),Q_cycle1=float(rq[1000]),Q_cycle2=float(rq[2000]),Q_cycle3=float(rq[-1]),DM_end=float(d[-1])))
  if lam==1 and b==.3:
   for i in range(len(t)):paths.append(dict(theta=t[i],a=a[i],H=h[i],rho_Q=rq[i],rho_DM=d[i],rho_DE=L,rho_b=rb[i],rho_other=ro[i],p_other=po[i],J=j[i],rho_total=3*h[i]**2,NEC_total=-2*hd[i]))
write('sectors.csv',rows);write('cycle_path.csv',paths)
anec=quad(lambda t:-2*bg(t)[2]/bg(t)[0],0,T,epsabs=1e-12)[0];anec2=quad(lambda t:-2*bg(t)[1]**2/bg(t)[0],0,T,epsabs=1e-12)[0]
# Two minimally coupled scalar modes on prescribed periodic geometry; second mode C-other proxy, not DM/DE realization.
I=np.eye(2);Z=np.zeros((2,2));J=np.block([[Z,I],[-I,Z]])
def mat(t,k,g,profile):
 a,h,hd=bg(t);z=k*k/a**2-1.5*hd-2.25*h*h
 mix=g*(np.sin(t) if profile=='single' else (np.sin(t)+.5*np.sin(2*t))/np.sqrt(1.25)) if profile!='off' else 0.
 W=np.array([[1.2**2+z,mix],[mix,1.6**2+z]])
 return np.block([[Z,I],[-W,Z]])
def mon(k,g,profile,tol=2e-11):
 sol=solve_ivp(lambda t,y:(mat(t,k,g,profile)@y.reshape(4,4)).ravel(),[0,T],np.eye(4).ravel(),rtol=tol,atol=tol/100,method='DOP853',max_step=.15);assert sol.success
 return sol.y[:,-1].reshape(4,4)
def observ(M,k,n):
 w=np.sqrt(np.array([1.2**2,1.6**2])+k*k-1.5*A);V0=np.diag(np.r_[.5/w,.5*w]);Mn=np.linalg.matrix_power(M,n);V=Mn@V0@Mn.T
 Ns=.5*(w*np.diag(V)[:2]+np.diag(V)[2:]/w)-.5;nu=np.sqrt(max(.25,np.linalg.det(V[np.ix_([0,2],[0,2])])));x=max(0.,nu-.5);S=((x+1)*np.log2(x+1)-x*np.log2(x)) if x>0 else 0.
 return float(Ns[0]),float(Ns[1]),float(w@Ns),float(2*S)
mods=[]
for k in np.linspace(0,4,81):
 for pr,g in [('off',0.),('single',.35),('mixed',.35)]:
  M=mon(k,g,pr);rad=max(abs(np.linalg.eigvals(M)));n1=observ(M,k,1);n10=observ(M,k,10)
  mods.append(dict(k=k,profile=pr,g=g,spectral_radius=rad,mu=max(0,np.log(rad)/T),symplectic_error=np.max(abs(M.T@J@M-J)),NQ1=n1[0],NC1=n1[1],E1=n1[2],I1_bits=n1[3],NQ10=n10[0],NC10=n10[1],E10=n10[2],I10_bits=n10[3]))
write('floquet.csv',mods);kpeak=max((x for x in mods if x['profile']=='mixed'),key=lambda x:x['mu'])['k'];cyc=[]
for k in sorted(set([0.,2.,kpeak])):
 for pr,g in [('off',0.),('single',.35),('mixed',.35)]:
  M=mon(k,g,pr);M2=mon(k,g,pr,2e-13)
  for n in [1,2,5,10,20]:
   obs=observ(M2,k,n);cyc.append(dict(k=k,profile=pr,cycle=n,NQ=obs[0],NC=obs[1],exc_energy=obs[2],mutual_info=obs[3],monodromy_convergence=np.max(abs(M-M2))))
write('repeated_cycles.csv',cyc)
# Adaptive step selection vs fixed symplectic midpoint exponential; work = expm calls, local estimator not rigorous global bound.
k=kpeak;g=.35;pr='mixed';ref=mon(k,g,pr,2e-13)
def step(t,h):return expm(h*mat(t+h/2,k,g,pr))
def fixed(n):
 M=np.eye(4);h=T/n
 for i in range(n):M=step(i*h,h)@M
 return M,n
def adaptive(tol):
 M=np.eye(4);t=0.;h=T/16;cnt=0;hs=[];rej=0
 while t<T-1e-14:
  h=min(h,T-t);F=step(t,h);B=step(t+h/2,h/2)@step(t,h/2);cnt+=3;err=np.linalg.norm(B-F)/3;target=tol*h/T
  if err<=target:M=B@M;t+=h;hs.append(h)
  else:rej+=1
  h*=min(2.,max(.2,.9*(target/max(err,1e-30))**.5))
 return M,cnt,len(hs),rej,min(hs),max(hs)
perf=[]
for n in [64,128,256,512,1024,2048]:
 M,w=fixed(n);perf.append(dict(method='fixed',parameter=n,expm=w,accepted=n,rejected=0,min_step=T/n,max_step=T/n,error=np.linalg.norm(M-ref),symplectic_error=np.max(abs(M.T@J@M-J))))
for tol in [1e-3,1e-4,1e-5]:
 M,w,ac,r,mn,mx=adaptive(tol);perf.append(dict(method='adaptive',parameter=tol,expm=w,accepted=ac,rejected=r,min_step=mn,max_step=mx,error=np.linalg.norm(M-ref),symplectic_error=np.max(abs(M.T@J@M-J))))
write('adaptive.csv',perf)
D=[]
for sig in [.1,1.,10.]:
 for theta in np.linspace(0,T,13):
  R=np.exp(.6*np.sin(theta));u=sig/R**2;n=np.arange(-400,401);weights=np.exp(-u*n*n);ds=4+2*u*np.sum(n*n*weights)/np.sum(weights);D.append(dict(sigma=sig,theta=theta,R=R,ds=ds))
write('dimension.csv',D)
mp.mp.dps=120;limits=[]
for n in [6,12,17,30,50,100]:
 e=10.**-n;em=mp.mpf(10)**(-n);exact=mp.expm1(2*mp.mpf('.35')*mp.sin(em/2)**2);v=math.expm1(2*A*math.sin(e/2)**2);naive=math.exp(A*(1-math.cos(e)))-1
 limits.append(dict(eps=e,a_minus_1_direct=naive,a_minus_1_ONL=v,relative_error=float(abs(mp.mpf(v)/exact-1)),gamma=1/math.sqrt(e*(2-e)),mass_scaled_energy=1/math.sqrt(2-e),E_minus_p_over_m=math.sqrt(e/(2-e))))
write('limits.csv',limits)
summary=dict(A=A,period_Gyr=T/H0/(365.25*86400*1e9),a_max=float(np.exp(2*A)),ANEC=anec,ANEC_identity=anec2,R_at_bounce=6*A,K_at_bounce=12*A*A,Lambda_SI=3*.685*H0**2/c**2,rho_lambda_Jm3=3*.685*H0**2*c*c/(8*np.pi*G),times_s=[math.sqrt(hb*G/c**5),hb/(9.1093837139e-31*c*c),1/9192631770,1/H0],kpeak=kpeak,lambda_density=L,DM_start=D0,baryon_start=B0)
for p in ['off','single','mixed']:
 r=[z for z in mods if z['profile']==p];peak=max(r,key=lambda z:z['mu']);summary[p]=dict(unstable=sum(z['mu']>1e-7 for z in r),peak=peak,max_symplectic_error=max(z['symplectic_error'] for z in r))
(P/'summary.json').write_text(json.dumps(summary,indent=2,default=lambda x:x.item()));print(json.dumps(summary,indent=2,default=lambda x:x.item()));print('SECTORS',rows);print('PERF',perf)
