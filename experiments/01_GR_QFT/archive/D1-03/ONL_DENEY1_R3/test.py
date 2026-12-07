import numpy as np, sympy as s, mpmath as mp, csv, json
from pathlib import Path
from scipy.optimize import brentq
from scipy.integrate import quad
p=Path(__file__).parent
mp.mp.dps=100

def save(name,rows):
    with (p/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    return rows
# Auxiliary C constraint: V= m^2 q^2/2 + lam q^4/4 + B c^2/2 + eta c^4/4 + g c q^2/2.
q,c,m,lam,B,g,eta=s.symbols('q c m lam B g eta', real=True)
V=m*m*q*q/2+lam*q**4/4+B*c*c/2+eta*c**4/4+g*c*q*q/2
cs=-g*q*q/(2*B)
Veff=s.factor(V.subs(eta,0).subs(c,cs))
assert s.simplify(Veff-(m*m*q*q/2+(lam-g*g/(2*B))*q**4/4))==0
rows=[]
for g0 in [0,.5,1,2]:
 for eta0 in [0,1,4]:
  for q0 in [.1,1,2]:
   B0=1.;l0=1.;m0=1.
   root=brentq(lambda x:B0*x+eta0*x**3+g0*q0*q0/2,-max(1,g0*q0*q0/2),1,xtol=1e-14)
   v=.5*m0*m0*q0*q0+l0*q0**4/4+B0*root**2/2+eta0*root**4/4+g0*root*q0*q0/2
   hess=B0+3*eta0*root**2
   deriv=-g0*q0/hess
   vpp=m0*m0+3*l0*q0*q0+g0*root-(g0*q0)**2/hess
   rows.append(dict(g=g0,eta=eta0,q=q0,C=root,Veff=v,C_hessian=hess,dC_dQ=deriv,Veff_second=vpp,residual=B0*root+eta0*root**3+g0*q0*q0/2))
save('auxiliary.csv',rows)
# Propagator x=p_E^2/M_*^2, m/M_* ratio. Relative truncation error exact algebra.
prop=[]
for mu in [.01,.1,.3,.49,.5,.6]:
 d=1-4*mu**2
 if d>0:
  l=2*mu**2/(1+np.sqrt(d));h=(1+np.sqrt(d))/2;res=1/np.sqrt(d)
 else:l=h=res=None
 prop.append(dict(m_over_M=mu,discriminant=d,light_mass_squared=l,heavy_mass_squared=h,light_residue=res,heavy_residue=-res if res else None))
save('poles.csv',prop)
exp=[]
for u in [.001,.01,.1,.3,.5,1.]:
 mu=.1;r=u**4/(u*u+mu*mu);exact=1/(u*u+mu*mu+u**4);eft=(1-r)/(u*u+mu*mu)
 exp.append(dict(p_over_M=u,r=r,exact=exact,EFT=eft,relative_error=abs(eft/exact-1),analytic_error=r*r))
save('propagator_EFT.csv',exp)
# Floating point light root stable and direct.
prec=[]
for k in [3,6,9,12,17,50,100,150]:
 mu=10.**(-k); direct=(1-np.sqrt(1-4*mu*mu))/2; stable=2*mu*mu/(1+np.sqrt(1-4*mu*mu)); ref=2*mp.mpf(10)**(-2*k)/(1+mp.sqrt(1-4*mp.mpf(10)**(-2*k)))
 prec.append(dict(k=k,direct=direct,stable=stable,ref=mp.nstr(ref,18),relative_error=float(abs(mp.mpf(stable)/ref-1))))
save('ONL_pole_precision.csv',prec)
# spectral dimension R^4 x circles; N is compact geometric count distinct from species count
spec=[]
for n in [0,1,2,4,13]:
 for u in [.01,.1,1,3,10,100]:
  j=np.arange(-1000,1001); w=np.exp(-u*j*j); ds=4+2*n*u*np.dot(j*j,w)/sum(w)
  spec.append(dict(compact_dimensions=n,sigma_over_R2=u,spectral_dimension=ds))
save('spectral_dimension.csv',spec)
# Covariant vacuum threshold from one real scalar per species, identical mass, mu=m.
G=mp.mpf('6.67430e-11'); cSI=mp.mpf(299792458); hbar=mp.mpf('1.054571817e-34'); ev=mp.mpf('1.602176634e-19'); H0=mp.mpf('67.4')*1000/mp.mpf('3.0856775814913673e22'); Om=mp.mpf('.685'); Lambda=3*Om*H0**2/cSI**2; rho=Lambda*cSI**4/(8*mp.pi*G); rho4=rho*(hbar*cSI)**3/(ev*10**9)**4
vac=[]
for N in [1,4,8,16,17,32,64]:
 for mass in [mp.mpf('0.00051099895'),mp.mpf('125.25')]:
  threshold=N*3*mass**4/(128*mp.pi**2)
  vac.append(dict(N=N,mass_GeV=str(mass),abs_threshold_GeV4=mp.nstr(threshold,16),ratio=mp.nstr(threshold/rho4,16)))
save('vacuum.csv',vac)
# cycle no-go and F(t) smooth conformal factor, check Einstein-frame integrated NEC geometric expression.
cycles=[]
A=.35
for d in [0,.1,.3,.6]:
 # F/Mpl^2= exp(2d sin t); a_E=e^(d sin t) a; dt_E=e^(d sin t)dt
 def terms(t):
  f=np.exp(d*np.sin(t)); a=np.exp(A*(1-np.cos(t))); B=A*np.sin(t)+d*np.cos(t); Bp=A*np.cos(t)-d*np.sin(t); H=B/f; dotH=(Bp-d*np.cos(t)*B)/f**2
  return f,a*f,H,dotH
 i=quad(lambda t:-2*terms(t)[3]/terms(t)[1]*terms(t)[0],0,2*np.pi,epsabs=1e-12)[0]
 j=quad(lambda t:-2*terms(t)[2]**2/terms(t)[1]*terms(t)[0],0,2*np.pi,epsabs=1e-12)[0]
 cycles.append(dict(conformal_amplitude=d,weighted_NEC=i,negative_square=j,residual=i-j))
save('cycle_NEC.csv',cycles)
# xi values on actual fixed D (not spectral dim substitute)
save('conformal_xi.csv',[dict(D=D,xi=(D-2)/(4*(D-1))) for D in [2,3,4,5,6,10,17]])
# simple curvature dimensional suppression H0/Planck reduced and EW mass.
Mpl=mp.sqrt(hbar*cSI/(8*mp.pi*G))*cSI**2/(ev*10**9)
Hgev=hbar*H0/(ev*10**9)
summary=dict(Veff=str(Veff),max_constraint_residual=max(abs(x['residual']) for x in rows),max_pole_relative_error=max(x['relative_error'] for x in prec),max_cycle_residual=max(abs(x['residual']) for x in cycles),Lambda=mp.nstr(Lambda,18),rho_J_m3=mp.nstr(rho,18),rho_GeV4=mp.nstr(rho4,18),Mpl_GeV=mp.nstr(Mpl,18),H0_GeV=mp.nstr(Hgev,18),H0_over_Mpl_sq=mp.nstr((Hgev/Mpl)**2,18),H0_over_Higgs_sq=mp.nstr((Hgev/mp.mpf('125.25'))**2,18))
(p/'summary.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary,indent=2));print('aux q=1', [r for r in rows if r['q']==1]);print('poles',prop);print('cycles',cycles);print('vac',vac[0:2],vac[-2:]);print('EFT',exp)
# Self-consistent 4D flat GR with auxiliary C, leading two-derivative theory.
from scipy.integrate import solve_ivp
from math import sqrt

def dynamics(g0,e0):
 def evalV(x):
  cc= -g0*x*x/2 if e0==0 else brentq(lambda y:y+e0*y**3+g0*x*x/2,-max(1,g0*x*x/2),1,xtol=1e-14)
  v=.5*x*x+x**4/4+cc*cc/2+e0*cc**4/4+g0*cc*x*x/2
  return v,x+x**3+g0*cc*x,cc
 x0=1.;v0=0.; vac0=.1;H0=sqrt((evalV(x0)[0]+vac0)/3)
 def fun(t,y):
  x,v,H,N=y;pot,grad,cc=evalV(x);return [v,-3*H*v-grad,-.5*v*v,H]
 ts=np.linspace(0,30,1501); sol=solve_ivp(fun,[0,30],[x0,v0,H0,0],t_eval=ts,rtol=2e-10,atol=2e-12,method='DOP853');assert sol.success
 x,v,H,N=sol.y;pv=np.array([evalV(z)[0] for z in x]);rho=.5*v*v+pv+vac0; cs=np.array([evalV(z)[2] for z in x]);
 return dict(g=g0,eta=e0,H_initial=H0,H_final=H[-1],H_min=min(H),efolds=N[-1],max_constraint_error=max(abs(3*H*H-rho)),max_H_increase=max(np.diff(H)),C_final=cs[-1],Q_final=x[-1])
dyn=[dynamics(g0,e0) for g0 in [0,.5,1,2] for e0 in [0,1,4] if not(g0==2 and e0==0)]
save('selfconsistent_GR.csv',dyn);print('dynamics',dyn)
# ONL adaptive truncation with exact residual certificate on the simple geometric series.
sel=[]
for u in [.001,.01,.1,.3,.5,1,2]:
 r=u**4/(u*u+.1**2)
 for tol in [1e-4,1e-8]:
  if r>=1: order=None; bound=None; decision='reject expansion'
  else:
   order=max(0,int(np.ceil(np.log(tol)/np.log(r)))-1);bound=r**(order+1);decision='low energy' if u<=.3 else 'formal series only; no EFT guarantee'
  sel.append(dict(p_over_M=u,tolerance=tol,r=r,order=order,exact_relative_error=bound,decision=decision))
save('adaptive_order.csv',sel)
