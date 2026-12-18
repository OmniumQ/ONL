from pathlib import Path
import numpy as np, math, csv, json
from scipy.integrate import solve_ivp, quad
from scipy.linalg import expm
from scipy.optimize import brentq
from scipy.special import logsumexp
import mpmath as mp
P=Path(__file__).parent
mp.mp.dps=95
out={}
def save(name,rows):
 with (P/(name+'.csv')).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
 out[name]=rows
# Reference Planck 2018 baseline, radiation omitted at z<=3; no UST constants.
c=299792458.; G=6.67430e-11; h=6.62607015e-34; hb=h/(2*np.pi); eV=1.602176634e-19; Href=67.4*1000/3.085677581491367e22; Om=.315; OL=1-Om; rc=3*Href**2*c*c/(8*np.pi*G); lam=3*OL*Href**2/c**2; vGeV=rc*OL*(hb*c)**3/(1e9*eV)**4
out['constants']={'H_ref_s-1':Href,'rho_crit_J_m-3':rc,'rho_Lambda_J_m-3':rc*OL,'Lambda_m-2':lam,'rho_Lambda_GeV4':vGeV,'vacuum_energy_scale_meV':vGeV**.25*1e12}
clocks=[('Planck time',math.sqrt(hb*G/c**5)),('electron reduced Compton time',hb/(9.1093837139e-31*c*c)),('Cs transition period',1/9192631770),('Hubble time',1/Href)]
save('clocks',[dict(scale=n,seconds=t,ratio_to_Planck=t/clocks[0][1]) for n,t in clocks])
# one-loop scalar threshold magnitude at mu=m in MSbar: 3 m^4/(128 pi^2)
save('vacuum_thresholds',[dict(mass_GeV=m,label=n,scalar_threshold_GeV4=3*m**4/(128*np.pi**2),ratio_to_observed=3*m**4/(128*np.pi**2)/vGeV) for n,m in [('electron mass scale (scalar proxy)',.00051099895),('Higgs mass scale (one real scalar proxy)',125.25),('1000 GeV scalar',1000.)]])
# cancellation benchmark with correct independently specified target, not a prediction
mpv=mp.mpf(str(vGeV)); M=mp.mpf('125.25'); B=3*M**4/(128*mp.pi**2)
out['vacuum_cancellation']={'target':str(mpv),'threshold':str(B),'direct_float':float(B+mpv)-float(B),'high_precision_residual':str(B+mpv-B),'log10_ratio':float(mp.log10(B/mpv))}
# Euclidean heat kernel R^4 x (S^1)^n, u=s/R^2; use Poisson dual for u small.
rows=[]
for u in [1e-4,.01,.1,.3,1,2,3,5,10,100]:
 n=np.arange(-max(10,int(np.ceil(10/np.sqrt(u)))),max(10,int(np.ceil(10/np.sqrt(u))))+1,dtype=float)
 w=np.exp(-u*n*n); add=2*u*np.dot(n*n,w)/w.sum()
 for k in [0,1,2]:rows.append(dict(s_over_R2=u,muR=1/np.sqrt(u),compact_dimensions=k,spectral_dimension=4+k*add))
save('dimension',rows)
# background effective fluid model (Q vacuum-like, C pressureless; independent bare Lambda optional)
# N=ln a, densities normalized to reference rho_crit, same initial values at z=3.
# rates always positive, J net Q->C, local equilibrium feedback nonlinear.
N0=-np.log(4); N1=np.log(4); y0=np.array([Om*64,OL]); ns=np.linspace(N0,N1,1001)
def rates(N,cq,k,eta,osc):
 C,Q=cq; f=C/(C+Q); a=k*(1+osc*np.sin(8*N))*(1+eta*(1-f)**2); b=k*(1-osc*np.sin(8*N))*(1+eta*f*f);return a,b
def rhs(N,y,k,eta,osc):
 C,Q=y[:2]; a,b=rates(N,(C,Q),k,eta,osc); j=a*Q-b*C; return np.array([-3*C+j,-j,3*C])
rows=[]; profiles=[]
for label,k,eta,osc in [('LCDM',0,0,0),('weak linear',.01,0,0),('linear',.1,0,0),('mixed',.1,2,.6),('fast linear',10,0,0),('fast mixed',10,2,.6)]:
 sol=solve_ivp(rhs,[N0,N1],[*y0,0],args=(k,eta,osc),method='Radau',rtol=2e-10,atol=2e-12,dense_output=True)
 assert sol.success
 Y=sol.sol(ns); C,Q,I=Y; J=np.array([rates(t,(x,y),k,eta,osc)[0]*y-rates(t,(x,y),k,eta,osc)[1]*x for t,x,y in zip(ns,C,Q)])
 today=sol.sol(0); E=np.sqrt(today[:2].sum()); frac=today[1]/today[:2].sum();
 def H(N):return np.sqrt(sum(sol.sol(N)[:2]))
 def q(N):
  a,b=sol.sol(N)[:2];return -1+1.5*a/(a+b)
 zacc=np.nan
 if q(N0)*q(0)<0:zacc=np.exp(-brentq(q,N0,0))-1
 # distance integral dimensionless relative to c/Href
 dist=quad(lambda z:1/H(-np.log1p(z)),0,1,epsabs=1e-10)[0]
 rows.append(dict(model=label,k=k,eta=eta,osc=osc,H_today_km_s_Mpc=67.4*E,Q_fraction_today=frac,q_today=q(0),z_acc=zacc,DL_z1_Gpc=2*c/Href/3.085677581491367e25*dist,minimum_density=float(Y[:2].min()),conservation_abs=float(np.max(np.abs(C+Q+I-y0.sum()))),J_min=J.min(),J_max=J.max(),H_at_a4=67.4*H(N1)))
 for a in [.25,.5,1,2,4]:
  C,Q,I=sol.sol(np.log(a)); profiles.append(dict(model=label,a=a,C=C,Q=Q,H=67.4*np.sqrt(C+Q),q=-1+1.5*C/(C+Q)))
save('cosmology',rows);save('cosmology_profiles',profiles)
# exact linear transfer using expm, dual gear Strang split expansion and exact exchange
rows=[]
for k in [.1,1,10,100,1000]:
 A=np.array([[-3-k,k],[k,-k]]); B=np.array([[-k,k],[k,-k]]); duration=-N0; exact=expm(A*duration)@y0
 for steps in [32,128,512,2048]:
  dt=duration/steps; expd=np.array([np.exp(-1.5*dt),1]); # exact exchange, stable for arbitrary k dt
  p=-np.expm1(-2*k*dt)/2; y=y0.copy()
  for _ in range(steps):
   y*=expd; y=y+p*np.array([y[1]-y[0],y[0]-y[1]]);y*=expd
  rows.append(dict(k=k,steps=steps,dt=dt,relative_error=np.linalg.norm(y-exact)/np.linalg.norm(exact),minimum=float(y.min()),explicit_exchange_stable=bool(k*dt<=1),exact_C=exact[0],exact_Q=exact[1]))
save('dual_gear',rows)
# local quantum two-mode boson, N=2 sector. Basis |2,0>, |1,1>, |0,2>. Kerr nonlinearity.
rows=[]; trajectories=[]
for U in [0.,.5,2.,8.]:
 for mode in ['constant','mixed']:
  D=np.diag([U,0,U]); K=np.array([[0,np.sqrt(2),0],[np.sqrt(2),0,np.sqrt(2)],[0,np.sqrt(2),0]])
  def ham(t):return D+(.5 if mode=='constant' else .5+.3*np.sin(3*t))*K
  ts=np.linspace(0,20,2001)
  sol=solve_ivp(lambda t,y:-1j*ham(t)@y,[0,20],np.array([1+0j,0j,0j]),t_eval=ts,rtol=1e-11,atol=1e-13,method='DOP853'); p=abs(sol.y)**2; nq=np.array([2,1,0])@p; nc=2-nq
  probs=p.clip(1e-300); ent=-np.sum(p*np.log2(probs),axis=0); current=np.array([2*np.real(np.vdot(sol.y[:,i],np.diag([2,1,0])@(-1j*ham(t)@sol.y[:,i]))) for i,t in enumerate(ts)])
  energy=np.array([np.real(np.vdot(sol.y[:,i],ham(t)@sol.y[:,i])) for i,t in enumerate(ts)])
  workrate=np.array([0 if mode=='constant' else .9*np.cos(3*t)*np.real(np.vdot(sol.y[:,i],K@sol.y[:,i])) for i,t in enumerate(ts)])
  from scipy.integrate import simpson
  rows.append(dict(U=U,profile=mode,max_transfer=float(nc.max()/2),max_entanglement_entropy_bits=float(ent.max()),max_mutual_information_bits=float(2*ent.max()),norm_error=float(abs(p.sum(axis=0)-1).max()),current_min=float(current.min()),current_max=float(current.max()),energy_balance_error=float(abs(energy[-1]-energy[0]-simpson(workrate,x=ts)))))
  for idx in range(0,len(ts),100):trajectories.append(dict(U=U,profile=mode,t=ts[idx],nQ=nq[idx],nC=nc[idx],entropy=ent[idx]))
save('quantum_exchange',rows);save('quantum_trajectories',trajectories)
# GR+classical scalar effective field model with local quartic inter-sector coupling, same initial total energy, bare rho_Lambda=0.1 test.
# In reduced Planck units H^2=rho/3, V=.5(q^2+c^2)+g/2 q^2 c^2; both fields have canonical kinetic.
rows=[]
for g in [0,.5,2,8]:
 for init in ['Q','mixed']:
  q0,c0=(.2,0) if init=='Q' else (.1,.1); vc0=0; vq0=np.sqrt(2*(.1-.5*(q0*q0+c0*c0)-g/2*q0*q0*c0*c0)); y0s=[q0,c0,vq0,vc0,0,np.sqrt(.2/3),0];
  def rhs_s(t,y):
   q,cq,u,v,N,H,I=y; return [u,v,-3*H*u-q-g*q*cq*cq,-3*H*v-cq-g*cq*q*q,H,-.5*(u*u+v*v),3*H*(u*u+v*v)]
  sol=solve_ivp(rhs_s,[0,30],y0s,rtol=1e-10,atol=1e-12,method='DOP853',dense_output=True); t=np.linspace(0,30,2001); q,cq,u,v,N,H,I=sol.sol(t); rho=.1+.5*(u*u+v*v+q*q+cq*cq)+g/2*q*q*cq*cq
  J=-g*q*q*cq*v # contribution from coupling to C free energy derivative
  rows.append(dict(g=g,init=init,a_final=np.exp(N[-1]),H_final=H[-1],bare_Lambda_floor=np.sqrt(.1/3),max_Friedmann_residual=float(np.max(abs(3*H*H-rho))),conservation_abs=float(np.max(abs(rho+I-.2))),J_min=float(J.min()),J_max=float(J.max())))
save('scalar_GR',rows)
# Bianchi consequence: fixed bare Lambda cannot be screened by positive canonical matter; verified for scalar models.
(P/'summary.json').write_text(json.dumps(out,indent=2,ensure_ascii=False,allow_nan=True),encoding='utf8')
for key in ['constants','clocks','vacuum_thresholds','vacuum_cancellation','cosmology','quantum_exchange','scalar_GR']:
 print(key, json.dumps(out[key],ensure_ascii=False))
print('dual gear sample',[(r['k'],r['steps'],r['relative_error']) for r in out['dual_gear'] if r['steps'] in [32,2048]])
