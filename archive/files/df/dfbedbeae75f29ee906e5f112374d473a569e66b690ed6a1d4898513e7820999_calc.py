import numpy as np, mpmath as mp, csv, math
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq
from pathlib import Path
p=Path(__file__).parent
mp.mp.dps=100
c=mp.mpf('299792458'); G=mp.mpf('6.67430e-11'); h=mp.mpf('6.62607015e-34'); hb=h/(2*mp.pi); secG=mp.mpf('31557600')*10**9
H=mp.mpf('67.36')*1000/mp.mpf('3.0856775814913673e22'); th=float(1/H/secG)
Om=.3153; Or=.000092; Ol=1-Om-Or; Ocd=.1200/.6736**2; Oq=Om-Ocd
q0=.5*Om+Or-Ol; Lam=3*H**2*mp.mpf(str(Ol))/c**2
rho=3*H**2*c**2/(8*mp.pi*G)
print('Hubble Gyr',th,'q0',q0,'Lambda',float(Lam),'rho',float(rho),'Oq',Oq,'Ocd',Ocd,'Ol',Ol)
def write(name,header,rows):
 with (p/name).open('w') as f:
  w=csv.writer(f);w.writerow(header);w.writerows(rows)
# exact Kottler static coordinate interval, illustrative Earth mass parameter and radius
GM=mp.mpf('3.986004418e14'); R=mp.mpf('6371000'); dt=mp.mpf('.6')
x=-2*GM/(c**2*R); y=-Lam*R**2/3
L2=mp.sqrt(1+x); L4=mp.sqrt(1+x+y); diff=y/(L4+L2)
print('Kottler',*[mp.nstr(a,20) for a in (x,y,L2,L4,dt*L2,dt*(L2-1),dt*diff,mp.mpf('9192631770')*dt*L4)])
print('logs',mp.nstr(mp.log1p(x)/2,18),mp.nstr(mp.log1p(y/(1+x))/2,18))
rows=[]
for r in [1,1000,6371000,149597870700]:
 z=mp.mpf(str(q0))*(H*r/c)**2
 d=dt*z/(mp.sqrt(1+z)+1)
 rows.append([r,mp.nstr(z,25),mp.nstr(d,25)])
print('Fermi',rows);write('clock.csv',['Fermi_r_m','metric_correction','delta_tau_s_for_0.6s'],rows)
# same common time scale reference, exact counts for Cs and Compton phase
for name,T in [('Planck',mp.sqrt(hb*G/c**5)),('electron',hb/(mp.mpf('9.1093837139e-31')*c**2)),('Cs_period',1/mp.mpf('9192631770')),('Hubble',1/H)]:
 print(name,'T',mp.nstr(T,15),'reg',mp.nstr(dt*L4/T,15),'E_eV',mp.nstr(hb/T/mp.mpf('1.602176634e-19'),15))
# standard baseline using N; x is Q fraction of dust; conservative exchange Q<->C dust only
D=lambda N: Or*np.exp(-4*N)+Om*np.exp(-3*N)+Ol
x0=Oq/Om
f=lambda N,x: (Or*np.exp(-4*N)+Om*np.exp(-3*N)*x)/D(N)
phase=lambda f: 2*np.arctan2(np.sqrt(1-f),np.sqrt(f))
f0=f(0,x0); delta0=phase(f0)
wq=Or/(3*(Oq+Or)); wc=-Ol/(Ocd+Ol)
d0=3*(wq-wc)*np.sqrt(f0*(1-f0))
print('phase0',delta0,delta0*180/np.pi,'d/dN',d0,'d/dGyr',d0/th,'Kcrit',d0/(1-np.sin(delta0)))
rows=[]
for a in [1e-8,1e-4,1e-3,.1,.25,.5,1,2,10,100,1e4]:
 N=np.log(a); ff=f(N,x0); tt=quad(lambda n: th/np.sqrt(D(n)),0,N,epsabs=1e-10)[0]
 rows.append([a,tt,ff,phase(ff)*180/np.pi])
print('baseline',rows);write('phase.csv',['a','time_from_today_Gyr','Q_fraction','phase_deg'],rows)
for deg in [160,170,179,179.9,179.99]:
 n=brentq(lambda N: phase(f(N,x0))-np.deg2rad(deg),0,20)
 t=quad(lambda N:th/np.sqrt(D(N)),0,n,epsabs=1e-10)[0]
 print('threshold',deg,np.exp(n),t)
# integrate joint N and x in time units H0*t. solve energy and pressure simultaneously via algebraic D
rows=[]
for k in [-2,-1,0,1,2]:
 def rhs(u,Y):
  N,x=Y; h=np.sqrt(D(N));return [h,k*h*x*(1-x)]
 times=np.array([0,10,50,100])/th
 sol=solve_ivp(rhs,[0,times[-1]],[0,x0],t_eval=times,rtol=1e-11,atol=1e-13,method='DOP853')
 for t,N,x in zip(times*th,*sol.y):
  ex=1/(1+(1/x0-1)*np.exp(-k*N)); rows.append([k,t,N,x,f(N,x),phase(f(N,x))*180/np.pi,np.sqrt(D(N)),abs(ex-x)])
print('joint', [r for r in rows if r[1]==50 or r[1]==100]);print('max logistic err',max(r[-1] for r in rows));write('coupled.csv',['k','Gyr','N','Q_dust_fraction','Q_total_fraction','phase_deg','H_over_H0','analytic_x_error'],rows)
# independent illustrative phase model measured tangent in N, constant coefficients not actual physical evolution
rows=[]
for K in [0,.1,.3,.5,.6,1,2]:
 A=d0+K*np.sin(delta0); period=2*np.pi/np.sqrt(A*A-K*K) if A>K else np.inf
 # for ongoing slips, future elapsed time one full turn via coupled N integration using N coordinate as independent variable
 t=np.inf
 if np.isfinite(period):
  t=quad(lambda n: th/np.sqrt(D(n)),0,period,epsabs=1e-9)[0]
 rows.append([K,A,period,t])
print('Adler',rows);write('adler.csv',['K','Delta','period_N','one_turn_future_Gyr'],rows)
