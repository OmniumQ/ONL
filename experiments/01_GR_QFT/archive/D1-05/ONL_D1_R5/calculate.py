import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
import csv, math
from pathlib import Path
out=Path(__file__).parent
c=299792458.; G=6.67430e-11; hbar=1.054571817e-34; e=1.602176634e-19; me=9.1093837139e-31; H0=67.36*1000/3.085677581491367e22; gyr=365.25*86400*1e9; th=1/H0; age=13.797*gyr
m=.3153; dm=.1200/.6736**2; q=m-dm; r=9.2e-5; l=1-m-r
rh0=3*H0**2*c**2/(8*np.pi*G); rp=c**7/(hbar*G**2); tp=np.sqrt(hbar*G/c**5); vol=4*np.pi/3*(c/H0)**3
print('constants',H0,th/gyr,rh0,rp,vol,rh0*vol,3*l*H0**2/c**2)
for name,v in [('Q matter',q),('Q rad',r),('C DM',dm),('C DE',l),('Q sum',q+r),('C sum',dm+l)]:print(name,v,rh0*v,rh0*v*vol)
scales=[]
for n,t in [('1 Planck',tp),('1 electron',hbar/(me*c*c)),('2 Cs',1/9192631770),('3 Hubble',th),('3 age',age)]:
 E=hbar/t; L=c*t; scales.append([n,t,E,E/e,L,E/L**3]); print(scales[-1])
with open(out/'scales.csv','w') as f: w=csv.writer(f);w.writerow(['scale','time_s','energy_J','energy_eV','length_m','characteristic_density_J_m3']);w.writerows(scales)
# x=ln(a). Negative future component, zero and C1 at present. Total conservation sets pressure.
def D(x,s):return m*np.exp(-3*x)+r*np.exp(-4*x)+l-s*max(x,0)**2
def dD(x,s):return -3*m*np.exp(-3*x)-4*r*np.exp(-4*x)-2*s*max(x,0)
# early age in classical model
past=quad(lambda x:1/np.sqrt(D(x,0)),-100,0,epsabs=1e-11)[0]*th/gyr
print('past',past)
rows=[]
for s in [0.01,.1,1,10]:
 xt=brentq(lambda x:D(x,s),0,20,xtol=1e-14)
 # exact endpoint difference from root using expm1; x=xt-u²
 def Dt(u):
  z=u*u
  return m*np.exp(-3*xt)*np.expm1(3*z)+r*np.exp(-4*xt)*np.expm1(4*z)+s*z*(2*xt-z)
 def integr(u):return 2*u/np.sqrt(Dt(u)) if u else 2/np.sqrt(-dD(xt,s))
 future=quad(integr,0,np.sqrt(xt),epsabs=1e-11,epsrel=1e-11)[0]*th/gyr
 # independent scipy quadrature using sin map as check
 def alt(v):
  u=np.sqrt(xt)*np.sin(v);return integr(u)*np.sqrt(xt)*np.cos(v)
 future2=quad(alt,0,np.pi/2,epsabs=1e-11)[0]*th/gyr
 for frac in [.01,.41,1.]:
  B=frac*rp/rh0
  xb=brentq(lambda x:np.log(D(x,s))-np.log(B),-100,-10,xtol=1e-13)
  # integrate from bounce with x=xb+u², exact relative difference avoids cancellation
  def ib(u):
   z=u*u; val=D(xb+z,s); diff=-(m*np.exp(-3*xb)*np.expm1(-3*z)+r*np.exp(-4*xb)*np.expm1(-4*z))/B
   return 2*u/np.sqrt(val*diff) if u else 2/np.sqrt(-dD(xb,s))
  pastb=quad(ib,0,np.sqrt(-xb),epsabs=1e-11,epsrel=1e-10)[0]*th/gyr
  ab=np.exp(xb); rho=frac*rp; deriv=-dD(xb,s); dotH=H0**2*deriv/2
  rows.append([s,frac,np.exp(xt),future,pastb,2*future+pastb,2*(future+pastb),ab,rho,rho*ab**3,(m*np.exp(-3*xb)/B),dotH,1/np.sqrt(dotH),abs(future-future2)])
  print('scenario',rows[-1])
with open(out/'scenarios.csv','w') as f:w=csv.writer(f);w.writerow(['s','bounce_fraction_planck','a_turn','time_to_turn_Gyr','bounce_to_today_Gyr','time_to_next_bounce_Gyr','full_cycle_Gyr','a_bounce','rho_bounce_J_m3','energy_per_present_comoving_m3_J','dust_fraction_bounce','dotH_bounce_s-2','curvature_time_s','quadrature_difference_Gyr']);w.writerows(rows)
# reversible interaction between two dust components; all derivative rates in Q time
f0=q/m
for s in [.01,.1,1,10]:
 xt=brentq(lambda x:D(x,s),0,20); print('transfer',s,[(k,1/(1+np.exp(-(np.log(f0/(1-f0))+k*xt**2)))) for k in [-1,0,1]])
# Coupled dimensionless evolution near future turnaround, independent of quadrature.
from scipy.integrate import solve_ivp
coupled=[]
for s in [.1,1.,10.]:
 for k in [-1.,0.,1.]:
  def rhs(t,y):
   x,H,Q,C,R=y; M=Q+C; f=Q/M; j=2*k*max(x,0)*H*M*f*(1-f)
   return [H,-.5*(3*M+4*R+2*s*max(x,0)), -3*H*Q+j,-3*H*C-j,-4*H*R]
  def turn(t,y):return y[1]
  turn.direction=-1;turn.terminal=True
  sol=solve_ivp(rhs,(0,100),[0,1,q,dm,r],events=turn,rtol=2e-11,atol=2e-13,max_step=.025)
  x,H,Q,C,R=sol.y[:,-1]; constraint=np.max(np.abs(sol.y[1]**2-(sol.y[2]+sol.y[3]+sol.y[4]+l-s*np.maximum(sol.y[0],0)**2)))
  row=[s,k,sol.t[-1]*th/gyr,np.exp(x),Q/(Q+C),constraint]; coupled.append(row);print('ODE',row)
with open(out/'coupled.csv','w') as f:w=csv.writer(f);w.writerow(['s','k','turn_Gyr','a_turn','Q_fraction_of_dust','max_constraint_residual']);w.writerows(coupled)
