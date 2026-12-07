import numpy as np, csv
from scipy.integrate import solve_ivp
from pathlib import Path
out=Path(__file__).parent
# Reduced Planck units. Scalar-only FLRW, initial rho fixed, phi amplitude fixed.
rho0=3e-4; A=.03; H0=np.sqrt(rho0/3)
def run(f,rtol):
 def V(x): return rho0*((1-f)*(x/A)**2+f*(x/A)**4)
 def dV(x): return rho0/A*(2*(1-f)*(x/A)+4*f*(x/A)**3)
 def fun(t,y):
  a,x,v,H=y
  return [a*H,v,-3*H*v-dV(x),-.5*v*v]
 def stop(t,y):return y[0]-2
 stop.terminal=True;stop.direction=1
 sol=solve_ivp(fun,(0,1000),[1,A,0,H0],rtol=rtol,atol=rtol*1e-3,events=stop,method='DOP853',max_step=.15)
 assert len(sol.t_events[0])==1
 a,x,v,H=sol.y; rho=.5*v*v+V(x)
 err=np.max(abs(3*H*H-rho)/rho)
 ratio=rho[-1]/rho0
 return [f,sol.t[-1],ratio,H[-1]/H0,-1-np.log(ratio)/(3*np.log(2)),err]
rows=[]
for f in [0,.1,.25,.5,.75,.9,1]:
 x=run(f,1e-10); y=run(f,1e-12)
 rows.append(y+[abs(x[2]-y[2])]);print(rows[-1])
with open(out/'flrw.csv','w') as f:
 w=csv.writer(f);w.writerow(['quartic_fraction_initial','t_a2','rho_ratio','H_ratio','w_log_average','max_constraint_relative','rho_ratio_tolerance_difference']);w.writerows(rows)
# Same physical metric, moving nonlinear coordinate x=S(t)+u in flat spacetime: analytic
# numerical cancellation in Lorentz factor, same physical input in epsilon representation
import mpmath as mp
mp.mp.dps=100
with open(out/'lorentz.csv','w') as f:
 w=csv.writer(f);w.writerow(['epsilon','reference','direct','stable','stable_rel_error'])
 for k in [3,6,12,16,17,20,50,100,200,300]:
  ep=mp.mpf(10)**(-k); e=float(ep); ref=1/mp.sqrt(ep*(2-ep)); b=1-e
  direct=1/np.sqrt(1-b*b) if b<1 else float('inf'); stable=1/np.sqrt(e*(2-e))
  w.writerow([str(ep),mp.nstr(ref,20),direct,stable,float(abs(mp.mpf(float(stable))/ref-1))])
