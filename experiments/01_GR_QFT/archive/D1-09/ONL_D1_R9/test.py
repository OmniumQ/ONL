import numpy as np, math, csv
from scipy.optimize import brentq
from scipy.constants import physical_constants, G, c, hbar
import mpmath as mp
from pathlib import Path
P=Path(__file__).parent
mp.mp.dps=120

def save(name,rows):
    with (P/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
# two particles, equal lab E, common epsilon =1-beta, angles C eps^q, mass=E sqrt(eps(2-eps))
rows=[]
for k in [3,6,12,20,50,100]:
    ep=10.**(-k); beta=1-ep; delta=ep*(2-ep)
    for q in [0,.25,.5,1]:
        ang=ep**q
        # s/E^2=4 delta+4 beta^2 sin^2(angle/2)
        stable=4*(delta+(1-delta)*math.sin(ang/2)**2)
        direct=2*delta+2*(1-beta**2*math.cos(ang))
        e=mp.mpf(10)**(-k); a=e**mp.mpf(q); ref=4*(e*(2-e)+(1-e)**2*mp.sin(a/2)**2)
        rows.append(dict(k=k,q=q,s_over_E2=stable,Ecm_over_E=math.sqrt(stable),direct=direct,relative_error=float(abs(mp.mpf(stable)/ref-1)),direct_relative_error=float(abs(mp.mpf(direct)/ref-1))))
save('collision.csv',rows)
# pointwise graviton numerator check with explicit Minkowski contractions for CM elastic scattering
eta=np.diag([1.,-1,-1,-1]); rows2=[]
def dot(p,q):return p@eta@q
for m1,m2 in [(0,0),(.1,.3),(1,2)]:
 for p in [.1,1,10]:
  e1,e2=np.hypot(p,m1),np.hypot(p,m2)
  for ang in [.1,.7,2.]:
   a=np.array([e1,0,0,p]); b=np.array([e2,0,0,-p]); cc=np.array([e1,p*np.sin(ang),0,p*np.cos(ang)]); d=np.array([e2,-p*np.sin(ang),0,-p*np.cos(ang)])
   t=-4*p*p*np.sin(ang/2)**2;s=(e1+e2)**2; A=s-m1*m1-m2*m2
   T=lambda u,v,m:np.outer(u,v)+np.outer(v,u)-eta*(dot(u,v)-m*m)
   T1,T2=T(a,cc,m1),T(b,d,m2)
   actual=np.sum(T1*(eta@T2@eta))-.5*np.trace(eta@T1)*np.trace(eta@T2)
   expected=A*A+A*t-2*m1*m1*m2*m2
   ward=max(np.linalg.norm((a-cc)@eta@T1),np.linalg.norm((b-d)@eta@T2))
   rows2.append(dict(m1=m1,m2=m2,p=p,angle=ang,t=t,s=s,numerator=expected,relative_error=abs(actual-expected)/max(1,abs(expected)),ward_scaled=ward/max(1,p**3,m1**3,m2**3)))
save('graviton.csv',rows2)
# constrained mass model dimensionless, m0=n0=M^4=p0=1, Lambda=.1. energy n E + V ; p_gas=n p^2/3E.
def calc(a,b):
 n=a**-3; p=1/a
 def func(z):
  m=math.exp(b*z);return z+b*n*m*m/math.hypot(p,m)
 z=0 if b==0 else brentq(func,-max(1,100/b),0,xtol=1e-14)
 m=math.exp(b*z); E=math.hypot(p,m); tr=n*m*m/E
 rho=n*E+.5*z*z+.1; pressure=n*p*p/(3*E)-.5*z*z-.1
 H=math.sqrt(rho/3); dh=-(rho+pressure)/2
 # d chi / d ln a: F=z+b trace ; at fixed chi, d ln trace / d ln a = -3+v^2
 v2=(p/E)**2; zN=b*tr*(3-v2)/(1+b*b*tr*(1+v2))
 rhoN=-3*(rho+pressure)
 JoverH=b*tr*zN
 return dict(a=a,beta=b,chi=z,m=m,one_minus_v2=(m/E)**2,trace_fraction=tr/(n*E),rho=rho,p=pressure,H=H,dH=dh,energy_transfer_J_over_H=JoverH,constraint=abs(func(z)),rhoN=rhoN)
rows3=[]
for b in [0,.1,.5,1]:
 for a in np.logspace(-6,2,81):
  r=calc(a,b); h=1e-4; num=(calc(a*math.exp(h),b)['rho']-calc(a*math.exp(-h),b)['rho'])/(2*h)
  r['continuity_relative_error']=abs(num-r['rhoN'])/max(1,abs(r['rhoN']));rows3.append(r)
save('auxiliary_mass.csv',rows3)
# Physical values of fixed mass and c: proton / electron collider reference values not machine settings
mP=math.sqrt(hbar*c/G)*c*c/physical_constants['electron volt'][0]/1e9
print('Planck GeV',mP)
print('collision max stable rel error',max(r['relative_error'] for r in rows),'direct max',max(r['direct_relative_error'] for r in rows))
for r in rows:
 if r['k']==20:print(r)
print('graviton max relative',max(r['relative_error'] for r in rows2),'ward',max(r['ward_scaled'] for r in rows2))
print('aux max constraint',max(r['constraint'] for r in rows3),'continuity',max(r['continuity_relative_error'] for r in rows3))
for r in rows3:
 if any(abs(math.log10(r['a'])-j)<1e-10 for j in [-6,-3,0,2]) and r['beta'] in [0,.5,1]:print(r)
