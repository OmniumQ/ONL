import numpy as np, csv, math
from pathlib import Path
from scipy.integrate import quad
from scipy.linalg import expm
import mpmath as mp
P=Path(__file__).parent
mp.mp.dps=100

def save(name,rows):
 with open(P/(name+'.csv'),'w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
# barrier: Vb=1, Vc=.5 in energy units, common mass
bar=[]
for E in [.1,.5,.9]:
 u=math.sqrt(E/(1-E));v=math.sqrt((E+.5)/(1-E))
 for B in [.1,1,3,5,10,100,400]:
  z=math.exp(-2*B)
  logT=math.log(16*u*v)-2*B-math.log((u+v)**2*(1+z)**2+(1-u*v)**2*(1-z)**2)
  bm=mp.mpf(B);um=mp.sqrt(mp.mpf(str(E))/(1-mp.mpf(str(E))));vm=mp.sqrt((mp.mpf(str(E))+mp.mpf('.5'))/(1-mp.mpf(str(E))))
  exact=4*um*vm/((um+vm)**2*mp.cosh(bm)**2+(1-um*vm)**2*mp.sinh(bm)**2)
  bar.append(dict(E=E,B=B,T=math.exp(logT),log10_T=logT/math.log(10),WKB=math.exp(-2*B),exact_over_WKB=math.exp(logT+2*B),abs_log_error=float(abs(mp.mpf(logT)-mp.log(exact)))))
save('barrier',bar)
# resonant 3-state model, common Q relational time, G=1
tri=[]
for r in [0,.1,.25,.5,1,2,4,10,100]:
 gq=1/math.hypot(1,r);gc=r*gq
 H=np.array([[0,gq,0],[gq,0,gc],[0,gc,0]])
 e,U=np.linalg.eigh(H); D=U[:,1];prob=abs(D[2])**2
 trans=abs(expm(-1j*np.pi*H)[2,0])**2
 tri.append(dict(r=r,gQ=gq,gC=gc,gap=e[2]-e[0],PC_dark=prob,PC_transfer_max=trans,analytic_error=max(abs(prob-1/(1+r*r)),abs(trans-4*r*r/(1+r*r)**2)),norm_error=abs(np.linalg.norm(expm(-1j*np.pi*H)[:,0])-1)))
save('three_level',tri)
# auxiliary field chi couples to R and phi^2: J=mu R - g/2 phi^2, M=1. C matrix coefficients convention 1/2 O^T C O
rank=[]
for mu in [.1,.5,1,2]:
 for g in [.1,.5,1,2]:
  c=np.outer([mu,-g/2],[mu,-g/2]); ev=np.linalg.eigvalsh(c)
  rank.append(dict(mu=mu,g=g,C_RR=c[0,0],C_Rphi2=c[0,1],C_phi2phi2=c[1,1],det=np.linalg.det(c),min_eig=ev[0],ratio=abs(c[0,1])/c[1,1]))
save('matching',rank)
# finite subtracted scalar bubble: K(p)-K(0) = g^2/(32pi^2) integral log(1+x(1-x)p^2/m^2)
loop=[]
for gm in [.01,.1,1,3]:
 for z in [1e-12,1e-6,.001,.01,.1,1,4,10,100]:
  # m=1, g=gm, z=p^2/m^2
  f=quad(lambda x: math.log1p(x*(1-x)*z),0,1,epsabs=1e-25,epsrel=1e-12)[0]
  K=gm**2/(32*math.pi**2)*f; Z=gm**2/(192*math.pi**2)
  loop.append(dict(g_over_m=gm,p2_over_m2=z,deltaK=K,Z=Z,relative_linear_error=abs(Z*z-K)/K))
save('loop',loop)
# Relativistic trace and exchange response for monoenergetic isotropic gas; rho fixed, ratios
tr=[]
for eps in [1e-1,1e-3,1e-6,1e-12,1e-20,1e-50,1e-100]:
 t=eps*(2-eps)
 tr.append(dict(epsilon=eps,trace_over_rho=t,relative_trace_squared=t*t,gamma=1/math.sqrt(t)))
save('trace',tr)
for name,rows in [('barrier',bar),('three_level',tri),('matching',rank),('loop',loop),('trace',tr)]:print(name,len(rows))
print('barrier E=.5',[(r['B'],r['log10_T'],r['exact_over_WKB']) for r in bar if r['E']==.5]);print('max log error',max(r['abs_log_error'] for r in bar));print('three level',[(r['r'],r['PC_dark'],r['PC_transfer_max']) for r in tri]);print('max eig errors',max(r['analytic_error'] for r in tri),max(r['norm_error'] for r in tri));print('rank',max(abs(r['det']) for r in rank),min(r['min_eig'] for r in rank));print('loop',[(r['p2_over_m2'],r['Z'],r['relative_linear_error']) for r in loop if r['g_over_m']==1]);print('trace',tr[-1])
