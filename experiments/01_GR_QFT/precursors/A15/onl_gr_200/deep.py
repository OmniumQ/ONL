from pathlib import Path
import numpy as np, math, csv, mpmath as mp
from scipy.integrate import quad
from scipy.linalg import expm
D=Path(__file__).parent; mp.mp.dps=80

def write(name,rows):
 with (D/name).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
# Joint horizon and velocity limit at fixed local rest mass, f=eps^q
out=[]
for q in [0,.5,1,2]:
 for k in [3,6,12,24]:
  eps=mp.mpf(10)**(-k); gamma=1/mp.sqrt(eps*(2-eps)); lapse2=eps**q
  out.append(dict(q=q,k=k,local_energy_over_m=mp.nstr(gamma,16),killing_energy_over_m=mp.nstr(mp.sqrt(lapse2)*gamma,16),exponent=(q-1)/2))
write('joint_limits.csv',out)
# Radial timelike geodesics: e=E_inf/m, f=1-2M/r, both infalling vs head-on
out=[]
for k in [2,6,12,20,40]:
 f=mp.mpf(10)**(-k); e1=mp.mpf(1);e2=mp.mpf(2); p1=mp.sqrt(e1**2-f);p2=mp.sqrt(e2**2-f)
 same=(e1**2+e2**2-f)/(e1*e2+p1*p2);opp=(e1*e2+p1*p2)/f
 direct=(float(e1*e2)-math.sqrt(float(e1**2-f))*math.sqrt(float(e2**2-f)))/float(f)
 out.append(dict(k=k,f=mp.nstr(f),gamma_same=mp.nstr(same,20),gamma_same_direct64=direct,gamma_opposite=mp.nstr(opp,20),ECM_same_over_m=mp.nstr(mp.sqrt(2+2*same),20),ECM_opp_over_m=mp.nstr(mp.sqrt(2+2*opp),20)))
write('collision.csv',out)
# exact Schwarzschild null geodesic scattering, pericenter r0=3M(1+delta), M=1
out=[]
for k in [1,2,3,6,9,12,15,20,30,50]:
 d=mp.mpf(10)**(-k);a=mp.mpf(2)/(3*(1+d));c=2*d/(1+d); b=3*(1+d)/mp.sqrt(1-a); bc=3*mp.sqrt(3)
 # split at sqrt(c) to reliably integrate extremely narrow region
 split=mp.sqrt(c); val=2*mp.quad(lambda t:2/mp.sqrt(c+(3*a-1)*t*t-a*t**4),[0,split,mp.sqrt(split),1])-mp.pi
 # stabilized float formula with breakpoints (quad error can be large for extremely tiny delta; log variable substitution t=sqrt(c)*sinh(y))
 df=float(d);af=2/(3*(1+df));cf=2*df/(1+df);Y=math.asinh(1/math.sqrt(cf))
 def fn(y):
  t=math.sqrt(cf)*math.sinh(y); return 2*math.sqrt(cf)*math.cosh(y)/math.sqrt(cf+(3*af-1)*t*t-af*t**4)
 num,err=quad(fn,0,Y,epsabs=1e-11,epsrel=1e-12,limit=200)
 stable=2*num-math.pi
 # direct impact parameter in binary64 loses critical offset
 direct=float(b)-float(bc)
 out.append(dict(k=k,delta=mp.nstr(d),impact_offset=mp.nstr(bc*(3*d*d+d**3)/((1+3*d)*(mp.sqrt((1+d)**3/(1+3*d))+1)),20),impact_offset_direct64=direct,deflection_rad=mp.nstr(val,20),stable64=stable,abs_error=abs(stable-float(val))))
write('photon.csv',out)
# Exact vacuum plane-wave tidal profiles, K trace free. Jacobi x''=K x, ordering test
K1=np.diag([1.,-1.]);K2=np.array([[0.,1.],[1.,0.]])
zero=np.zeros((2,2));I=np.eye(2);A=lambda K:np.block([[zero,I],[K,zero]])
state=np.array([1.,0.,0.,0.]);out=[]
for h in [.1,.25,.5,1.]:
 P1=expm(h*A(K1));P2=expm(h*A(K2));AB=P2@P1;BA=P1@P2; y1=AB@state;y2=BA@state;avg=expm(2*h*A((K1+K2)/2))@state
 J=np.block([[zero,I],[-I,zero]])
 out.append(dict(duration_each=h,x_AB=y1[0],y_AB=y1[1],vx_AB=y1[2],vy_AB=y1[3],x_BA=y2[0],y_BA=y2[1],vx_BA=y2[2],vy_BA=y2[3],state_difference=np.linalg.norm(y1-y2),position_difference=np.linalg.norm(y1[:2]-y2[:2]),average_difference=np.linalg.norm(avg-y1),symplectic_residual=max(np.linalg.norm(AB.T@J@AB-J),np.linalg.norm(BA.T@J@BA-J)),traceK1=np.trace(K1),traceK2=np.trace(K2)))
write('plane_wave_order.csv',out)
for file in ['joint_limits.csv','collision.csv','photon.csv','plane_wave_order.csv']:
 print(file);print((D/file).read_text()[:4000])
