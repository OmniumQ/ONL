import numpy as np, math, json
from scipy.integrate import solve_ivp
from pathlib import Path
p=Path(__file__).parent
# Finite comoving mode truncation of canonical minimally coupled scalar fields in flat FLRW.
# All in reduced Planck units; not covariantly renormalized QFT. Finite comoving weights chosen as test inputs.
N=17; I=np.eye(N);o=np.ones(N)/math.sqrt(N);j=np.arange(N);L=2*I-np.roll(I,1,axis=0)-np.roll(I,-1,axis=0)
Nb=(3-math.sqrt(3))/2-.0072973525693/N; Cb=1-Nb;TOm=math.exp(-2*math.pi*Nb*Cb)
k=np.array([.7,1.4,2.8]); weights=np.array([1.,2.,4.])*1e-4; mchi=.3; f2=4.; lamx=.1; lock=.005; lchi=.01

def matrices(d,c):
 q=np.sqrt(2/N)*np.cos(2*np.pi*j/N-d); cc=np.sqrt(2/N)*np.cos(4*np.pi*j/N-2*d)
 dq=np.sqrt(2/N)*np.sin(2*np.pi*j/N-d); dc=2*np.sqrt(2/N)*np.sin(4*np.pi*j/N-2*d)
 W=Cb*(np.outer(q,o)+np.outer(o,q))+Nb*(np.outer(cc,o)+np.outer(o,cc)); Wd=Cb*(np.outer(dq,o)+np.outer(o,dq))+Nb*(np.outer(dc,o)+np.outer(o,dc))
 B=Nb/TOm*L+np.pi*Nb*(1+c)*W; Bd=np.pi*Nb*(1+c)*Wd; Bc=np.pi*Nb*W
 return I+B@B,B@Bd+Bd@B,B@Bc+Bc@B

def run(lam,g2,back):
 # y=(a,H,X,V,d,theta,chi, velocities,Re f, Im f, Re df, Im df)
 def fields(y):
  a,H=y[:2]; X=y[2:19];V=y[19:36]; d,th,c=y[36:39];vd=y[39:42];f=y[42:45]+1j*y[45:48];df=y[48:51]+1j*y[51:54]
  return a,H,X,V,d,th,c,vd,f,df
 def vals(y):
  a,H,X,V,d,th,c,vd,f,df=fields(y); M,Md,Mc=matrices(d,c); phi=o@X; phase=17*d-4*th
  pot=.5*X@M@X+lamx/4*np.sum(X**4)+lam/4*phi**4+lchi*c*c*(1-c)**2+lock*(1-np.cos(phase))
  kin=.5*V@V+.5*f2*vd@vd; om2=k*k/a**2+mchi*mchi+g2*phi*phi; Q=np.dot(weights,abs(f)**2); rhoq=.5*np.dot(weights,abs(df)**2+om2*abs(f)**2); pq=.5*np.dot(weights,abs(df)**2-(k*k/(3*a*a)+mchi*mchi+g2*phi*phi)*abs(f)**2)
  return M,Md,Mc,phi,phase,pot,kin,om2,Q,rhoq,pq
 def rhs(t,y):
  a,H,X,V,d,th,c,vd,f,df=fields(y);M,Md,Mc,phi,phase,pot,kin,om2,Q,rhoq,pq=vals(y)
  force=-M@X-lamx*X**3-lam*phi**3*o-(g2*phi*Q*o if back else 0.)
  ff=np.array([-.5*X@Md@X-17*lock*np.sin(phase),4*lock*np.sin(phase),-.5*X@Mc@X-2*lchi*c*(1-c)*(1-2*c)])/f2
  ddf=-3*H*df-om2*f
  return np.r_[a*H,-kin-(.5*(rhoq+pq) if back else 0.),V,force-3*H*V,vd,ff-3*H*vd,df.real,df.imag,ddf.real,ddf.imag]
 X=.06*o;V=np.zeros(N); d=.02;th=.01;c=.2; vd=np.array([.003,-.002,0.]);om0=np.sqrt(k*k+mchi*mchi+g2*(o@X)**2);f=1/np.sqrt(2*om0);df=-1j*om0*f
 y=np.r_[1,0,X,V,d,th,c,vd,f,np.zeros(3),df.real,df.imag];a0=vals(y);rho0=a0[5]+a0[6]+(a0[-2] if back else 0.);y[1]=math.sqrt(rho0/3)
 def event(t,y):return y[0]-1.5
 event.terminal=True;event.direction=1
 sol=solve_ivp(rhs,[0,150],y,method='DOP853',rtol=3e-10,atol=1e-12,max_step=.09,events=event,dense_output=True)
 assert sol.success and len(sol.t_events[0])==1
 residuals=[];wrons=[];rhoqs=[]
 for tt in np.linspace(0,sol.t[-1],200):
  yy=sol.sol(tt);a,H,X,V,d,th,c,vd,f,df=fields(yy);vv=vals(yy);rho=vv[5]+vv[6]+(vv[-2] if back else 0.);residuals.append(abs(3*H*H-rho)/rho);wrons.append(float(np.max(abs(a**3*(f*df.conjugate()-f.conjugate()*df)/1j-1))));rhoqs.append(vv[-2])
 yf=sol.y[:,-1];a,H,X,V,d,th,c,vd,f,df=fields(yf);vv=vals(yf); rho=vv[5]+vv[6]+(vv[-2] if back else 0.); om=np.sqrt(vv[7]); # instantaneous oscillator particle definition
 n=a**3*abs(df+1j*om*f)**2/(2*om)
 return dict(lambda_omega=lam,g2=g2,backreaction=back,time=float(sol.t[-1]),H_initial=float(y[1]),H_final=float(H),rho_initial=float(rho0),rho_final=float(rho),w_eff=float(-1-math.log(rho/rho0)/(3*math.log(a))),phi_final=float(vv[3]),delta_final=float(d),theta_final=float(th),chi_final=float(c),rho_quantum_final=float(vv[-2]),rho_quantum_fraction=float(vv[-2]/rho),max_constraint=float(max(residuals)),max_wronskian=float(max(wrons)),mode_n=n.tolist())
results=[run(lam,g,back) for lam,g,back in [(0,0,True),(0,20,True),(10,20,True),(10,20,False)]]
(p/'finite_backreaction.json').write_text(json.dumps(results,indent=2));print(json.dumps(results,indent=2))
