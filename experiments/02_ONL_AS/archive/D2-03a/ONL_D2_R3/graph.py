"""Single physical center with two boundary traces and spatial leads; mass-lumped FEM, dynamic Hermitian sources, local cubic drift, common Stratonovich phase noise."""
import numpy as np,pandas as pd,json
from pathlib import Path
from scipy.linalg import expm
from scipy.integrate import solve_ivp
D=Path(__file__).parent;rng=np.random.default_rng(314159);rows=[];data=[]
for m in (4,8,16):
 h=1/m;n=2*m;mass=np.full(n,h);mass[[0,m]]=h/2+1.;d=1/np.sqrt(mass);A=np.zeros((n,n));
 for off in (0,m):
  for j in range(m):
   A[off+j,off+j]+=(1 if j==0 else 2)/h
   if j+1<m:A[off+j,off+j+1]=A[off+j+1,off+j]=-1/h
 B=np.zeros((n,n));B[0,0]=B[m,m]=1;B[0,m]=B[m,0]=-1;A[0,0]+=1;A[m,m]+=1
 A=d[:,None]*A*d[None,:];B=d[:,None]*B*d[None,:];V=np.zeros(n);V[[0,m]]=[1,-.4];V=V*d;C=np.outer(V,V);sig=np.zeros(n);sig[[0,m]]=[.25,.6];z=np.zeros(n,complex);z[0]=1/np.sqrt(2);z[m]=1j/np.sqrt(2);T=.1;lam=.8
 def H(t):return A+(.6+.2*np.cos(30*t))*B+(.4+.2*np.sin(20*t))*C
 def f(t,y):return -1j*(H(t)@y+lam*abs(y)**2/mass*y)
 def run(N,dw=None):
  dt=T/N;y=z.copy() if dw is None else np.repeat(z[:,None],dw.shape[1],axis=1);dr=0;w=mass if dw is None else mass[:,None]
  for j in range(N):
   noise=0 if dw is None else sig[:,None]*dw[j][None,:]/2
   y*=np.exp(-1j*(lam*abs(y)**2/w*dt/2+noise));y=expm(-1j*dt*H((j+.5)*dt))@y;y*=np.exp(-1j*(lam*abs(y)**2/w*dt/2+noise));dr=max(dr,float(np.max(abs(np.sum(abs(y)**2,axis=0)-1))))
  return y,dr
 ref=solve_ivp(f,(0,T),z,method='DOP853',rtol=2e-12,atol=2e-14).y[:,-1];errs=[]
 for N in (32,64,128,256):
  y,dr=run(N);err=np.linalg.norm(y-ref);errs.append(err);id=f'graph_{m}_det_{N}';rows.append(dict(id=id,family='graph_coupled',case=f'{m}/det/{N}',error=dr,tolerance=1e-10,passed=dr<=1e-10));data.append(dict(id=id,m=m,mode='deterministic',steps=N,error=err,norm_drift=dr,center_population=float(abs(y[0])**2+abs(y[m])**2)))
 order=np.log2(errs[-2]/errs[-1]);id=f'graph_{m}_order';rows.append(dict(id=id,family='graph_convergence',case=str(m),error=max(0,1.8-order),tolerance=.05,passed=order>=1.75))
 fine=512;P=64;dw=rng.normal(size=(fine,P))*np.sqrt(T/fine);ref,dr=run(fine,dw);np.savez_compressed(D/f'graph_paths_{m}.npz',increments=dw,reference=ref,initial=z,mass=mass,A=A,B=B,C=C,sigma=sig,T=T,lam=lam);errs=[]
 for N in (32,64,128,256):
  y,dr=run(N,dw.reshape(N,fine//N,P).sum(axis=1));err=np.sqrt(np.mean(np.sum(abs(y-ref)**2,axis=0)));errs.append(err);id=f'graph_{m}_sto_{N}';rows.append(dict(id=id,family='graph_coupled',case=f'{m}/sto/{N}',error=dr,tolerance=1e-10,passed=dr<=1e-10));data.append(dict(id=id,m=m,mode='stochastic',steps=N,error=err,norm_drift=dr,center_population=float(np.mean(abs(y[0])**2+abs(y[m])**2))))
 id=f'graph_{m}_refine';rows.append(dict(id=id,family='graph_refinement',case=str(m),error=max(0,errs[-1]-errs[0]),tolerance=0,passed=errs[-1]<=errs[0]));print(m,'det order',order,'stochastic',errs)
# Separate file so rerun does not duplicate.
pd.DataFrame(rows).to_csv(D/'graph_tests.csv',index=False);pd.DataFrame(data).to_csv(D/'graph_coupled.csv',index=False)
