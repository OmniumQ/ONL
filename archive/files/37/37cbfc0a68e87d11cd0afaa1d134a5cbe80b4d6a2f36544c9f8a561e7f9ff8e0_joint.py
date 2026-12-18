import numpy as np,pandas as pd
from pathlib import Path
from scipy.linalg import eigh
P=Path(__file__).resolve().parent; rng=np.random.default_rng(20261208);paths=32;fine=1024;dw=rng.normal(scale=fine**-.5,size=(paths,fine,2));np.savez_compressed(P/'joint_noise.npz',dW=dw)
rows=[];checks=[]
def rot(z,a,i,j):
 c=np.cos(a);s=np.sin(a);x=z[:,i].copy();y=z[:,j].copy();z[:,i]=c*x-s*y;z[:,j]=s*x+c*y
for n in [2,3,4,5,16,32]:
 H=np.diag(np.linspace(.1,.8,n))+np.diag(np.full(n-1,.35),1)+np.diag(np.full(n-1,.35),-1);v=np.ones(n)/np.sqrt(n);H+=.2*np.outer(v,v);e,V=eigh(H)
 def run(steps,lam):
  h=1/steps;inc=dw.reshape(paths,steps,fine//steps,2).sum(2);U=(V*np.exp(-1j*e*h))@V.T;z=np.zeros((paths,n),complex);z[:,0]=1;z[:,1]=.5j;z/=np.linalg.norm(z,axis=1)[:,None];a=np.zeros(paths)
  for j in range(steps):
   f0=abs(z[:,0])**2
   z*=np.exp(-.5j*h*lam*abs(z)**2/(1+abs(z)**2));z=z@U.T
   rot(z,.4*inc[:,j,0],0,1)
   # second noncommuting noise, diagonal phase on first mode
   z[:,0]*=np.exp(-.6j*inc[:,j,1]);z*=np.exp(-.5j*h*lam*abs(z)**2/(1+abs(z)**2));a+=.6*h*(f0+abs(z[:,0])**2)
  return z,a
 for lam in [0.,1.5]:
  zr,ar=run(fine,lam)
  for st in [32,128,512]:
   z,a=run(st,lam);ne=float(np.max(abs(np.sum(abs(z)**2,axis=1)-1)))
   for w in [.5,50.,200.]:
    x=z.copy();r=zr.copy();rot(x,w+a,0,1);rot(r,w+ar,0,1);err=float(np.sqrt(np.mean(np.sum(abs(x-r)**2,axis=1))));nerr=float(np.max(abs(np.sum(abs(x)**2,axis=1)-1)));rows.append(dict(n=n,lambda_nl=lam,steps=st,omega=w,RMS_lab_error=err,max_norm_sq_error=nerr));checks.append(dict(family='joint_norm',error=max(ne,nerr),tolerance=1e-11,passed=max(ne,nerr)<=1e-11))
pd.DataFrame(rows).to_csv(P/'joint.csv',index=False);pd.DataFrame(checks).to_csv(P/'joint_checks.csv',index=False)
print(pd.DataFrame(rows).query('n==16 and lambda_nl==1.5 and omega==200').to_string(index=False));print('checks',len(checks),'pass',sum(c['passed'] for c in checks))
