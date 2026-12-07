import numpy as np,csv,math
from pathlib import Path
from ideal_scan import CODES
P=Path(__file__).parent
N=17;j=np.arange(N);I=np.eye(N);o=np.ones(N)/np.sqrt(N);Nb=(3-np.sqrt(3))/2-.0072973525693/N;Cb=1-Nb;Tom=np.exp(-2*np.pi*Nb*Cb);q=np.sqrt(2/N)*np.cos(2*np.pi*j/N);c=np.sqrt(2/N)*np.cos(4*np.pi*j/N);L=2*I-np.roll(I,1,0)-np.roll(I,-1,0);B=Nb/Tom*L+np.pi*Nb*(Cb*(np.outer(q,o)+np.outer(o,q))+Nb*(np.outer(c,o)+np.outer(o,c)));K0=I+B@B;T=.3

def hartree(lam,portal):
 K=K0.copy();qh=1/(2*np.sqrt(2)*np.tanh(np.sqrt(2)/(2*T)))
 for i in range(1000):
  v,U=np.linalg.eigh(K);w=np.sqrt(v);Q=(U*(1/(2*w*np.tanh(w/(2*T)))))@U.T;var=o@Q@o
  mH=2+6*.13*qh+portal*var;qh1=1/(2*np.sqrt(mH)*np.tanh(np.sqrt(mH)/(2*T)));K1=K0+.3*np.diag(np.diag(Q))+(3*lam*var+portal*4*qh)*np.outer(o,o);err=max(np.max(abs(K1-K)),abs(qh-qh1));K=.55*K+.45*K1;qh=.55*qh+.45*qh1
  if err<1e-12:break
 return U,w,var,err

def calc(co,U,w,t,gl,go):
 n=co.n;sites=[0,1,4,7,10,13,15][:n];a=(gl*I[sites]+go*o)@U;z=np.array([[1-2*((s>>k)&1) for k in range(n)] for s in range(2**n)]);f=.5*z@a
 D=np.exp(-np.sum((f[:,None,:]-f[None,:,:])**2*((1-np.cos(w*t))/(2*w**3*np.tanh(w/(2*T)))),axis=2)+1j*((f*f)@((w*t-np.sin(w*t))/(2*w**3)))[:,None]-1j*((f*f)@((w*t-np.sin(w*t))/(2*w**3)))[None,:]);assert np.min(np.linalg.eigvalsh(D))>-1e-10
 def run(d):
  rho=co.rho*np.repeat(np.repeat(d,2,0),2,1);p=np.real(np.sum(co.basis.conj()*(rho@co.basis),axis=0)).reshape(-1,4);return 1-p[np.arange(len(p)),co.minclass].sum(),1-p.max(axis=1).sum()
 full,opt=run(D);sym,symopt=run(abs(D));bare=(1-np.exp(-np.sum(a[0]**2*(1-np.cos(w*t))/(2*w**3*np.tanh(w/(2*T))))))/2
 return dict(code=co.name,full=full,optimal=opt,sym=sym,symoptimal=symopt,bare=bare)
rows=[]
for lam in [0.,1.]:
 for portal in [0.,.05]:
  U,w,var,err=hartree(lam,portal)
  for t in [1.,2.,5.]:
   for go in [0.,.15]:
    for co in [CODES[0],CODES[1],CODES[3],CODES[4]]:
     rows.append(dict(lambdaO=lam,portal=portal,t=t,gOm=go,var=var,**calc(co,U,w,t,.2,go)))
with (P/'ust_field.csv').open('w') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
print('cases',len(rows))
