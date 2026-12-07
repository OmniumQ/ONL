"""Run OPENBLAS_NUM_THREADS=1 python run_final.py. R8 dependency: ./r8 or sibling ONL_X2_R8. No change to U1 target."""
import sys,pathlib,time,math,csv
import numpy as np
from scipy.linalg import svd
D=pathlib.Path(__file__).resolve().parent
sys.path.insert(0,str(D/'r8' if (D/'r8').exists() else D.parent/'ONL_X2_R8'))
import run as r
from core import residual,nn
from warm import fastpolicy

def energy(w):
 E=np.zeros((1,1),complex);F=E.copy();val=0.
 for p in range(1,w.k+1):
  B=w.M[p];I=np.eye(E.shape[0]);e=np.zeros((B.shape[1],B.shape[1]),complex);f=e.copy()
  for i,b in enumerate(B,1):
   e+=b@(E+i*I)@b.conj().T;f+=b@(F+2*i*E+i*i*I)@b.conj().T
  E,F=e,f;a=w.A[p];val+=np.trace(a@F@a.conj().T).real
 return math.sqrt(max(0.,val))

def compress(z,k,cap):
 # Already orthonormal suffix basis: skip redundant initial bottom-up SVD.
 A=[a.copy() for a in z.A[:k+1]];M=[None]+[b.copy() for b in z.M[1:k+1]]
 for p in range(k,0,-1):
  if not A[p].shape[1]:continue
  stack=A[p] if p==k else np.vstack([A[p],M[p+1].reshape(-1,A[p].shape[1])])
  _,s,vh=svd(stack,full_matrices=False,check_finite=False);Q=vh[:min(cap,int(np.sum(s>1e-13)))].conj().T
  A[p]=A[p]@Q;M[p]=np.einsum('ab,ibc->iac',Q.conj().T,M[p])
  if p<k:M[p+1]=M[p+1]@Q
 return r.canonical(A,M,prune=False)

def policy(z,tol,old,prev,step):
 n=skip=0
 if prev is not None and step%8:
  k,cap=prev;k=min(k,z.k);b=compress(z,k,cap);j=r.diff(z,b);n+=1
  if j<=tol:return b,j,k,cap,n,skip
 opts=[]
 for k in range(1,z.k+1):
  if math.sqrt(sum(nn(a)**2 for a in z.A[k+1:]))>tol+1e-13:skip+=5;continue
  for cap in (1,2,4,8,16):
   b=compress(z,k,cap);j=r.diff(z,b);n+=1
   if j<=tol:opts.append((b.stored()+.25*abs(b.dim()-old.dim()),j,b,k,cap))
 if not opts:return z,0.,z.k,999,n,skip
 _,j,b,k,cap=min(opts,key=lambda u:(u[0],u[1]));return b,j,k,cap,n,skip

def simulate(om,c,k,h,method):
 x=r.initial(k,c);prev=None;b=0.;n=skip=peak=0;ts=time.perf_counter();tim=np.zeros(3);orig=r.W.energy_norm
 if method=='final':r.W.energy_norm=energy
 try:
  for j in range(round(r.T/h)):
   t=j*h;st=time.perf_counter();z=r.rk(t,x,h,om,k);tim[0]+=time.perf_counter()-st
   st=time.perf_counter();loc,_,_=r.cert(t,x,z,h,om);tim[1]+=time.perf_counter()-st;st=time.perf_counter()
   if method=='final':x,J,pk,cap,a,s=policy(z,2e-5,x,prev,j);skip+=s
   else:x,J,pk,cap,a=fastpolicy(z,2e-5,x,prev,j)
   tim[2]+=time.perf_counter()-st;prev=(pk,cap);n+=a;b+=loc+J;peak=max(peak,x.stored())
 finally:r.W.energy_norm=orig
 return x,dict(bound=math.exp(r.L*r.T)*b,seconds=time.perf_counter()-ts,integration_s=tim[0],certificate_s=tim[1],selection_s=tim[2],peak_coeff=peak,candidates=n,skipped=skip)

def classic(om,c,k,h,guard):
 ts=time.perf_counter();m=r.Model(k);x=m.init(c);b=0.
 for j in range(round(r.T/h)):
  t=j*h;z=x+h*m.f(t+h/2,x+h/2*m.f(t,x,om),om);b+=residual(guard,t,x,z,om,h);x=z
 return x,dict(bound=math.exp(r.L*r.T)*b,seconds=time.perf_counter()-ts,integration_s='',certificate_s='',selection_s='',peak_coeff=x.size,candidates=0,skipped=0)

def save(name,rows):
 with (D/name).open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

def main():
 checks=[]
 for k in (2,3,4):
  m=r.Model(k)
  for c in (0,1):
   x=r.initial(k,c)
   for j in range(3):
    x=r.rk(j*.01,x,.01,20,k);e0=x.energy_norm();e1=energy(x)
    for cap in (1,2,4):
     a=r.canonical(*r.combine([(1,x)],k),cut=1e-13,cap=cap);b=compress(x,k,cap);err0=r.diff(x,a);err1=r.diff(x,b);direct=nn(x.dense(m.w)-b.dense(m.w))
     checks.append(dict(k=k,case=c,step=j+1,cap=cap,energy_error=abs(e0-e1),old_loss=err0,new_loss=err1,loss_error=abs(err1-direct),passed=abs(e0-e1)<1e-11 and abs(err1-direct)<1e-11))
 save('checks.csv',checks);assert all(x['passed'] for x in checks);print('checks',len(checks),flush=True)
 rows=[];guard=r.Model(8);refmod=r.Model(7)
 for om,c,k,h in [(20,0,3,.005),(20,1,3,.005),(80,0,3,.0025),(80,1,3,.0025),(20,0,5,.005),(80,1,5,.0025)]:
  ref=refmod.ref(om,c)
  for method in ('classic','warm','final'):
   if method=='classic':a,out=classic(om,c,k,h,guard);v=np.pad(a,((0,0),(0,refmod.n-a.shape[1])))
   else:a,out=simulate(om,c,k,h,method);v=a.dense(refmod.w)
   err=nn(v-ref);rows.append(dict(omega=om,case=c,k=k,h=h,method=method,error=err,**out,passed=err<=out['bound']+1e-10,target=out['bound']<=.01));save('benchmark.csv',rows);print(rows[-1],flush=True)
 assert all(x['passed'] for x in rows)
if __name__=='__main__':main()
