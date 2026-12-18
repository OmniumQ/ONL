import numpy as np, time, json, csv, hashlib
from pathlib import Path
P=Path(__file__).parent
I2=np.eye(2); I3=np.eye(3); SIG=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]]); E=np.array([[0.,0.],[1.,0.]])
MODES=['A','B','C','D']
def dirs(n):
 j=np.arange(n)+.5; z=1-2*j/n; p=j*np.pi*(3-np.sqrt(5)); r=np.sqrt(1-z*z); return np.stack((r*np.cos(p),r*np.sin(p),z),-1)
def rotate(d,k,t):
 return np.cos(t)*d+np.sin(t)*np.cross(k,d)+(1-np.cos(t))*(d@k)[:,None]*k

def fields(d,t,q,f):
 k=np.array([1.,2,3])/np.sqrt(14); l=np.array([-2.,1,1])/np.sqrt(6)
 u=rotate(d,k,2*np.pi*f*t+.4*q); w=rotate(d[:,[2,0,1]],l,2*np.pi*(f+8)*t-.3*q)
 # ROOT label 0 retains identity; realized coefficients from context, not from literal scalar zero.
 a=2+.25*u[:,0]+.10*q; b=3+.3*w[:,1]+.12*q
 v=(.65+.12*np.sin(2*np.pi*7*t+q))*u; z=(.75+.10*np.cos(2*np.pi*9*t-q))*w
 chi=.12*np.sin(2*np.pi*t+.3*q)+.04*u[:,2]
 # zero-origin SIM chart x=h*a, u=x/h; retained fractional index
 h=1.8+.2*np.cos(2*np.pi*t)+.08*q; aa=h*a/h; bb=h*b/h
 return aa,bb,v,z,chi,float(max(np.max(abs(aa-a)),np.max(abs(bb-b))))

def tri(v,q):
 # traceless symmetric three-channel geometry; priority depends on current shared state;
 # neighbouring channel feedback modifies the off-diagonal coupling.
 N=len(v); H=np.zeros((N,3,3)); x,y,z=v.T
 H[:,0,0]=.5*x;H[:,1,1]=.5*y;H[:,2,2]=-.5*(x+y)
 H[:,0,1]=H[:,1,0]=(.22+.05*q)*z
 H[:,1,2]=H[:,2,1]=(.22-.05*q)*x
 H[:,0,2]=H[:,2,0]=.15*y
 return H

def operands(m,a,b,v,w,q):
 if m=='A':return a[:,None,None],b[:,None,None]
 if m=='B':return a[:,None,None]*I2+v[:,0,None,None]*E,b[:,None,None]*I2+w[:,0,None,None]*E
 if m=='C':return a[:,None,None]*I3+tri(v,q),b[:,None,None]*I3+tri(w,q)
 return a[:,None,None]*I2+np.einsum('nk,kij->nij',v,SIG),b[:,None,None]*I2+np.einsum('nk,kij->nij',w,SIG)

def compute(m,a,b,v,w,chi,q):
 A,B=operands(m,a,b,v,w,q); n=A.shape[-1]; I=np.eye(n); C=chi[:,None,None]*I; X=A+C; Y=B+C
 # closed coefficient realizations A/B/D; C uses batched linear solve for coupled channels.
 if m=='A':inv=1/Y
 elif m=='B':
  y=b+chi; inv=I2/y[:,None,None]-w[:,0,None,None]*E/y[:,None,None]**2
 elif m=='D':
  y=b+chi; den=y*y-np.sum(w*w,axis=1);inv=(y[:,None,None]*I2-np.einsum('nk,kij->nij',w,SIG))/den[:,None,None]
 else:inv=np.linalg.solve(Y,np.broadcast_to(I,Y.shape))
 R=np.stack([X+Y-C,X-Y-C,X@Y-C,X@inv-C],1)
 return R,X,Y,inv

def summary(R):
 n=R.shape[-1]; s=np.trace(R,axis1=-2,axis2=-1)/n; inn=R-s[...,None,None]*np.eye(n)
 return s.real.mean(0),np.sqrt(np.sum(abs(inn)**2,axis=(-2,-1))/n).mean(0)

def run(m,N,T,f,fb):
 d=dirs(N); q=0.; avg=np.zeros(4); inner=np.zeros(4); early=np.zeros(4); err=sim=0.; hist=[]; prev=None; changes=0; maxcond=0.; st=time.perf_counter()
 for j in range(T):
  t=(j+.5)/T;a,b,v,w,c,e=fields(d,t,q,f);sim=max(sim,e)
  R,X,Y,inv=compute(m,a,b,v,w,c,q);s,i=summary(R);avg+=s;inner+=i
  # compare early spatial averaging at same time, before nonlinear operation; MT shift averaged too
  x=X.mean(0);y=Y.mean(0);z=c.mean()*np.eye(x.shape[-1]); eR=np.stack([x+y-z,x-y-z,x@y-z,x@np.linalg.inv(y)-z]);early+=np.trace(eR,axis1=-2,axis2=-1).real/x.shape[-1]
  if j%max(1,T//16)==0:
   err=max(err,float(np.max(abs(inv-np.linalg.inv(Y)))),float(np.max(abs(Y@inv-np.eye(Y.shape[-1])))))
   maxcond=max(maxcond,float(np.max(np.linalg.cond(Y))))
  sign=np.sign(v[:,0]);changes+=0 if prev is None else int(np.count_nonzero(sign!=prev));prev=sign
  # bounded macro feedback from all four results, same law across models
  target=np.tanh(.15*(s[0]-5)+.10*(s[1]+1)+.10*(s[2]-6)+.6*(s[3]-2/3)+.10*i[2]); alpha=np.exp(-12/T)
  q=alpha*q+(1-alpha)*target if fb else 0.
  hist.append([m,N,T,f,fb,j,q,*s,*i])
 return dict(model=m,N=N,T=T,f=f,feedback=fb,mean=(avg/T).tolist(),inner=(inner/T).tolist(),early=(early/T).tolist(),early_delta=((avg-early)/T).tolist(),inverse_error=err,SIM_error=sim,condition_sample_max=maxcond,q=q,sign_changes=changes,seconds=time.perf_counter()-st),hist

def stress():
 # both operands have root label 0; compare the selected realized state, including inactive state.
 d=dirs(256); N=len(d); a=np.full(N,2.);v=.4*d;w=.5*d[:,[2,0,1]]; c=np.zeros(N);out={}
 for m in MODES:
  out[m]={}
  for name,b,z in [('active_positive',np.full(N,.75),w),('active_negative',np.full(N,-.75),w),('zero_projection_internal',np.zeros(N),w),('inactive_zero',np.zeros(N),np.zeros_like(w))]:
   A,B=operands(m,a,b,v,z,0.); sv=np.linalg.svd(B,compute_uv=False); ok=sv[:,-1]>1e-10; stable=sv[:,-1]>=.05
   R3=np.stack([A+B,A-B,A@B],1);s,i=summary(R3)
   row=dict(n=N,invertible=int(ok.sum()),stable=int(stable.sum()),first_three=s.tolist(),internal_norm=i.tolist(),min_singular=float(sv[:,-1].min()))
   if stable.any():
    X=A[stable];Y=B[stable];inv=np.linalg.inv(Y);row['division_scalar_mean']=float(np.trace(X@inv,axis1=-2,axis2=-1).real.mean()/X.shape[-1]);row['inverse_residual']=float(np.max(abs(Y@inv-np.eye(Y.shape[-1]))))
   out[m][name]=row
 return out

def main():
 rows=[];hist=[]
 for N,T,f,fb in [(128,256,23,False),(128,256,23,True),(128,256,46,True),(256,512,23,True)]:
  for m in MODES:
   r,h=run(m,N,T,f,fb);rows.append(r);hist+=h; print(m,N,T,f,fb,r['mean'],r['inverse_error'],flush=True)
 d=dirs(32768);a,b,v,w,c,_=fields(d,.347,.02,23);bench={}
 for m in MODES:
  R,*_=compute(m,a,b,v,w,c,.02);tm=[]
  for _ in range(7):
   t=time.perf_counter();R,*_=compute(m,a,b,v,w,c,.02);tm.append(1000*(time.perf_counter()-t))
  bench[m]={'ms_median':float(np.median(tm)),'output_bytes':R.nbytes}
 out={'runs':rows,'stress':stress(),'benchmark':bench,'total_nodes':sum(r['N']*r['T'] for r in rows),'total_four_ops':4*sum(r['N']*r['T'] for r in rows),'source_hashes':{f:hashlib.sha256(Path('/mnt/data',f).read_bytes()).hexdigest() for f in ['ZERO_ORBIT_R01.zip','ONL_ROOT_KLASIK_R02.zip','ONL_DISC_UCM_R01.zip'] if Path('/mnt/data',f).exists()}}
 (P/'results.json').write_text(json.dumps(out,indent=2,allow_nan=False));
 with (P/'history.csv').open('w') as f:
  w=csv.writer(f);w.writerow(['model','N','T','frequency','feedback','step','q','add','sub','mul','div','inner_add','inner_sub','inner_mul','inner_div']);w.writerows(hist)
 print('TOTAL',out['total_nodes'],out['total_four_ops']);print('BENCH',bench)
if __name__=='__main__':main()
