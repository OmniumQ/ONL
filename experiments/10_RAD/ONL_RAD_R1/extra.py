import numpy as np, scipy.linalg as la, csv, time
from pathlib import Path
P=Path(__file__).parent;rng=np.random.default_rng(1908)
def save(name,rows):
 with (P/name).open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
# Exact discrete matrix dynamics with orthogonal source modes, row/column rotations and low-rank injections.
# dense SVD and factor QR/SVD are mathematically the same truncation; compare work/storage honestly.
rows=[]
def rot(X,theta):
 Y=X.copy(); c,s=np.cos(theta),np.sin(theta);Y[::2]=c*X[::2]-s*X[1::2];Y[1::2]=s*X[::2]+c*X[1::2];return Y
for n in [64,128,256,512]:
 U0=la.qr(rng.normal(size=(n,12)),mode='economic')[0];V0=la.qr(rng.normal(size=(n,12)),mode='economic')[0];s0=np.r_[1,.5,.2,np.zeros(9)]; steps=40;h=1/steps;tol=1e-4
 # Independent reference at every time; modes 3..11 grow and disappear, initial rank 3.
 ss=lambda k:np.r_[s0[:3],np.geomspace(.2,1e-5,9)*np.sin(np.pi*k/steps)**2]
 ref=lambda k:(rot(U0,.23*k*h)*ss(k))@rot(V0,.41*k*h).T
 outputs={}
 for method in ['dense_svd','factor_qr_svd','fixed_rank3']:
  U=U0[:,:3].copy();V=V0[:,:3].copy();s=s0[:3].copy();Y=(U*s)@V.T;err=0.;t0=time.perf_counter();times=0.;ranks=[];peakcore=0
  for k in range(steps):
   W=rot(U0[:,3:],.23*(k+1)*h);Q=rot(V0[:,3:],.41*(k+1)*h);ds=(ss(k+1)-ss(k))[3:];t1=time.perf_counter()
   if method=='dense_svd':
    Z=rot(rot(Y,.23*h).T,.41*h).T+(W*ds)@Q.T;U,s,Vh=la.svd(Z,full_matrices=False);V=Vh.T;peakcore=n
   else:
    A=np.column_stack([rot(U,.23*h)*s,W*ds]);B=np.column_stack([rot(V,.41*h),Q]);Q1,R1=la.qr(A,mode='economic');Q2,R2=la.qr(B,mode='economic');C=R1@R2.T;L,s,Rh=la.svd(C,full_matrices=False);U=Q1@L;V=Q2@Rh.T;peakcore=max(peakcore,C.shape[0]);
   tail=np.sqrt(np.r_[np.cumsum(s[::-1]**2)[::-1],0]);r=3 if method=='fixed_rank3' else max(1,int(np.flatnonzero(tail<=tol)[0]));U=U[:,:r];V=V[:,:r];s=s[:r];
   if method=='dense_svd':Y=(U*s)@V.T
   times+=time.perf_counter()-t1;ranks.append(r);err=max(err,la.norm((U*s)@V.T-ref(k+1)))
  outputs[method]=(U*s)@V.T
  rows.append(dict(n=n,method=method,steps=steps,max_error=err,mean_rank=np.mean(ranks),max_rank=max(ranks),peak_core_dim=peakcore,active_storage=n*n if method=='dense_svd' else (2*n+1)*max(ranks),kernel_seconds=times))
 assert la.norm(outputs['dense_svd']-outputs['factor_qr_svd'])<1e-9
save('factor_scaling.csv',rows)
# 3-factor tensor: exact orthogonal CP modes -> each mode unfolds with identical singular values.
rows=[]
for n in [8,16,24]:
 A,B,C=[la.qr(rng.normal(size=(n,6)),mode='economic')[0] for _ in range(3)]
 for t in np.linspace(0,2,41):
  s=np.array([1,.4,.1,.25*np.sin(np.pi*t/2)**2,.03*np.sin(np.pi*t/2)**2,1e-4]);X=np.einsum('ir,jr,kr,r->ijk',A,B,C,s);idx=np.argsort(-s);s=s[idx];tail=np.sqrt(np.r_[np.cumsum(s[::-1]**2)[::-1],0]);r=int(np.flatnonzero(tail<=.01)[0]);i=idx[:r];Y=np.einsum('ir,jr,kr,r->ijk',A[:,i],B[:,i],C[:,i],s[:r]);
  rows.append(dict(n=n,t=t,rank=r,error=la.norm(X-Y),tail=tail[r],full_storage=n**3,cp_storage=(3*n+1)*r,unfold_rank=int(np.sum(la.svdvals(X.reshape(n,-1))>1e-10))))
save('tensor.csv',rows)
# Physical two-qubit rank crossing: exp(-it X⊗X)|00> = cos(t)|00>-i sin(t)|11>.
# QD operator normalized F(xi) and SR isometry; source must be retained.
rows=[];X=np.array([[0,1],[1,0]],complex);H=np.kron(X,X);psi0=np.array([1,0,0,0],complex)
for t in np.linspace(0,np.pi,101):
 psi=la.expm(-1j*t*H)@psi0;S=la.svdvals(psi.reshape(2,2));
 for xi in [-1,-.1,-1e-6,0,1e-6,.1,1]:
  F=-1j*np.array([[0,1],[xi,0]]);D=np.diag([np.sqrt(1-xi*xi),0]);J=np.vstack([F,D]);q=np.array([np.cos(t),-1j*np.sin(t)]);rows.append(dict(t=t,xi=xi,schmidt_rank=int(sum(S>1e-12)),norm_error=abs(la.norm(psi)-1),energy=float(np.vdot(psi,H@psi).real),isometry=la.norm(J.conj().T@J-np.eye(2)),recovery=la.norm(J.conj().T@(J@q)-q),qd_error=la.norm(F@(-F/xi)-np.eye(2)) if xi!=0 else '',worst_inverse_probability=xi*xi if xi!=0 else ''))
save('schrodinger_sr.csv',rows)
print('extra done')
