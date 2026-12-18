import numpy as np, time, json, platform
from pathlib import Path
P=Path(__file__).parent
I=np.eye(2,dtype=complex); S=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]],complex)
def mat(a): return a[...,0,None,None]*I+np.einsum('...i,ijk->...jk',a[...,1:],S)
def coeff(A): return np.concatenate((np.trace(A,axis1=-2,axis2=-1)[...,None]/2,np.einsum('...ij,kji->...k',A,S)/2),axis=-1)
def mul(A,B):
 a,v=A[...,:1],A[...,1:]; b,w=B[...,:1],B[...,1:]; return np.concatenate((a*b+np.sum(v*w,axis=-1,keepdims=True),a*w+b*v+1j*np.cross(v,w)),axis=-1)
def inv(A):
 a,v=A[...,:1],A[...,1:]; d=a*a-np.sum(v*v,axis=-1,keepdims=True); return np.concatenate((a,-v),axis=-1)/d
def four(A,B): return (A+B,A-B,mul(A,B),mul(A,inv(B)))
def dense(A,B): return (A+B,A-B,A@B,A@np.linalg.inv(B))
def rot(v,k,t):
 c=np.cos(t)[...,None]; s=np.sin(t)[...,None]; return c*v+s*np.cross(k,v)+(1-c)*np.sum(k*v,axis=-1,keepdims=True)*k
def grid(N):
 j=np.arange(N); z=1-2*(j+.5)/N; p=np.pi*(3-np.sqrt(5))*j; r=np.sqrt(1-z*z);return np.stack((r*np.cos(p),r*np.sin(p),z),axis=-1)
def sim(N,T,plane=False):
 d=grid(N); d=d[None,:,None,:]; t=((np.arange(T)+.5)/T)[:,None,None]; k=np.array([1,2,3])/np.sqrt(14); l=np.array([-2,1,1])/np.sqrt(6)
 if plane: d=np.stack((np.sqrt(1-d[...,2]**2),np.zeros_like(d[...,2]),d[...,2]),axis=-1); k=l=np.array([0,1,0])
 # dimensionless rapid angles: 23 and 31 turns over one macro interval plus modulation
 alpha=2*np.pi*23*t+.25*np.sin(2*np.pi*3*t); beta=2*np.pi*31*t+.4*np.cos(2*np.pi*5*t)
 da=rot(d,k,alpha); db=rot(d,l,beta); sa=np.array([1,1,-1,-1])[None,None,:]; sb=np.array([1,-1,1,-1])[None,None,:]
 ca=.85*np.tanh(2*np.sin(2*np.pi*17*t+2*d[...,0])+.7*d[...,2]); cb=.8*np.tanh(2*np.cos(2*np.pi*19*t+1.7*d[...,1])-.4*d[...,2]);
 w=(1+sa*ca)*(1+sb*cb)/4*(1+.35*d[...,0]+.2*d[...,2])/N; w=w/w.sum(axis=(1,2),keepdims=True)
 ra=1+.12*np.sin(2*np.pi*11*t+d[...,0]); rb=1+.10*np.cos(2*np.pi*13*t+d[...,1]); va=sa[...,None]*ra[...,None]*da; vb=sb[...,None]*rb[...,None]*db
 a=np.broadcast_to(2+.15*d[...,2]+.1*np.cos(2*np.pi*2*t),va.shape[:-1]); b=np.broadcast_to(3+.2*d[...,0]+.1*np.sin(2*np.pi*2*t),vb.shape[:-1]); A=np.concatenate((a[...,None],va),axis=-1).astype(complex); B=np.concatenate((b[...,None],vb),axis=-1).astype(complex)
 # SIM: shared source-referenced chart, reconstruct the micro scalar coordinates
 o=10+.4*np.sin(2*np.pi*3*t); h=2+.3*np.cos(2*np.pi*5*t); err_sim=max(np.max(abs((o+h*a-o)/h-a)),np.max(abs((o+h*b-o)/h-b))); idx=np.floor((o+h*a-o)/h); theta=(o+h*a-o)/h-idx; err_index=np.max(abs(idx+theta-a));
 # MT: translate to condition-dependent chart then transport back, for all four operations
 chi=.2*np.sin(2*np.pi*7*t)+.1*d[...,2]; At=A.copy(); Bt=B.copy(); At[...,0]-=chi; Bt[...,0]-=chi; At[...,0]+=chi; Bt[...,0]+=chi
 F=four(A,B); G=four(At,Bt); err_mt=0.
 for f,g in zip(F,G):
  g[...,0]-=chi; g[...,0]+=chi; err_mt=max(err_mt,float(np.max(abs(f-g))))
 # unitary similarity map, verify real rotation formula for sample across micro times/directions
 tt=np.arange(T)[::max(1,T//32)]; uu=np.cos(alpha[tt]/2)[...,None,None]*I-1j*np.sin(alpha[tt]/2)[...,None,None]*np.einsum('i,ijk->jk',k,S); base=np.concatenate((np.zeros((len(tt),N,1,1)),np.broadcast_to(d,(len(tt),N,1,3))),axis=-1); Urot=uu@mat(base)@uu.conj().swapaxes(-2,-1); err_rot=np.max(abs(coeff(Urot)[...,1:]-da[tt])); err_unit=np.max(abs(uu@uu.conj().swapaxes(-2,-1)-I))
 avg=lambda x: np.mean(np.sum(w[...,None]*x,axis=(1,2)),axis=0)
 M=np.array([avg(f) for f in F]); macro_early=np.array(four(avg(A),avg(B))); classical=np.array([np.mean(np.sum(w*x,axis=(1,2))) for x in (a+b,a-b,a*b,a/b)])
 # state-dependent QD: fixed valid rho with Bloch vector r, complex generalized expectation
 r=np.array([.2,.3,.4]); qd=F[3][...,0]+np.sum(F[3][...,1:]*r,axis=-1); qd_avg=np.mean(np.sum(w*qd,axis=(1,2)))
 err=np.max(abs(mul(F[3],B)-A)); mx=np.max(abs(F[2]-mul(B,A)),axis=-1); frac=np.mean(mx>1e-10)
 # actual sign dominance switches (not physical frequencies)
 switches=int(np.count_nonzero(np.diff(ca>0,axis=0))+np.count_nonzero(np.diff(cb>0,axis=0)))
 return M,macro_early,classical,qd_avg,dict(SIM=float(err_sim),index=float(err_index),MT=err_mt,rotation=float(err_rot),unitarity=float(err_unit),division=float(err),noncommuting=float(frac),dominant_sign_switches=switches), A.reshape(-1,4),B.reshape(-1,4),w
def serial(a):
 a=np.asarray(a); return np.stack((a.real,a.imag),axis=-1).tolist()
# ordinary family scalar/2 coefficient comparisons on common deterministic input arrays
rng=np.random.default_rng(20261209); N=65536; a=rng.uniform(1.7,2.3,N);b=rng.uniform(2.7,3.3,N);u=rng.choice([-1.,1.],N);v=rng.choice([-1.,1.],N)
def scalar():return a+b,a-b,a*b,a/b
def pair(tau):
 A=pairA;B=pairB;d=b*b-tau*v*v;return A+B,A-B,np.stack((a*b+tau*u*v,a*v+b*u),-1),np.stack(((a*b-tau*u*v)/d,(u*b-a*v)/d),-1)
def bench(fn):
 fn(); ts=[]
 for _ in range(9):
  t=time.perf_counter(); x=fn();ts.append(time.perf_counter()-t)
 return round(1000*np.median(ts),4)
M,E,C,Q,checks,A,B,w0=sim(64,256); Mf,Ef,Cf,Qf,checksf,Af,Bf,wf=sim(128,512); Mp,Ep,Cp,Qp,checksp,_,_,_=sim(64,256,True)
ix=rng.choice(len(Af),N,replace=False); A=Af[ix].copy(); B=Bf[ix].copy(); a=A[:,0].real.copy(); b=B[:,0].real.copy(); u=np.where(ix%4<2,1.,-1.)*np.linalg.norm(A[:,1:].real,axis=-1); v=np.where(ix%2==0,1.,-1.)*np.linalg.norm(B[:,1:].real,axis=-1); DA,DB=mat(A),mat(B); fc=four(A,B); fd=dense(DA,DB); eq=[float(np.max(abs(mat(x)-y))) for x,y in zip(fc,fd)]
# optimized same-input explicit 2x2 adjugate: fair comparator not only generic linalg

def dinv(X):
 d=X[:,0,0]*X[:,1,1]-X[:,0,1]*X[:,1,0];Y=np.empty_like(X);Y[:,0,0]=X[:,1,1];Y[:,1,1]=X[:,0,0];Y[:,0,1]=-X[:,0,1];Y[:,1,0]=-X[:,1,0];return Y/d[:,None,None]
def densefast():return DA+DB,DA-DB,DA@DB,DA@dinv(DB)
fast=densefast(); eqfast=[float(np.max(abs(mat(x)-y))) for x,y in zip(fc,fast)]
pairA=np.stack((a,u),-1);pairB=np.stack((b,v),-1)
# explicit Pauli components, no general matrix inverse or cross-product helper

def mulfast(A,B):
 a,x,y,z=A.T; b,u,v,w=B.T; C=np.empty_like(A); C[:,0]=a*b+x*u+y*v+z*w; C[:,1]=a*u+b*x+1j*(y*w-z*v); C[:,2]=a*v+b*y+1j*(z*u-x*w); C[:,3]=a*w+b*z+1j*(x*v-y*u); return C

def coefffast():
 B1=B.copy(); B1[:,1:]*=-1; B1/= (B[:,0]**2-np.sum(B[:,1:]**2,axis=1))[:,None]; return A+B,A-B,mulfast(A,B),mulfast(A,B1)
cf=coefffast(); eqcf=[float(np.max(abs(x-y))) for x,y in zip(cf,fc)]
times={'scalar' :bench(scalar),'ONL_tau0':bench(lambda:pair(0)),'OMNL_tau1':bench(lambda:pair(1)),'ONL_tau_minus1':bench(lambda:pair(-1)),'OONL_Pauli_coeff':bench(lambda:four(A,B)),'OONL_Pauli_explicit':bench(coefffast),'standard_quantum_dense':bench(lambda:dense(DA,DB)),'standard_quantum_2x2_adjugate':bench(densefast)}
# source-zero cases on sphere: actual 0, +/- direction and simultaneous mean cancellation
z=grid(128); src=np.concatenate((np.zeros((len(z),1)),z),axis=-1).astype(complex); sx=np.concatenate((np.full((len(z),1),2.),z),axis=-1); src_identity=float(np.max(abs(mul(src,inv(src))-np.array([1,0,0,0])))); src_nonzero=float(np.min(np.linalg.norm(mat(src),axis=(1,2))));
res=dict(cpu=platform.processor() or platform.machine(),numpy=np.__version__,N_bench=N,median_ms=times,matched_error=eq,matched_adjugate_error=eqfast,micro_checks=checksf,macro=serial(Mf),macro_early=serial(Ef),classical_macro=Cf.tolist(),macro_plane=serial(Mp),macro_qd=serial(Qf),convergence_max=float(np.max(abs(Mf-M))),convergence_by_op=np.max(abs(Mf-M),axis=-1).tolist(),macro_early_diff=np.max(abs(Mf-Ef),axis=-1).tolist(),sphere_plane_diff=np.max(abs(M-Mp),axis=-1).tolist(),source_inverse_error=src_identity,source_matrix_min_norm=src_nonzero,source_cancel_mean=float(np.max(abs((src+-src)/2))),micro_count=128*4*512,coarse_micro_count=64*4*256)
# Matched macro controls: same scalar inputs, radii, signs, time samples and quadrature weights.
weights=(wf/len(wf)).reshape(-1); idxall=np.arange(len(Af)); aa=Af[:,0].real; bb=Bf[:,0].real; uu=np.where(idxall%4<2,1.,-1.)*np.linalg.norm(Af[:,1:].real,axis=1); vv=np.where(idxall%2==0,1.,-1.)*np.linalg.norm(Bf[:,1:].real,axis=1)
family={}
for tau in (0,1,-1):
 den=bb*bb-tau*vv*vv; f=[np.stack((aa+bb,uu+vv),-1),np.stack((aa-bb,uu-vv),-1),np.stack((aa*bb+tau*uu*vv,aa*vv+bb*uu),-1),np.stack(((aa*bb-tau*uu*vv)/den,(uu*bb-aa*vv)/den),-1)]; family[str(tau)]=[np.sum(weights[:,None]*x,axis=0).tolist() for x in f]
# controlled plane ablation: same weights, scalar values, radii; project direction to XZ then renormalize (chosen ablation, not previous code).
def toplane(C):
 D=C.copy(); r=np.linalg.norm(D[:,1:],axis=1); D[:,2]=0; D[:,1:]*=(r/np.linalg.norm(D[:,1:],axis=1))[:,None]; return D
plane=np.array([np.sum(weights[:,None]*x,axis=0) for x in four(toplane(Af),toplane(Bf))])
# full quadrature vs exact conditional moment reduction (independent sign weights at each t,d).
AG=Af.reshape(-1,4,4); BG=Bf.reshape(-1,4,4); WG=weights.reshape(-1,4); W=WG.sum(axis=1); Psg=WG/W[:,None]; pa=Psg[:,0]+Psg[:,1]; pb=Psg[:,0]+Psg[:,2]; factor_err=float(np.max(abs(Psg-np.stack((pa*pb,pa*(1-pb),(1-pa)*pb,(1-pa)*(1-pb)),axis=1))))
# use same input and output aggregate for both methods, precomputed node-local probabilities
Ap,Am=AG[:,0,:].copy(),AG[:,2,:].copy(); Bp,Bm=BG[:,0,:].copy(),BG[:,1,:].copy(); pa=pa[:,None];pb=pb[:,None]; W=W[:,None]
def macro_enum(): return np.array([np.sum(weights[:,None]*x,axis=0) for x in four(Af,Bf)])
def macro_reduce():
 Abar=pa*Ap+(1-pa)*Am; Bbar=pb*Bp+(1-pb)*Bm; Binvbar=pb*inv(Bp)+(1-pb)*inv(Bm); return np.array([np.sum(W*x,axis=0) for x in (Abar+Bbar,Abar-Bbar,mul(Abar,Bbar),mul(Abar,Binvbar))])
me=macro_enum(); mr=macro_reduce(); tm_enum=bench(macro_enum); tm_reduce=bench(macro_reduce)
# QD and Born rule check on matching matrices; QD is generally complex, not a Born probability.
r=np.array([.2,.3,.4]); rho=(I+np.einsum('i,ijk->jk',r,S))/2; qd_err=float(np.max(abs(np.trace(rho@fd[3],axis1=-2,axis2=-1)-(fc[3][:,0]+fc[3][:,1:]@r))))
k=np.array([1,2,3])/np.sqrt(14); ts=np.linspace(0,2*np.pi,257); U=np.cos(ts/2)[:,None,None]*I-1j*np.sin(ts/2)[:,None,None]*np.einsum('i,ijk->jk',k,S); psi=U@np.array([1.,0.]); born=abs(psi[:,1])**2; born2=(1-rot(np.array([0,0,1.]),k,ts)[:,2])/2
res.update(family_macro=family,controlled_plane_macro=serial(plane),controlled_plane_diff=np.max(abs(me-plane),axis=1).tolist(),explicit_coeff_error=eqcf,macro_reduction_max_error=float(np.max(abs(me-mr))),sign_factorization_error=factor_err,macro_enumeration_ms=tm_enum,macro_reduction_ms=tm_reduce,macro_speedup=tm_enum/tm_reduce,macro_direction_time_nodes=len(AG),qd_matrix_error=qd_err,born_error=float(np.max(abs(born-born2))),born_min=float(born.min()),born_max=float(born.max()))
(P/'results.json').write_text(json.dumps(res,indent=2)); print(json.dumps(res,indent=2))
