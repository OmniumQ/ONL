import numpy as np, pandas as pd, json, math
from scipy.linalg import expm
from scipy.special import erfcx, roots_hermitenorm, roots_legendre
from scipy.stats import binom
from pathlib import Path
D=Path(__file__).parent
I=np.eye(2,dtype=complex); X=np.array([[0,1],[1,0]],complex); Y=np.array([[0,-1j],[1j,0]],complex); Z=np.diag([1,-1]).astype(complex); A=np.array([[0,1],[0,0]],complex)
V=np.eye(4,dtype=complex)[:,[1,2]]; P=V@V.conj().T
ps=[X,Y,Z]; vec=lambda a:a.reshape(-1,order='F'); mat=lambda a,d:a.reshape(d,d,order='F')
def op(a,k,n): return a if n==1 else (np.kron(a,I) if k==0 else np.kron(I,a))
def dis(a):
 d=len(a); q=a.conj().T@a; return np.kron(a.conj(),a)-.5*(np.kron(np.eye(d),q)+np.kron(q.T,np.eye(d)))
def hgen(h):
 d=len(h); return -1j*(np.kron(np.eye(d),h)-np.kron(h.T,np.eye(d)))
def noise(n,C,local,amp,angle=0,scale=1):
 # Rotated logical frame: physical lab basis -> R_y(angle) adjoint
 c,s=np.cos(angle),np.sin(angle); R=np.array([[c,0,-s],[0,1,0],[s,0,c]])
 C=R@C@R.T; l,U=np.linalg.eigh(C); d=2**n; L=np.zeros((d*d,d*d),complex)
 for k in range(3):
  b=sum(U[j,k]*ps[j] for j in range(3)); b=sum(op(b,i,n) for i in range(n))/2
  L+=max(l[k],0)*scale*dis(b)
 for i in range(n):
  for a in ps: L+=local/3*dis(op(a/2,i,n))
  # amplitude damping along fixed lab Z; rotation back to logical frame
  W=expm(-1j*angle*Y/2); L+=amp*dis(op(W.conj().T@A@W,i,n))
 return L

def colinputs(n):
 W=I if n==1 else V
 return np.stack([vec(np.outer(W[:,i],W[:,j].conj())) for i in range(2) for j in range(2)],axis=1)
def metrics(M,n,U):
 W=(I if n==1 else V)@U; pp=W@W.conj().T; d=2**n
 F=sum(np.vdot(W[:,i],mat(M[:,2*i+j],d)@W[:,j]) for i in range(2) for j in range(2)).real/4
 surv=sum(np.trace(pp@mat(M[:,2*i+i],d)).real for i in range(2))/2
 trace=max(abs(np.trace(mat(M[:,2*i+j],d))-(i==j)) for i in range(2) for j in range(2))
 choi=np.block([[mat(M[:,2*i+j],d)/2 for j in range(2)] for i in range(2)])
 return F,1-surv,trace,np.linalg.eigvalsh((choi+choi.conj().T)/2).min()
def Cmat(theta,g,trans):
 v=np.array([np.sin(theta),0,np.cos(theta)]); return g*np.outer(v,v)+trans*np.eye(3)
def dep(n,p):
 d=2**n; T=np.eye(d*d,dtype=complex)
 for i in range(n):
  B=(1-p)*np.eye(d*d,dtype=complex)+p/3*sum(np.kron(op(a,i,n).conj(),op(a,i,n)) for a in ps); T=B@T
 return T

def estimate(C,rng,samples):
 z=rng.multivariate_normal(np.zeros(3),C,size=samples); # constrained to rotation in XZ plane
 return z.T@z/samples

def choose(C,old,dt,p,over,method):
 M=C[np.ix_([0,2],[0,2])]; l,U=np.linalg.eigh(M); a=np.arctan2(U[0,-1],U[1,-1]); a=old+(a-old+np.pi/2)%np.pi-np.pi/2
 n=lambda a:np.array([np.sin(a),np.cos(a)])
 gain=dt*(n(a)@M@n(a)-n(old)@M@n(old)); cost=2*p+over*.05
 if method=='fixed':return old
 if method=='guard' and (l[-1]/max(np.trace(C),1e-15)<.6 or gain<=cost or abs(a-old)<np.deg2rad(5)):return old
 return a

def simulate(angles,g,trans,local,amp,method,task='gate',seed=0,samples=64,p=.002,over=.04,scale=1.,dt=.5):
 n=1 if method=='bare' else 2; M=colinputs(n); old=0.; switches=0; angle_sum=0.; elapsed=0.; U=I.copy(); max_trace=0.; hist=[]
 rng=np.random.default_rng(seed)
 for k,theta in enumerate(angles):
  C=Cmat(theta,g,trans); est=estimate(C,rng,samples) if method in ['adaptive','guard'] else C
  a=choose(est,old,dt,p,over,'guard' if method=='guard' else 'adaptive') if method in ['adaptive','guard','oracle'] else 0.
  # coordinate frame moves with code; instantaneous ideal physical U mapping old -> new is identity in co-moving frame
  L=noise(n,C,local,amp,a,scale)
  if abs(a-old)>1e-10:
   switches+=1; angle_sum+=abs(a-old); M=expm(L*over)@dep(n,p)@M; elapsed+=over
  # alternate noncommuting logical rotations, total gate schedule is known before data
  h=(np.pi/8/dt)*(X if k%2==0 else Z) if task=='gate' else np.zeros((2,2),complex)
  H=h if n==1 else V@h@V.conj().T
  M=expm((L+hgen(H))*dt)@M; U=expm(-1j*h*dt)@U; elapsed+=dt
  old=a; hist.append((theta,a))
 F,leak,tr,ch=metrics(M,n,U)
 return dict(F_e=F,leakage=leak,trace_error=tr,choi_min=ch,switches=switches,rotation_rad=angle_sum,elapsed=elapsed,axis_rmse_rad=np.sqrt(np.mean([np.sin(t-a)**2 for t,a in hist])))

# ideal null and logical algebra
L=(op(Z,0,2)+op(Z,1,2))/2
XL=(np.kron(X,X)+np.kron(Y,Y))/2; YL=(np.kron(Y,X)-np.kron(X,Y))/2; ZL=(op(Z,0,2)-op(Z,1,2))/2
checks={'null_norm':float(np.linalg.norm(L@V)), 'logical_max_error':float(max(np.linalg.norm(V.conj().T@q@V-a) for q,a in zip([XL,YL,ZL],ps))), 'gate_commutator_max':float(max(np.linalg.norm(L@q-q@L) for q in [XL,YL,ZL]))}
# independent scalar reference at t=2. ideal correlated noise, and local dephasing-only analytic result
for task in ['idle','gate']:
 r=simulate(np.zeros(4),.8,0,0,0,'fixed',task,p=0,over=0); checks['ideal_'+task]=r
# full suite: same physical rates, different controls; 40 paired covariance samples
scenarios={'static':(np.zeros(8),.8,.015,.03,.01), 'slow':(np.deg2rad([0,8,16,24,32,40,48,56]),.8,.015,.03,.01),'rotate':(np.deg2rad([0,30,60,90,120,150,180,210]),.8,.015,.03,.01),'jump':(np.deg2rad([0,90,0,90,0,90,0,90]),.8,.015,.03,.01),'isotropic':(np.zeros(8),0.,.28,.03,.01),'local_dominant':(np.deg2rad([0,30,60,90,120,150,180,210]),.08,.015,.55,.2)}
rows=[]
for name,(angles,g,tr,loc,amp) in scenarios.items():
 for task in ['idle','gate']:
  for method in ['bare','fixed','oracle','adaptive','guard']:
   for seed in (range(40) if method in ['adaptive','guard'] else [0]):
    rows.append(dict(scenario=name,task=task,method=method,seed=seed,**simulate(angles,g,tr,loc,amp,method,task,seed)))
pd.DataFrame(rows).to_csv(D/'dynamic.csv',index=False)
# overhead scan on rotating gate and stationary gate; paired seeds
rows2=[]
for name in ['static','slow','rotate','jump']:
 angles,g,tr,loc,amp=scenarios[name]
 for p in [.0,.002,.01,.03,.08]:
  for over in [.0,.04,.15]:
   for meth in ['adaptive','guard']:
    for seed in range(12):rows2.append(dict(scenario=name,pulse_p=p,overhead=over,method=meth,seed=seed,**simulate(angles,g,tr,loc,amp,meth,'gate',seed,p=p,over=over)))
pd.DataFrame(rows2).to_csv(D/'overhead.csv',index=False)
# QEC repetition comparison on memory; common Brownian angle variance gamma_c*t; local independent angles var gamma_l*t
nodes,weights=roots_hermitenorm(160);weights/=np.sqrt(2*np.pi); qrows=[]
for g in [0,.2,.8,2.]:
 for loc in [.0,.03,.2,.8]:
  for t in [.1,1,4,10]:
   p=(1-np.exp(-loc*t/2)*np.cos(np.sqrt(g*t)*nodes))/2
   bare=(1+np.exp(-(g+loc)*t/2))/2; dfs=(1+np.exp(-loc*t))/2
   for n in [3,5,9]:
    qrows.append(dict(g=g,local=loc,t=t,n=n,bare_F_e=bare,DFS_F_e=dfs,repetition_F_e=1-weights@binom.sf(n//2,n,p)))
pd.DataFrame(qrows).to_csv(D/'repetition.csv',index=False)
# Fractional static latent rate: E_{a,1}(-t^a) = E exp(-t R_a). shared rate ONLY, not changing Caputo order or a driven fractional Lindbladian.
fr=[]
for a in [.3,.5,.7,1.]:
 for t in [.1,1.,4.,10.]:
  for local in [0,.03,.2]:
   for nodes_n in [128,256]:
    x,w=roots_legendre(nodes_n);u=(x+1)/2;w=w/2; R=np.ones_like(u) if a==1 else np.exp((np.log(np.sin(np.pi*a*u))-np.log(np.sin(np.pi*a*(1-u))))/a)
    c=w@np.exp(-t*R); bare=(1+c*np.exp(-local*t/2))/2; dfs=(1+np.exp(-local*t))/2
    # mismatch angle exact for pure common noise, full channel on two qubits through mixture of collective phase rotations
    fr.append(dict(alpha=a,t=t,local=local,nodes=nodes_n,C=c,bare_F_e=bare,DFS_F_e=dfs,half_order_error=abs(c-erfcx(np.sqrt(t))) if a==.5 else np.nan))
pd.DataFrame(fr).to_csv(D/'fractional.csv',index=False)
# ONL-AS/RAD covariance truncation: rigorous generator trace-norm bound 2||A||^2 sum dropped eigenvalues; use CP full vs truncated outputs
rr=[]
for trans in [0,.001,.015,.1,.28]:
 C=Cmat(.6,.8,trans); l,U=np.linalg.eigh(C); C1=l[-1]*np.outer(U[:,-1],U[:,-1]); t=1.
 for n in [1,2]:
  L0=noise(n,C,.03,.01); L1=noise(n,C1,.03,.01); M=colinputs(n); W=I if n==1 else V; rho=np.outer(W[:,0],W[:,0].conj()); a=mat(expm(t*L0)@vec(rho),2**n); b=mat(expm(t*L1)@vec(rho),2**n)
  err=np.linalg.svd(a-b,compute_uv=False).sum(); bound=2*(n/2)**2*t*l[:-1].sum(); rr.append(dict(trans=trans,n=n,discarded_eigen_sum=l[:-1].sum(),trace_norm_error=err,bound=bound))
pd.DataFrame(rr).to_csv(D/'rank.csv',index=False)
# verify classic fixed and adaptive implementation in lab vs moving coordinate for one noisy two-qubit gate path, including switching map, overhead
angles,g,tr,loc,amp=scenarios['rotate'];M=colinputs(2);old=0;U=I.copy(); rng=np.random.default_rng(5)
for k,theta in enumerate(angles):
 C=Cmat(theta,g,tr); a=choose(estimate(C,rng,64),old,.5,.002,.04,'guard'); W=np.kron(expm(-1j*a*Y/2),expm(-1j*a*Y/2)); Wold=np.kron(expm(-1j*old*Y/2),expm(-1j*old*Y/2)); L=noise(2,C,loc,amp)
 if abs(a-old)>1e-10:
  R=W@Wold.conj().T; M=expm(L*.04)@dep(2,.002)@np.kron(R.conj(),R)@M
 h=np.pi/4*(X if k%2==0 else Z); H=W@V@h@V.conj().T@W.conj().T; M=expm((L+hgen(H))*.5)@M; U=expm(-1j*h*.5)@U;old=a
M=np.kron(W.T,W.conj().T)@M; ref=metrics(M,2,U); native=simulate(angles,g,tr,loc,amp,'guard','gate',5)
checks['lab_vs_comoving_fidelity_error']=abs(ref[0]-native['F_e']);checks['lab_vs_comoving_leakage_error']=abs(ref[1]-native['leakage'])
checks['dynamic_max_trace_error']=max(r['trace_error'] for r in rows); checks['dynamic_min_choi_eigenvalue']=min(r['choi_min'] for r in rows); checks['fractional_half_order_max_256']=max(r['half_order_error'] for r in fr if r['nodes']==256 and r['alpha']==.5);checks['rank_max_bound_violation']=max(r['trace_norm_error']-r['bound'] for r in rr)
(D/'summary.json').write_text(json.dumps(checks,indent=2));print(json.dumps(checks,indent=2))
print(pd.DataFrame(rows).groupby(['scenario','task','method'])[['F_e','leakage','switches','elapsed']].median().round(5).to_string())
