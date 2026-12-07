import csv, math, json
from pathlib import Path
import numpy as np
from scipy.linalg import expm
D=Path(__file__).parent
rng=np.random.default_rng(20261206)
n=8; T=.5; g=.25; paths=128; steps=2048
A=np.diag(np.linspace(.1,.8,n)).astype(complex)
for j in range(n-1): A[j,j+1]=A[j+1,j]=.18/(j+1)
B=np.zeros((n,n),complex); C=B.copy()
for j in range(n-1):
 B[j,j+1]=B[j+1,j]=.12/(j+1)
 C[j,j+1]=-1j*.10/(j+1);C[j+1,j]=1j*.10/(j+1)
norm=lambda a:np.linalg.norm(a,2)
LA=norm(A); L=LA+1.5*g; alpha=1.5*g; M1=norm(B)+norm(C);M0=norm(B)+2*norm(C)
x0=.35**np.arange(n);x0=x0/np.linalg.norm(x0); x0=x0.astype(complex)
dw=rng.normal(size=(steps,paths))*np.sqrt(T/steps)

def rms(x):return float(np.sqrt(np.mean(np.sum(abs(x)**2,axis=-1))))
def phase(x,h):return x*np.exp(-1j*g*h*(abs(x)**2/(1+abs(x)**2)))
def batch_linear(eps,N):
 h=T/N;t=(np.arange(N)+.5)*h
 H=A[None,:,:]+np.cos(t/eps)[:,None,None]*B+np.sin(t/eps)[:,None,None]*C
 vals,V=np.linalg.eigh(H);return (V*np.exp(-1j*h*vals)[:,None,:])@V.conj().swapaxes(1,2)
def advance(x,U,h,factor):return phase(phase(x,h/2)@U.T,h/2)*factor[:,None]
def sim(eps,sigma,schedule,N,U):
 h=T/N; noise=dw.reshape(N,steps//N,paths).sum(axis=1)
 if sigma==0:noise=noise[:,:1]
 p=noise.shape[1];x=np.tile(x0,(p,1));y=x.copy();r=schedule[0][1];y[:,r:]=0
 y0err=rms(x-y);jumpvals=[]; maxnorm=0.; angle_err=0.
 changes={round(t/h):r for t,r in schedule[1:]}; cache={r:expm(-1j*h*A[:r,:r]) for _,r in schedule}
 scalar=np.ones(p)
 for j in range(N):
  fac=np.exp(sigma*noise[j]-.5*sigma*sigma*h);scalar*=fac
  x=advance(x,U[j],h,fac)
  y[:,:r]=advance(y[:,:r],cache[r],h,fac)
  if j+1 in changes:
   rnew=changes[j+1]; old=y.copy();y[:,rnew:]=0;r=rnew;jumpvals.append(rms(old-y))
  maxnorm=max(maxnorm,float(np.max(np.abs(np.linalg.norm(x,axis=1)-scalar))))
 # rotating coordinates, exact same unitary both states, 90 degree not required
 for omega in (math.pi,37.,300.):
  th=omega*T;W=np.eye(n);W[:2,:2]=[[math.cos(th),-math.sin(th)],[math.sin(th),math.cos(th)]]
  angle_err=max(angle_err,abs(rms((x-y)@W.T)-rms(x-y)))
 K=-1j*eps*(B*np.sin(T/eps)+C*(1-np.cos(T/eps)))
 return rms(x-y),rms(x-x@K.T-y),jumpvals,maxnorm,angle_err,x,y,y0err

def certificate(eps,sigma,schedule):
 M=math.exp(.5*sigma*sigma*T); k=eps*M0
 c=2*alpha+1+2*sigma*sigma
 S=k*(2*sigma*M)
 z=float(np.linalg.norm(x0[schedule[0][1]:])); jump_bounds=[]
 for j,(t,r) in enumerate(schedule):
  end=schedule[j+1][0] if j+1<len(schedule) else T
  dt=end-t; kap=norm(A[r:,:r]) if r<n else 0
  R=kap*M+k*(2*L+M1)*M
  z=math.sqrt(math.exp(c*dt)*z*z+math.expm1(c*dt)/c*(R*R+2*S*S))
  if j+1<len(schedule):
   rr=schedule[j+1][1];J=M if rr<r else 0.;z+=J;jump_bounds.append(J)
 return z+k*M,z,jump_bounds
rows=[]
schedules={'fixed4':[(0,4)],'adaptive2_5_3':[(0,2),(.125,5),(.375,3)]}
for eps in (.05,.01,.0025):
 uf=batch_linear(eps,steps);uc=batch_linear(eps,steps//2)
 for sigma in (0.,.2,.5):
  for name,sched in schedules.items():
   fine=sim(eps,sigma,sched,steps,uf);coarse=sim(eps,sigma,sched,steps//2,uc)
   bd,zb,jb=certificate(eps,sigma,sched)
   row=dict(epsilon=eps,sigma=sigma,schedule=name,paths=1 if sigma==0 else paths,steps=steps,rms_error=fine[0],bound=bd,corrected_error=fine[1],corrected_bound=zb,initial_error=fine[7],observed_jumps=';'.join(map(str,fine[2])),analytic_jump_bounds=';'.join(map(str,jb)),norm_error=fine[3],rotation_invariance_error=fine[4],fine_coarse_rms=max(rms(fine[5]-coarse[5]),rms(fine[6]-coarse[6])),pass_bound=fine[0]<=bd and fine[1]<=zb)
   rows.append(row)
with (D/'results.csv').open('w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
s=dict(cases=len(rows),bound_pass=sum(r['pass_bound'] for r in rows),max_error_bound_ratio=max(r['rms_error']/r['bound'] for r in rows),max_norm_error=max(r['norm_error'] for r in rows),max_rotation_error=max(r['rotation_invariance_error'] for r in rows),max_refinement_rms=max(r['fine_coarse_rms'] for r in rows),seed=20261206,T=T,steps=steps,paths=paths,g=g,L=float(L),alpha=alpha,M0=float(M0),M1=float(M1))
(D/'summary.json').write_text(json.dumps(s,indent=2));print(json.dumps(s,indent=2)); assert all(r['pass_bound'] for r in rows)
