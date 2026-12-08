import numpy as np, csv, json
from scipy.linalg import expm
from pathlib import Path
p=Path(__file__).parent
I=np.eye(2); X=np.array([[0,1],[1,0]]); Z=np.diag([1,-1]); Y=np.array([[0,-1j],[1j,0]])
# units: omega_ref=1, x=omega_ref*t, g'=g/omega_ref, k'=kappa/omega_ref
errs={k:0. for k in ['square','arithmetic','division','propagator','lindblad_block','trace','positivity','null_mean']}; counts={k:0 for k in errs}
def check(k,e):
    errs[k]=max(errs[k],float(e)); counts[k]+=1
norm=lambda a: np.max(np.abs(a))
rows=[]
for u in [.25,.5,1.,2.]: # u=2g/omega_ref
 for v in [0,.25,.5,.75,1.,1.25,1.5,2.,3.]: # v=kappa/(2omega_ref)
  E=u*X-1j*v*Z; tau=u*u-v*v; k=2*v; g=u/2
  check('square',norm(E@E-tau*I))
  rho=(I+Y)/2
  check('null_mean',abs(np.trace(rho@E)))
  for a in range(-2,3):
   for b in range(-2,3):
    A=a*I+b*E
    for c in range(-2,3):
     for d in range(-2,3):
      B=c*I+d*E; D=c*c-tau*d*d
      for actual,expected in [(A+B,(a+c)*I+(b+d)*E),(A-B,(a-c)*I+(b-d)*E),(A@B,(a*c+tau*b*d)*I+(a*d+b*c)*E)]:check('arithmetic',norm(actual-expected))
      if D!=0:
       Q=((a*c-tau*b*d)*I+(b*c-a*d)*E)/D
       check('division',norm(Q@B-A))
  H=np.zeros((3,3),complex); H[:2,:2]=g*X
  L=np.zeros((3,3),complex); L[2,0]=np.sqrt(k); D=L.conj().T@L; I3=np.eye(3)
  # column-major vectorization
  Li=-1j*(np.kron(I3,H)-np.kron(H.T,I3))+np.kron(L.conj(),L)-.5*(np.kron(I3,D)+np.kron(D.T,I3))
  for t in np.linspace(0,4,41):
   if tau==0: C=1; S=t/2
   else:
    w=np.sqrt(complex(tau)); C=np.cos(w*t/2); S=np.sin(w*t/2)/w
   K=np.exp(-k*t/4)*(C*I-1j*S*E)
   Kref=expm((-1j*g*X-k/2*np.diag([1,0]))*t)
   check('propagator',norm(K-Kref))
   for psi in [np.array([1,0]),np.array([0,1]),np.array([1,1j])/np.sqrt(2)]:
    r0=np.zeros((3,3),complex); r0[:2,:2]=np.outer(psi,psi.conj()); r=(expm(Li*t)@r0.reshape(-1,order='F')).reshape((3,3),order='F'); p0=K@psi
    check('lindblad_block',norm(r[:2,:2]-np.outer(p0,p0.conj())))
    check('trace',abs(np.trace(r)-1)); check('positivity',max(0,-np.linalg.eigvalsh(r).min()))
  if u==1:
   t=np.pi/2; K=expm((-1j*g*X-k/2*np.diag([1,0]))*t); p0=K@np.array([0,1]); prob=np.abs(p0)**2
   rows.append(dict(kappa_over_omega=k,tau=tau,condition_number=None if u==v else (u+v)/abs(u-v),p_photon=float(prob[0]),p_atom=float(prob[1]),p_loss=float(1-prob.sum())))
with (p/'physical.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
result={'max_errors':errs,'counts':counts,'parameter_pairs':36,'time_points_per_pair':41,'initial_states':3,'rows':rows}
(p/'results.json').write_text(json.dumps(result,indent=2));print(json.dumps(result,indent=2));assert max(errs.values())<1e-10
