import numpy as np, csv, itertools, json
from scipy.linalg import eigh
from scipy.integrate import solve_ivp
from pathlib import Path
D=Path(__file__).parent
# S, Z (zero label), then graph g, element z, vertex v; all graph and particle labels are candidate representations.
labels=['S','Z']+[(g,z,v) for g in range(2) for z in range(1,4) for v in range(4)]
n=len(labels); idx={x:i for i,x in enumerate(labels)}
A=[np.array([[0,1,0,1],[1,0,1,0],[0,1,0,1],[1,0,1,0]]),np.ones((4,4),dtype=int)-np.eye(4,dtype=int)]
L=[np.diag(a.sum(1))-a for a in A]
X=np.zeros((n,n),dtype=int)
for j in [1]+[idx[g,z,0] for g in range(2) for z in range(1,4)]:X[0,j]=X[j,0]=1
P=np.diag([int(isinstance(x,tuple)) for x in labels]); G=np.diag([int(isinstance(x,tuple) and x[0]==1) for x in labels]); Z=np.diag([0 if isinstance(x,str) else x[1] for x in labels]);
Q=[np.diag([int(isinstance(x,tuple) and x[1]==z) for x in labels]) for z in range(1,4)]
I=np.eye(n,dtype=int); I2=np.eye(2,dtype=int); h=np.array([[1,-1],[-1,1]]); b=np.diag([0,1]);
P,G,Z=[np.kron(m,I2) for m in [P,G,Z]]; Q=[np.kron(m,I2) for m in Q]; B=np.kron(I,b); V=np.kron(X@X,b)
# Orbits under symmetries fixing injection vertex 0; exact indicator basis.
parts=[[0],[1]]
for g,z in itertools.product(range(2),range(1,4)):
 for orb in ([[0],[1,3],[2]] if g==0 else [[0],[1,2,3]]):parts.append([idx[g,z,v] for v in orb])
M=np.zeros((n,len(parts)),dtype=int)
for i,part in enumerate(parts):M[part,i]=1
M=np.kron(M,I2); U=M/np.sqrt(M.sum(0)); reps=np.argmax(M,axis=0)
psi=np.zeros(2*n,dtype=complex); psi[:2]=1/np.sqrt(2)
t=np.linspace(0,4,81); eps=.01
rows=[]; traces=[]; nonlinear=[]; certs=[]
def build(c,lam,gap,geo):
 K=c*(np.diag(X.sum(1))-X)
 for g,z in itertools.product(range(2),range(1,4)):
  ix=[idx[g,z,v] for v in range(4)]; K[np.ix_(ix,ix)]+=geo*L[g]+gap*z*np.eye(4,dtype=int)
 # swap graph configurations at corresponding nodes, exact symmetry intersection? This breaks independent orbits. Omit direct swap; source mediates graph conversion.
 return np.kron(K,I2)+np.kron(I,h)+lam*V

def expect(Y,O):return np.einsum('it,ij,jt->t',Y.conj(),O,Y,optimize=True).real

def geom(Y):
 p=expect(Y,P); q=expect(Y,G); f=np.divide(q,p,out=np.full_like(p,np.nan),where=p>1e-10)
 d=np.minimum(2,np.divide(1,f,out=np.full_like(f,np.inf),where=f>0)); gram=1-d*d/2
 return p,f,gram

for c,lam,gap,geo in itertools.product([1,2,3],[0,1,2],[1,2],[1,2]):
 H=build(c,lam,gap,geo); R=(H@M)[reps,:]; assert np.array_equal(H@M,M@R); assert np.array_equal(H,H.T)
 Hr=U.T@H@U; e,W=eigh(H); er,Wr=eigh(Hr); a=W.T@psi; ar=Wr.T@(U.T@psi)
 Y=W@(a[:,None]*np.exp(-1j*e[:,None]*t)); Yr=U@(Wr@(ar[:,None]*np.exp(-1j*er[:,None]*t)))
 # Degeneracy-invariant spectral projectors, not individual eigvectors.
 groups=[]
 for j,ev in enumerate(er):
  if not groups or abs(ev-er[groups[-1][0]])>1e-9:groups.append([j])
  else:groups[-1].append(j)
 weights=np.array([sum(abs(ar[g])**2) for g in groups]); active=np.flatnonzero(weights>1e-12); order=active[np.argsort(-weights[active])]
 def select(order):
  chosen=[]; tail=1.
  for j in order:
   if tail<=eps**2:break
   chosen.append(j);tail-=weights[j]
  ix=np.concatenate([groups[j] for j in chosen]); aa=np.zeros_like(ar);aa[ix]=ar[ix]
  ys=U@(Wr@(aa[:,None]*np.exp(-1j*er[:,None]*t)))
  # count distinct eigenvalues, each projected initial vector one dynamical source
  return len(chosen),np.linalg.norm(ar-aa),np.max(np.linalg.norm(Y-ys,axis=0))
 ka,tail,err=select(order); kl,tl,el=select(active)
 p,f,gram=geom(Y); valid=np.isfinite(f); ev0=float(np.vdot(psi,H@psi).real)
 ep=expect(Y,H); bp=expect(Y,B); x2=expect(Y,np.kron(X@X,I2)); xv=expect(Y,np.kron(X,I2));
 row=dict(c=c,portal=lam,gap=gap,geometry=geo,full_dim=len(H),orbit_dim=U.shape[1],spectral_sources=sum(weights>1e-12),adaptive=ka,low_energy=kl,tail=tail,error=err,low_tail=tl,low_error=el,orbit_error=np.max(np.linalg.norm(Y-Yr,axis=0)),norm_drift=np.max(abs(np.sum(abs(Y)**2,axis=0)-1)),energy_drift=np.max(abs(ep-ev0)),min_energy=e[0],initial_energy=ev0,max_manifest=p.max(),max_Z=expect(Y,Z).max(),higgs_range=np.ptp(bp),non_euclidean_samples=int(sum(gram[valid]<-1e-10)),valid_samples=int(sum(valid)),min_gram=np.min(gram[valid]),max_gram=np.max(gram[valid]),initial_X=xv[0],initial_X2=x2[0])
 rows.append(row); assert row['orbit_error']<1e-10 and err<=eps+1e-10 and el<=eps+1e-10 and e[0]>-1e-10
 for j in range(len(t)):
  traces.append(dict(c=c,portal=lam,gap=gap,geometry=geo,clock=t[j],source=float(sum(abs(Y[:2,j])**2)),zero_label=float(sum(abs(Y[2:4,j])**2)),Q=p[j],K4_cond=f[j],gram_min=min(0,gram[j]) if np.isfinite(gram[j]) else np.nan,Higgs=bp[j],Z=expect(Y[:,j:j+1],Z)[0],**{f'P{k+1}':expect(Y[:,j:j+1],op)[0] for k,op in enumerate(Q)}))
 # relational history: open chain propagation constraints, conditional states at equally spaced clock values
 if gap==geo==1:
  for beta in [.5,2.]:
   Gr=U.T@G@U
   def rhs(K,J):
    def f(_,y):return -1j*(K@y+beta*np.vdot(y,J@y).real*(J@y))
    return f
   y=solve_ivp(rhs(H,G),(0,4),psi,t_eval=t,rtol=2e-10,atol=2e-12,method='DOP853').y
   yr=solve_ivp(rhs(Hr,Gr),(0,4),U.T@psi,t_eval=t,rtol=2e-10,atol=2e-12,method='DOP853').y
   E=expect(y,H)+beta/2*expect(y,G)**2
   nonlinear.append(dict(c=c,portal=lam,beta=beta,norm_drift=np.max(abs(np.sum(abs(y)**2,axis=0)-1)),energy_drift=np.ptp(E),orbit_error=np.max(np.linalg.norm(y-U@yr,axis=0)),difference_linear=np.max(np.linalg.norm(y-Y,axis=0)),max_manifest=expect(y,P).max()))
  step=W@np.diag(np.exp(-1j*e*(t[1]-t[0])))@W.T
  certs.append(dict(c=c,portal=lam,history_constraint_norm=np.linalg.norm(Y[:,1:]-step@Y[:,:-1])/np.sqrt(len(t)),clock_probability_error=np.max(abs(np.sum(abs(Y)**2,axis=0)/len(t)-1/len(t)))))
def save(name,rs):
 with open(D/name,'w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rs[0]));w.writeheader();w.writerows(rs)
for name,r in [('linear.csv',rows),('traces.csv',traces),('nonlinear.csv',nonlinear),('history.csv',certs)]:save(name,r)
summary=dict(cases=len(rows),samples=len(traces),nonlinear_cases=len(nonlinear),history_cases=len(certs),dim_full=2*n,dim_reduced=U.shape[1],adaptive_total=sum(r['adaptive'] for r in rows),low_total=sum(r['low_energy'] for r in rows),spectral_total=sum(r['spectral_sources'] for r in rows),wins=sum(r['adaptive']<r['low_energy'] for r in rows),ties=sum(r['adaptive']==r['low_energy'] for r in rows),max_error=max(r['error'] for r in rows),max_orbit_error=max(r['orbit_error'] for r in rows),max_norm_drift=max(r['norm_drift'] for r in rows),max_energy_drift=max(r['energy_drift'] for r in rows),max_manifest=max(r['max_manifest'] for r in rows),max_higgs_range=max(r['higgs_range'] for r in rows),non_euclidean=sum(r['non_euclidean_samples'] for r in rows),geometry_samples=sum(r['valid_samples'] for r in rows),nonlinear_max_orbit_error=max(r['orbit_error'] for r in nonlinear),nonlinear_max_energy_drift=max(r['energy_drift'] for r in nonlinear),nonlinear_max_norm_drift=max(r['norm_drift'] for r in nonlinear),nonlinear_max_difference=max(r['difference_linear'] for r in nonlinear),history_max=max(r['history_constraint_norm'] for r in certs))
(D/'summary.json').write_text(json.dumps(summary,indent=2,default=lambda x:x.item()));print(json.dumps(summary,indent=2,default=lambda x:x.item()))
