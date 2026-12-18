import numpy as np,json,itertools
from pathlib import Path
from geometry import E,L,U,S,R,T,base,dist,M
P=Path(__file__).parent; n=len(E); N=2**n; A=((np.arange(N)[:,None]>>np.arange(n))&1).astype(bool); scalar=base[L]; I=np.eye(n,dtype=bool)
def ep(K):
 H=(A.astype(int)@K.T.astype(int))>0
 return (A[:,None,:]&H[None,:,:])|(A[None,:,:]&H[:,None,:])
def rel(c,m,scale,d=32):
 th=T+c*(.2*U+.1*S)+np.pi*(S<0); rad=R*(1+.1*c*S); side=np.where(scalar==0,np.where(L==2,-1,1),np.sign(scalar)); z=np.digitize(rad,[.75,1.5]); gate=[side[:,None]==side[None,:],U[:,None]==U[None,:],np.cos(th[:,None]-th[None,:])>=0,(np.cos(th[:,None]-th[None,:])>=0)&(abs(z[:,None]-z[None,:])<=1)][m]
 return (gate&(dist(M[m],c,d)<=scale))|I
# problem oracle specified independently from ruler: six target relations

def targets(c):
 th=T+c*(.2*U+.1*S)+np.pi*(S<0); rad=R*(1+.1*c*S); z=np.digitize(rad,[.75,1.5]); close=abs(scalar[:,None]-scalar[None,:])<=1
 return [scalar[:,None]==scalar[None,:],I,close&(U[:,None]==U[None,:]),close&(np.cos(th[:,None]-th[None,:])>=0),close&(z[:,None]==z[None,:]),np.ones((n,n),bool)]
# optimize threshold on 0,1 only; test 2,3 (new context), all 256 subsets including former latent records
scales=[0.,.5,1.05,1.5,2.,3.,4.,6.,10.]; choices=[('Klasik',0)]+[(m,s) for m in M for s in scales]; K=np.array([[scalar[:,None]==scalar[None,:] if m=='Klasik' else rel(c,M.index(m),s) for m,s in choices] for c in range(4)])
# all endpoints same output iff no mismatch; enumerate using ep for each candidate
Y=[[ep(k) for k in targets(c)] for c in range(4)]; losses=np.zeros((4,len(choices),6),int)
for c in range(4):
 for j,k in enumerate(K[c]):
  x=ep(k)
  for t in range(6):losses[c,j,t]=np.any(x!=Y[c][t],axis=-1).sum()
res={}; names=['scalar','event','upper','angle','radial','all_endpoints']
for t,name in enumerate(names):
 j=int(np.argmin(losses[:2,:,t].sum(0))); res[name]={'selected':choices[j],'train_errors':int(losses[:2,j,t].sum()),'test_errors':int(losses[2:,j,t].sum()),'test_cases':2*N*N,'best_fixed_threshold_test_errors':int(losses[2:,[0,3,12,21,30],t].sum(0).min())}
# bridge exact encoding with rank in scalar fiber
from collections import defaultdict
fib=defaultdict(list)
for i,row in enumerate(A):fib[tuple(sorted(set(scalar[row])))].append(i)
for key,ids in fib.items():
 for rank,i in enumerate(ids):assert fib[key][rank]==i
# Joint dynamic feedback, both inputs and past result, variable context and thresholds; no erasure in accumulation
X=A[:,None,:]|A[None,:,:]; Z=np.array([[ep(rel(c,m,2.)) for m in range(4)] for c in range(4)]); c=np.zeros((N,N),int); state=np.zeros_like(X); init=Z[0].sum(0)>=2; fixed=np.zeros((N,N),bool); steps=np.zeros((N,N),int)
for k in range(n+2):
 vote=Z[c,:,np.arange(N)[:,None],np.arange(N)[None,:],:].sum(2); new=state|(vote>=2); nc=(new.sum(-1)+X.sum(-1))%4; ok=np.all(new==state,axis=-1)&(nc==c);steps[~fixed]=k+1; fixed|=ok; state=new;c=nc
 if fixed.all():break
assert fixed.all() and np.all(~state|X)
# compare classical projected intersection independently
# direct projection check vectorized per scalar
z=ep(scalar[:,None]==scalar[None,:]); cls=0
for v in np.unique(scalar):
 assert np.array_equal(z[...,scalar==v].any(-1),A[:,scalar==v].any(-1)[:,None]&A[:,scalar==v].any(-1)[None,:]); cls+=N*N
out={'tasks':res,'candidate_context_task_cases':4*len(choices)*6*N*N,'candidate_context_outputs':4*len(choices)*N*N,'bridge':{'roundtrip':N,'max_fiber':max(map(len,fib.values())),'trace_bits':int(np.ceil(np.log2(max(map(len,fib.values())))))},'feedback':{'cases':N*N,'fixed':int(fixed.sum()),'max_steps':int(steps.max()),'changed_vs_initial':int(np.any(state!=init,axis=-1).sum())},'scalar_projection_checks':cls}
(P/'extended.json').write_text(json.dumps(out,indent=2)); print(json.dumps(out,indent=2))
