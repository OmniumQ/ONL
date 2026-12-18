import numpy as np, json, itertools as it, hashlib
from pathlib import Path
from geometry import E,L,U,S,R,T,base,dist,M
P=Path(__file__).parent;n=len(E);N=2**n; A=((np.arange(N)[:,None]>>np.arange(n))&1).astype(bool); I=np.eye(n,dtype=bool); scalar=base[L]
models=('Klasik',)+M
# Full source events preserved; relation witnesses distinguish direction organizations.
def rel(c,m,h):
 if m=='Klasik':return scalar[:,None]==scalar[None,:]
 th=T+c*(.2*U+.1*S)+np.pi*(S<0);rad=R*(1+.1*c*S);side=np.where(scalar==0,np.where(L==2,-1,1),np.sign(scalar)); z=np.digitize(rad,[.75,1.5]);k=M.index(m)
 gates=[side[:,None]==side[None,:],U[:,None]==U[None,:],np.cos(th[:,None]-th[None,:])>=0,(np.cos(th[:,None]-th[None,:])>=0)&(abs(z[:,None]-z[None,:])<=1)]
 return (gates[k]&(dist(m,c)<=h))|I
def targets(c):
 th=T+c*(.2*U+.1*S)+np.pi*(S<0);rad=R*(1+.1*c*S);z=np.digitize(rad,[.75,1.5]);close=abs(scalar[:,None]-scalar[None,:])<=1
 return [scalar[:,None]==scalar[None,:],I,close&(U[:,None]==U[None,:]),close&(np.cos(th[:,None]-th[None,:])>=0),close&(z[:,None]==z[None,:]),np.ones((n,n),bool)]
def lift(k):return (A.astype(int)@k.T.astype(int))>0
# two independent evidence sets; 256 propositions with independently varied 4 positive and 4 negative event bits, plus their swaps
S0=np.stack((A & (np.arange(n)%2==0),A & (np.arange(n)%2==1)),axis=1); S0=np.concatenate([S0,S0[:,::-1,:]],axis=0); S0=np.unique(S0,axis=0); Np=len(S0)
def transport(k):return (S0.astype(int)@k.T.astype(int))>0
def ops(x):
 p,q=x[:,None,0,:],x[:,None,1,:];r,s=x[None,:,0,:],x[None,:,1,:]
 return np.stack(np.broadcast_arrays(p&r,q|s),axis=-2),np.stack(np.broadcast_arrays(p|r,q&s),axis=-2),np.stack(np.broadcast_arrays(~p|r,~q&s),axis=-2)
def order(x):return np.all((~x[:,None,0,:]|x[None,:,0,:])&(~x[None,:,1,:]|x[:,None,1,:]),axis=-1)
# selection on relation matrices, not task test outcomes; exhaustive source proposition pairs on held-out contexts
scales=[0.,.5,1.05,1.5,2.,3.,4.,6.,10.]; choices=[('Klasik',0)]+[(m,h) for m in M for h in scales]; names=['scalar','event','upper','angle','radial','all']; ks=[[rel(c,*mh) for mh in choices] for c in range(4)]
results={}; selected=[]
for i,name in enumerate(names):
 losses=[sum(np.count_nonzero(ks[c][j]!=targets(c)[i]) for c in [0,1]) for j in range(len(choices))];j=int(np.argmin(losses));selected.append(j); counts=[0,0,0]; exact=[0,0,0];
 for c in [2,3]:
  y=ops(transport(targets(c)[i]));x=ops(transport(ks[c][j]));
  for l in range(3):counts[l]+=int(np.any(x[l]!=y[l],axis=(-1,-2)).sum())
  # explicit oracle relation composition, not learned solution
  t=targets(c)[i]; k=ks[c][j]; correction=(k|t)&t; z=ops(transport(correction));
  for l in range(3):exact[l]+=int(np.any(z[l]!=y[l],axis=(-1,-2)).sum())
 results[name]={'selected':choices[j],'pair_cases_per_op':2*Np*Np,'errors_AND_OR_IMP':counts,'oracle_reconstruction_errors':exact,'train_edge_errors':losses[j]}
# relation union preserves existential lift; intersection generally fails. test all model pairs and contexts
union_checks=intersection_differences=0; witness=None; context={}; bridges={}
for m in models:
 xs=[transport(rel(c,m,2.)) for c in range(4)]; orders=[order(x) for x in xs]; context[m]=sum(int((orders[c]&~orders[c+1]).sum()) for c in range(3)); maxfiber=0;roundtrip=0
 for x in xs:
  fibers={}
  for i,row in enumerate(x):fibers.setdefault(row.tobytes(),[]).append(i)
  maxfiber=max(maxfiber,max(map(len,fibers.values())))
  for ids in fibers.values():
   for rank,i in enumerate(ids):assert ids[rank]==i;roundtrip+=1
 bridges[m]={'max_fiber':maxfiber,'bits':(maxfiber-1).bit_length(),'roundtrip':roundtrip}
for c in range(4):
 for m,k in it.combinations(models,2):
  a,b=rel(c,m,2.),rel(c,k,2.);u,v=lift(a),lift(b); assert np.array_equal(u|v,lift(a|b));union_checks+=N
  bad=np.any((u&v)!=lift(a&b),axis=1);intersection_differences+=int(bad.sum())
  if witness is None and bad.any():
   i=int(np.flatnonzero(bad)[0]);witness={'context':c,'models':[m,k],'input_events':np.flatnonzero(A[i]).tolist(),'separate_witnesses':np.flatnonzero((u&v)[i]).tolist(),'shared_witnesses':np.flatnonzero(lift(a&b)[i]).tolist()}
# actual joint monotone evidence feedback: source information grows in both coordinates; not truth order
Z=S0.copy();init=Z.copy(); steps=0
for _ in range(2*n+1):
 c=(Z.sum(axis=(1,2))%4); votes=np.zeros_like(Z,dtype=int)
 for m in M:
  for h in range(4):
   mask=c==h; votes[mask]+=(Z[mask].astype(int)@rel(h,m,2.).T.astype(int))>0
 new=Z|(votes>=2);steps+=1
 if np.array_equal(new,Z):break
 Z=new
else:raise AssertionError('not fixed')
assert np.all(~init|Z)
# pointwise residual and Boolean embedding, all 64 triples of local states
V=list(it.product([0,1],repeat=2)); meet=lambda a,b:(a[0]&b[0],a[1]|b[1]);imp=lambda a,b:(1-a[0]|b[0],(1-a[1])&b[1]);le=lambda a,b:a[0]<=b[0] and b[1]<=a[1]
for a,b,c in it.product(V,repeat=3):assert le(meet(a,b),c)==le(b,imp(a,c))
for p,q in it.product([0,1],repeat=2):assert imp((p,1-p),(q,1-q))==(int(not p or q),int(p and not q))
out={'propositions':Np,'tasks':results,'union_checks':union_checks,'intersection_differences':intersection_differences,'witness':witness,'context_inference_loss':context,'bridges':bridges,'feedback':{'cases':Np,'changed':int(np.any(Z!=init,axis=(1,2)).sum()),'iterations_including_fixed_check':steps,'fixed':Np},'residuation_checks':64,'classical_imp_checks':4}
(P/'results.json').write_text(json.dumps(out,indent=2,default=int));print(json.dumps(out,indent=2,default=int))
