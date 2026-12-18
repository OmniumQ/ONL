import numpy as np,itertools as it,json
from pathlib import Path
from geometry import E,L,U,S,R,T,base,dist,M
P=Path(__file__).parent;n=len(E); I=np.eye(n,dtype=bool); scalar=base[L]; A=((np.arange(2**n)[:,None]>>np.arange(n))&1).astype(bool)
# all source fields retained; orientation chart is selected independently of truth polarity.
def relations(c):
 th=T+c*(.2*U+.1*S)+np.pi*(S<0); r=R*(1+.1*c*S); side=np.where(scalar==0,np.where(L==2,-1,1),np.sign(scalar)); d=th[:,None]-th[None,:]; z=np.digitize(r,[.75,1.5]); close=abs(scalar[:,None]-scalar[None,:])<=1
 angle=np.cos(d)>=0; radial=z[:,None]==z[None,:]; upper=U[:,None]==U[None,:]; axial=side[:,None]==side[None,:]
 return [scalar[:,None]==scalar[None,:],close&axial,close&upper,close&angle,close&angle&radial], [close&angle,close&radial,close&angle&radial],th,r
# Direct relational semantics, not a fitted predictor. Radial-only query uses radial component, not angular gate.
def lift(a,k):return (a.astype(int)@k.T.astype(int))>0
def right(b,k):return ~lift(~b,k.T)
def ops(x):
 p,q=x[:,None,0,:],x[:,None,1,:];r,s=x[None,:,0,:],x[None,:,1,:]
 return [(p&r,q|s),(p|r,q&s),(~p|r,~q&s)]
S0=np.unique(np.concatenate([np.stack((A&(np.arange(n)%2==0),A&(np.arange(n)%2==1)),1),np.stack((A&(np.arange(n)%2==1),A&(np.arange(n)%2==0)),1)]),axis=0)
models=['Klasik',*M]; counts={m:dict(edges=0,adjunction=0,union=0,meet_fail=0) for m in models}; diff=np.zeros((5,5),int); task={k:{'edge_checks':0,'edge_errors':0,'logic_checks':0,'logic_errors':0} for k in ['angle','radial','joint']}; witness=None; uncert=0; certified=0
for c in range(8):
 ks,ts,th,r=relations(c)
 for i,k in enumerate(ks):
  m=models[i]; x=lift(A,k); g=right(A,k); lhs=np.all(~x[:,None,:]|A[None,:,:],axis=-1);rhs=np.all(~A[:,None,:]|g[None,:,:],axis=-1);assert np.array_equal(lhs,rhs);counts[m]['adjunction']+=lhs.size
  assert np.array_equal(lift(A[:,None,:]|A[None,:,:],k),x[:,None,:]|x[None,:,:]);counts[m]['union']+=len(A)**2
  bad=np.any(lift(A[:,None,:]&A[None,:,:],k)!=(x[:,None,:]&x[None,:,:]),axis=-1);counts[m]['meet_fail']+=int(bad.sum());counts[m]['edges']+=int(k.sum())
  for j,l in enumerate(ks):diff[i,j]+=int(np.any(x!=lift(A,l),axis=-1).sum())
 # independent angular reference uses oriented shortest circular distance; radial reference uses explicit intervals
 close=abs(scalar[:,None]-scalar[None,:])<=1; delta=np.abs((th[:,None]-th[None,:]+np.pi)%(2*np.pi)-np.pi); ar=close&(delta<=np.pi/2); bands=np.array([0 if v<.75 else 1 if v<1.5 else 2 for v in r]); rr=close&(bands[:,None]==bands[None,:]); refs=[ar,rr,ar&rr]
 for name,k,ref in zip(task,ts,refs):
  z=task[name];z['edge_checks']+=n*n;z['edge_errors']+=int((k!=ref).sum());x=ops(lift(S0,k));y=ops(lift(S0,ref));z['logic_checks']+=3*len(S0)**2;z['logic_errors']+=sum(int(np.any((a!=b)|(d!=e),axis=-1).sum()) for (a,d),(b,e) in zip(x,y))
 # harmonic kernel exact value vs certified tail, for distance-independent angular kernel threshold zero
 delta=th[:,None]-th[None,:]; exact=(2*np.cos(delta)-1)/(5-4*np.cos(delta)); approx=sum(2.**(-j)*np.cos(j*delta) for j in range(1,17)); assert np.max(abs(exact-approx))<=2**-16+1e-14; safe=abs(approx)>2**-16; assert np.all((approx[safe]>0)==(exact[safe]>0));certified+=int(safe.sum());uncert+=int((~safe).sum())
# universal composition law for all relations on two events and all subsets
 B=np.array(list(it.product([False,True],repeat=2))); rels=np.array(list(it.product([False,True],repeat=4))).reshape(-1,2,2); comp=0
for k,j in it.product(rels,repeat=2):
 kj=(j.astype(int)@k.astype(int))>0;assert np.array_equal(lift(lift(B,k),j),lift(B,kj));comp+=len(B)
# angle counterexample 0,60,120 deg; radial closeness counterexample 0,1,2
out={'models':counts,'pairwise_transport_differences':diff.tolist(),'tasks':task,'propositions':len(S0),'contexts':8,'harmonic_certified':certified,'harmonic_uncertain':uncert,'composition_checks':comp}
(P/'results.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2))
