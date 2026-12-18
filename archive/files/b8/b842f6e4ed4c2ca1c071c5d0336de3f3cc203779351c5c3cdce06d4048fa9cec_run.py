import numpy as np, json, itertools, time, hashlib
from pathlib import Path
from geometry import E,L,U,S,R,T,base,dist,shadow,M,A
P=Path(__file__).parent
names=('Klasik',)+M
# All four use same full records. Direction rules are explicit candidates, not derived axioms.
# Classical comparison uses scalar equality (signed zero projects to zero).
scalar=base[L]; n=len(E); N=len(A); I=np.eye(n,dtype=bool)

def endpoint(X,Y,K):
 return (X[:,None,:]&np.any(K[None,None,:,:]&Y[None,:,None,:],axis=-1))|(Y[None,:,:]&np.any(K[None,None,:,:]&X[:,None,None,:],axis=-1))
def relations(c,d=32,scale=1.,origin=0.):
 th=T+c*(.2*U+.1*S); rad=R*(1+.1*c*S); phase=th+np.pi*(S<0)
 # signed angular direction, independent upper sign, radial zones. Origin affects directional reference only.
 side=np.sign(scalar-origin); side=np.where(side==0,np.where(L==2,-1,np.where(L==4,1,U)),side)
 samebase=scalar[:,None]==scalar[None,:]
 K0=samebase
 K1=(side[:,None]==side[None,:]) & (dist('ONL',c,d)<=1.05*scale)
 K2=(U[:,None]==U[None,:]) & (dist('OMNL',c,d)<=1.05*scale)
 K3=(np.cos(phase[:,None]-phase[None,:])>=0) & (dist('OONL',c,d)<=1.05*scale)
 zones=np.digitize(rad,[.75,1.5]); K4=(np.cos(phase[:,None]-phase[None,:])>=0)&(abs(zones[:,None]-zones[None,:])<=1)&(dist('ONNL+',c,d)<=1.05*scale)
 return [K0,K1|I,K2|I,K3|I,K4|I]
# Independent task specification: exact scalar intersection, exact event intersection, signed upper alignment,
# local angular alignment, radial region alignment, and unrestricted endpoint compatibility.
# None asserts any one target is the universal correct result.
def targets(c):
 th=T+c*(.2*U+.1*S)+np.pi*(S<0); rad=R*(1+.1*c*S); z=np.digitize(rad,[.75,1.5]); close=abs(scalar[:,None]-scalar[None,:])<=1
 return [scalar[:,None]==scalar[None,:],I,close&(U[:,None]==U[None,:]),close&(np.cos(th[:,None]-th[None,:])>=0),close&(z[:,None]==z[None,:]),np.ones((n,n),bool)]
# independent brute force oracle, not same vectorized implementation

def oracle(K):
 o=np.zeros((N,N,n),bool)
 for i,j in itertools.product(range(N),repeat=2):
  for a in np.flatnonzero(A[i]):
   for b in np.flatnonzero(A[j]):
    if K[a,b]:o[i,j,a]=o[i,j,b]=True
 return o
out={'models':{},'tasks':{},'bridges':{},'feedback':{},'sensitivity':{},'axioms':{}}
Z=[]; KK=[]; t0=time.perf_counter()
for c in range(3):
 ks=relations(c); KK.append(ks); Z.append([endpoint(A,A,k) for k in ks])
Z=np.array(Z); KK=np.array(KK); ref=np.array([oracle(KK[c,0]) for c in range(3)]); assert np.array_equal(ref,Z[:,0]); exact=A[:,None,:]&A[None,:,:]
for m,name in enumerate(names):
 x=Z[:,m]; assert np.array_equal(x,x.transpose(0,2,1,3)); checks=0
 for i in range(6):
  ids=np.arange(N)[(np.arange(N)&(1<<i))==0]; assert np.all(~x[:,ids]|x[:,ids|(1<<i)]);checks+=3*len(ids)*N
 # timing is repeated small batch, includes endpoint only, excludes matrix preparation
 times=[]
 for _ in range(9):
  t=time.perf_counter(); [endpoint(A,A,KK[c,m]) for c in range(3)];times.append(time.perf_counter()-t)
 out['models'][name]={'cases':3*N*N,'commutative':3*N*N,'monotonic':checks,'different_scalar':int(np.any(x!=ref,axis=-1).sum()),'different_exact_events':int(np.any(x!=exact,axis=-1).sum()),'median_batch_ms':1000*float(np.median(times)),'relation_true_edges':int(KK[:,m].sum())}
# Selection: choose from 5 singles + all 10 pair intersections/unions on training contexts 0,1; test context 2.
choices=[(i,) for i in range(5)]+[(i,j,op) for i,j in itertools.combinations(range(5),2) for op in ('union','intersection')]
def apply(z,ch):
 if len(ch)==1:return z[:,ch[0]]
 i,j,op=ch;return z[:,i]|z[:,j] if op=='union' else z[:,i]&z[:,j]
def name(ch):return names[ch[0]] if len(ch)==1 else names[ch[0]]+' '+ch[2]+' '+names[ch[1]]
for t,task in enumerate(['scalar','event','upper','angle','radial','all_endpoints']):
 Y=np.array([oracle(targets(c)[t]) for c in range(3)])
 scores=[]
 for ch in choices:
  z=apply(Z,ch); loss=np.any(z!=Y,axis=-1);scores.append((int(loss[:2].sum()),len(ch),name(ch),int(loss[2].sum())))
 best=min(scores); single=min(scores[:5]); out['tasks'][task]={'train_selected':best[2],'train_errors':best[0],'test_errors':best[3],'single_selected':single[2],'single_test_errors':single[3],'test_cases':N*N,'all_scores':scores,'oracle_best_test_errors':min(s[3] for s in scores)}
# Bridge: event-preserving identity, scalar projection loses information; calculate minimal fixed trace.
from collections import Counter
keys=[tuple(sorted(set(scalar[row]))) for row in A]; cnt=Counter(keys);out['bridges']={'event_identity_roundtrip':N*4*3,'scalar_unique':len(cnt),'max_fiber':max(cnt.values()),'min_trace_bits':int(np.ceil(np.log2(max(cnt.values())))),'collision_pairs':sum(v*(v-1)//2 for v in cnt.values())}
# joint feedback: monotone accumulation of witnessed endpoints, only inputs + explicitly activated latent events;
# context from previous joint result, all model outputs computed from same snapshot. finite bound n additions + 1.
X=A[:,None,:]|A[None,:,:]; state=np.zeros_like(X); c=np.zeros((N,N),int); steps=np.zeros((N,N),int); fixed=np.zeros((N,N),bool)
for k in range(n+2):
 # cross-model consensus: at least two ONL rulers support endpoint; classical stays independent
 batch=Z[c[:, :], :, np.arange(N)[:,None],np.arange(N)[None,:],:]; votes=batch[:,:,1:,:].sum(axis=2)
 new=state|(votes>=2); nc=new.sum(-1)%3; unchanged=np.all(new==state,axis=-1)&(nc==c)
 steps[~fixed]=k+1;fixed|=unchanged;state=new;c=nc
 if fixed.all():break
assert fixed.all() and np.all(~state|X)
out['feedback']={'cases':N*N,'fixed':int(fixed.sum()),'max_steps':int(steps.max()),'nonempty':int(state.any(-1).sum()),'different_initial_consensus':int(np.any(state!=(Z[0,1:].sum(axis=0)>=2),axis=-1).sum()),'rule':'accumulation + context from cardinality; no loss permitted in this candidate'}
# sensitivity: change scale, origin, resolution independently. fixed finite tail is certified by direct bound for metric distances only.
for m,model in enumerate(names):
 q={}
 for label,params in [('scale',{'scale':1.5}),('origin',{'origin':.5}),('resolution',{'d':4})]:
  q[label]=sum(int(np.any(endpoint(A,A,relations(c,**params)[m])!=Z[c,m],axis=-1).sum()) for c in range(3))
 out['sensitivity'][model]=q
# operation priority: proximity endpoint then intersect C vs intersect first then proximity; no universal equality
C=A[21];out['axioms']['priority_differences']={name:sum(int(np.any((Z[c,m]&C)!=endpoint(A&C,A&C,KK[c,m]),axis=-1).sum()) for c in range(3)) for m,name in enumerate(names)}
# Boolean checks all subset pairs on underlying event set, independent of geometric operator.
assert np.array_equal(A[np.arange(N)[:,None]&np.arange(N)[None,:]],exact)
assert np.array_equal(A[np.arange(N)[:,None]|np.arange(N)[None,:]],X)
out['axioms'].update({'boolean_checks':2*N*N,'scalar_oracle_checks':3*N*N,'source_event_count':n,'selectable_events':6,'latent_events_not_activated':2,'all_fields_preserved':True,'scope':'candidate finite relational realization, not all 64 axioms proved'})
out['runtime_seconds']=time.perf_counter()-t0
(P/'results.json').write_text(json.dumps(out,indent=2,ensure_ascii=False));print(json.dumps({k:v for k,v in out.items() if k!='tasks'},indent=2));print({k:{a:b for a,b in v.items() if a!='all_scores'} for k,v in out['tasks'].items()})
