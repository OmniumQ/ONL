import numpy as np, itertools as it, json, math, sqlite3
from pathlib import Path
P=Path(__file__).parent
# Root is a reference, not a scalar. Every event is a path from this same root.
ROOT='Ω₀'; labels=['−2','−1','−0',ROOT,'+0','+1','+2']; scalar=[-2,-1,0,0,0,1,2]
# coordinate: source label, independent upper orientation, local orientation, radial region, angle
nodes=list(it.product(range(7),range(2),range(2),range(3),range(8))); N=len(nodes); idx={x:i for i,x in enumerate(nodes)}
lab=np.array([x[0] for x in nodes]); masks=np.arange(128); pop=np.array([int(a).bit_count() for a in masks]); bits=1<<lab
# nonempty latent source per object; visible event realization can be empty.
# active lift: same exact fiber template across models, two signs and all radial regions represented.
active=np.array([(a+2*u+3*s+r+t)%4==0 for a,u,s,r,t in nodes]); L=(masks[:,None]&bits)!=0; L &= active
latent=np.array([(a==3 and (u+s+r+t)%4==0) for a,u,s,r,t in nodes]); assert latent.any() and not L[0].any()
A,B=np.meshgrid(masks,masks,indexing='ij'); A=A.ravel();B=B.ravel(); sets=[{i for i in range(7) if a>>i&1} for a in masks]
models=['ONL','OMNL','OONL','ONNL+']; ops=['union','intersection','difference','xor','complement']
# Candidate transport: reversible coordinate shears; all models share all coordinates.
# Each step uses a coordinate unchanged by that step, so each step is invertible.
def perm(model,c,k,neutral=False):
 out=[]
 for a,u,s,r,t in nodes:
  if neutral:out.append(idx[a,u,s,r,t]);continue
  t=(t+ (1 if s else -1)*(1+c)+r+k)%8
  u ^= (t//4+c+k)%2
  s ^= (u+r+c)%2
  r=(r+u+s+k)%3
  # realized labels may move, but the single ontological root never changes.
  # adjacent swaps on the finite display line, no periodic wrap.
  phase=(c+k)%2
  if model=='OMNL':phase ^= u
  elif model=='OONL':phase ^= (t//2+s)%2
  elif model=='ONNL+':phase ^= (t//2+s+r)%2
  if a%2==phase and a<6:a+=1
  elif a%2!=phase and a>0:a-=1
  out.append(idx[a,u,s,r,t])
 assert len(set(out))==N
 return np.array(out)
def transport(x,p): return x[...,np.argsort(p)]
def project(x):
 return sum((np.any(x[...,lab==a],axis=-1).astype(np.uint8)<<a) for a in range(7))
assert np.array_equal(project(L),masks)
def classical(op,a,b):
 if op=='union':return a|b
 if op=='intersection':return a&b
 if op=='difference':return a&~b
 if op=='xor':return a^b
 return 127^a
# Exact reference independent of mask computation. Complement is relative to the common active fiber universe.
for a,b in zip(A,B):
 for op,z in zip(ops[:4],[sets[a]|sets[b],sets[a]&sets[b],sets[a]-sets[b],sets[a]^sets[b]]): assert classical(op,a,b)==sum(1<<i for i in z)
for a in masks:assert classical('complement',a,0)==sum(1<<i for i in set(range(7))-sets[a])
# Coupled source state: k of A depends on B and conversely, next condition depends on both realized inputs.
# Latent reservoir is explicitly activated in condition 2; it is not creation from mathematical nothing.
def tables(model,c,neutral=False):
 T=[]
 for k in range(3):
  p=perm(model,c,k,neutral); x=transport(L,p)
  if c==2 and not neutral:x=x|transport(latent,p)
  T.append(x)
 return np.array(T)
def evaluate(T,c,op,a,b):
 x=T[pop[b]%3,a];y=T[pop[a]%3,b]
 if op=='union':z=x|y
 elif op=='intersection':z=x&y
 elif op=='difference':z=x&~y
 elif op=='xor':z=x^y
 else:z=~x & np.broadcast_to(T[0,127],x.shape) # relative to transported active universe, k=0 for B=empty
 return project(z),z
out={}; all_signatures={}
for m in models:
 Ts=[tables(m,c) for c in range(3)]; Ns=[tables(m,c,True) for c in range(3)]; counts={o:{'total':0,'same':0,'different':0,'direction_sensitive':0,'source_cardinality_diff':0} for o in ops}; stats=dict(empty_intersections=0,empty_generated=0,both_empty_generated=0,commutativity_checks=0,feedback_changed=0,feedback_hidden_only=0,monotone_violations=0,equal_projection_distinct_state=0,membership_changed=0,zero_label_distinct=0,scalar_shadow_collisions=0,latent_nonempty=0); sig=[]; examples={}; inter=[]
 for c in range(3):
  T=Ts[c]; Q=Ns[c];
  # native zero labels, distinct fibers but same classical scalar shadow
  assert not np.any(L[4]&L[16]);stats['zero_label_distinct']+=1
  for op in ops:
   a,b=(A,B) if op!='complement' else (masks,np.zeros(128,dtype=int))
   v,z=evaluate(T,c,op,a,b); n,_=evaluate(Q,c,op,a,b); base=classical(op,a,b); assert np.array_equal(n,base)
   q=counts[op];q['total']+=len(v);q['same']+=int(np.sum(v==base));q['different']+=int(np.sum(v!=base));q['direction_sensitive']+=int(np.sum(v!=n));q['source_cardinality_diff']+=int(np.sum(z.sum(axis=-1)!=pop[v]));sig.append(v.tobytes())
   if op=='intersection':
    inter.append(v);stats['empty_intersections']+=int(np.sum(base==0));stats['empty_generated']+=int(np.sum((base==0)&(v!=0)));stats['both_empty_generated']+=int(v[0]!=0);assert np.array_equal(v,v.reshape(128,128).T.ravel());stats['commutativity_checks']+=len(v)
    stats['membership_changed']+=int(pop[v^base].sum());stats['latent_nonempty']+=len(v)
    if v[0]:examples['empty_activation']={'condition':c,'labels':[labels[i] for i in range(7) if v[0]>>i&1]}
    # compare next condition, driven by both inputs and output, retain internal event state
    nc=(c+pop[a]+pop[b]+pop[v])%3;vv=np.empty_like(v); zz=np.empty_like(z)
    for j in range(3):
     w=nc==j;vv[w],zz[w]=evaluate(Ts[j],j,op,a[w],b[w])
    hidden=np.any(z!=zz,axis=-1);stats['feedback_changed']+=int(np.sum(v!=vv));stats['feedback_hidden_only']+=int(np.sum((v==vv)&hidden));stats['equal_projection_distinct_state']+=int(np.sum((v==vv)&hidden))
    for k in range(7):
     aa=a|1<<k;v2=v[aa*128+b];stats['monotone_violations']+=int(np.sum((aa!=a)&((v&v2)!=v)))
    # scalar projection collapses three distinct central labels
    shadow=np.array([sum(1<<j for j in {scalar[i]+2 for i in range(7) if w>>i&1}) for w in range(128)])
    stats['scalar_shadow_collisions']+=int(np.sum((v!=base)&(shadow[v]==shadow[base])))
 out[m]={'operations':counts,'stats':stats,'examples':examples};all_signatures[m]=np.concatenate([np.frombuffer(x,dtype=np.uint8) for x in sig]);print(m,counts,stats,flush=True)
# NULL: explicit candidate support, not identification with 0 or Ω. Empty support contradictory, not SQL null.
null={'TRUE':0,'FALSE':0,'UNKNOWN':0,'inconsistent':0}
for a in range(32):
 S={i-2 for i in range(5) if a>>i&1};k='inconsistent' if not S else 'TRUE' if S=={0} else 'FALSE' if 0 not in S else 'UNKNOWN';null[k]+=1
assert sqlite3.connect(':memory:').execute('select NULL=0,NULL=NULL,NULL IS NULL,0 IS NULL').fetchone()==(None,None,1,0)
# continuous all-angle and infinite-dimensional realization of source directional geometry
# X(theta)=(2^-j/2 cos(j theta),2^-j/2 sin(j theta)); K(delta)=(2cos(delta)-1)/(5-4cos(delta))? geometric series r=.5 -> (2cos-1)/(5-4cos).
# actual formula Re(z/(2-z))=(2cos-1)/(5-4cos).
# continuous radial extension r/(1+r) bounded for all r>=0, signed independent orientation.
th=np.linspace(0,2*np.pi,4097); exact=(2*np.cos(th)-1)/(5-4*np.cos(th)); convergence=[]
for d in [1,2,3,4,5,8,16,32]:
 j=np.arange(1,d+1);approx=np.cos(th[:,None]*j)@2.**(-j);err=float(np.max(np.abs(exact-approx)));bound=2.**(-d);assert err<=bound+1e-12;convergence.append({'d':d,'kernel_error':err,'kernel_bound':bound,'vector_tail_norm':2.**(-d/2)})
# all directions in real separable Hilbert space represented by arbitrary square-summable coefficients, not just angular curve.
# metric PSD and distance for independent axes under rank-one perturbation; actual finite geometry tests.
geom=[]
for d in [1,2,3,4,5,8,16,32]:
 v=np.arange(1,d+1,dtype=float);v/=np.linalg.norm(v);G=np.eye(d)+np.outer(v,v);e=np.linalg.eigvalsh(G);assert e.min()>=1-1e-12 and e.max()<=2+1e-12;geom.append({'dimension':d,'min_eigenvalue':float(e.min()),'max_eigenvalue':float(e.max())})
# finite-prefix shadows of eventually-zero binary sequences and all binary sequences coincide.
prefix_checks=sum(2**d for d in range(1,13)); assert all(len({tuple((n>>i)&1 for i in range(d)) for n in range(2**d)})==2**d for d in range(1,13))
pairwise={f'{a} vs {b}':int(np.sum(all_signatures[a]!=all_signatures[b])) for a,b in it.combinations(models,2)}
result=dict(root=ROOT,labels=labels,event_nodes=N,latent_nodes=int(latent.sum()),active_nodes=int(active.sum()),models=out,pairwise=pairwise,independent_label_classical_checks=4*128**2+128,null=null,geometry=geom,continuous_kernel=convergence,prefix_checks=prefix_checks,limitations='Candidate reversible finite transport and explicit reservoir, not uniquely derived from ontology. Continuous Hilbert kernel is analytic companion, not fully coupled to finite set engine; no universal infinite-dimensional set convergence. Classical label operations are independent; scalar projection is noninjective.')
(P/'results.json').write_text(json.dumps(result,ensure_ascii=False,indent=2))
