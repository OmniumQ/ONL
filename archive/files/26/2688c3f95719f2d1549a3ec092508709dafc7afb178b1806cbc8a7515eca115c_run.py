import numpy as np, itertools as it, json, math
from pathlib import Path
P=Path(__file__).parent
# Reuse geometry definition only, without executing historical experiment.
from geometry import *
# Source propositions are pairs of evidence subsets of source events, not scalar truth values.
# 3 selectable source events, independent positive/negative evidence; 64 possible propositions.
ix=[1,3,5]; states=np.zeros((64,2,8),bool)
for n in range(64):
 for s in range(2):
  for j,k in enumerate(ix): states[n,s,k]=bool(n&(1<<(s*3+j)))
def neg(a):return a[...,::-1,:]
def AND(a,b):return np.stack((a[...,0,:]&b[...,0,:],a[...,1,:]|b[...,1,:]),axis=-2)
def OR(a,b):return np.stack((a[...,0,:]|b[...,0,:],a[...,1,:]&b[...,1,:]),axis=-2)
def IMP(a,b):return OR(neg(a),b)
def XOR(a,b):return OR(AND(a,neg(b)),AND(neg(a),b))
def EQ(a,b):return AND(IMP(a,b),IMP(b,a))
ops={'AND':AND,'OR':OR,'XOR':XOR,'IMP':IMP,'EQ':EQ}
def eq(a,b):return np.all(a==b,axis=(-2,-1))
def count(x):return int(np.sum(x))
def project(a):return np.stack((a[...,0,:].any(-1),a[...,1,:].any(-1)),axis=-1)
def sameproj(a,b):return np.all(project(a)==project(b),axis=-1)
def transport(a,adj):return np.any(a[...,None,:]&adj,axis=-1)
def entail(a,b):return np.all(~a[...,0,:]|b[...,0,:],axis=-1)
def full(a):return a[...,0,:].all(-1)
res={}; matrices={}; witnesses={}
for m in M:
 r={}; out=[]; xs=[]; adjs=[]
 for c in range(3):
  adj=dist(m,c,64)<=1.05; adjs.append(adj); x=transport(states,adj);xs.append(x);a=x[:,None];b=x[None,:]; origA=states[:,None];origB=states[None,:]; z=AND(a,b);out.append(z)
  def add(k,v):r[k]=r.get(k,0)+int(v)
  add('propositions',len(x));add('distinct_states',len(np.unique(x.reshape(64,-1),axis=0)));add('not_involution',count(eq(neg(neg(x)),x)))
  for name,f in ops.items():
   y=f(a,b);add(name+'_cases',4096);add(name+'_geometry_changes',count(~eq(y,f(origA,origB))));add(name+'_transport_noncommute',count(~eq(y,transport(f(origA,origB),adj))))
  add('de_morgan',count(eq(neg(z),OR(neg(a),neg(b)))));add('commutative',count(eq(z,AND(b,a))));add('same_projection_distinct',count(sameproj(a,b)&~eq(a,b)))
  # Quantifiers over 2 individuals are AND/OR, test duality and witness semantics.
  add('quantifier_duality',count(eq(neg(AND(a,b)),OR(neg(a),neg(b)))))
  add('modus_ponens_counter',count(a[...,0,:]&IMP(a,b)[...,0,:]&~b[...,0,:]))
  # Local 4-valued pointwise designated positive evidence: paraconsistent counterexample
  add('explosion_counter',count(a[...,0,:]&a[...,1,:]&~b[...,0,:]))
  add('excluded_middle_not_full',count(~full(OR(x,neg(x)))))
  add('null_propositions',count(~x.any(axis=(1,2))));add('both_evidence_slots',count(x[:,0]&x[:,1]));add('neither_slots',count(~(x[:,0]|x[:,1])))
  # circuit: half adder in evidence algebra; compare NAND synthesis, not guaranteed for XOR expression?
  nand=lambda p,q:neg(AND(p,q)); n=nand(a,b); sx=nand(nand(a,n),nand(b,n)); add('nand_xor_diff',count(~eq(sx,XOR(a,b))));add('nand_and_matches',count(eq(neg(n),z)))
  # distributivity & associativity complete triples over 64 propositions
  aa=x[:,None,None];bb=x[None,:,None];cc=x[None,None,:]
  add('assoc',count(eq(AND(AND(aa,bb),cc),AND(aa,AND(bb,cc)))));add('distribution',count(eq(AND(aa,OR(bb,cc)),OR(AND(aa,bb),AND(aa,cc)))))
  # R5 geometric endpoint operation, distinct from logical conjunction
  def endpoint(p,q):return (p&transport(q,adj))|(q&transport(p,adj))
  ep=endpoint(origA[...,0,:],origB[...,0,:]);add('endpoint_vs_and',count(np.any(ep!=z[...,0,:],axis=-1)))
  # geometric tail certified for infinite harmonic extension
  d16=dist(m,c,16); bound=.5*weights[m][2]*2*max(R*(1+.1*c*S))*2**(-8);cert=abs(d16-1.05)>bound;assert np.all((d16<=1.05)[cert]==adj[cert]);add('certified_edges',count(cert))
 Q=np.array(out);matrices[m]=Q
 # shared condition from inputs and result; same rule across models. Detect actual cycle lengths.
 ncs=np.array([(c+states.sum((1,2))[:,None]+states.sum((1,2))[None,:]+Q[c].sum((2,3)))%3 for c in range(3)])
 ai,bi=np.indices((64,64));cur=np.broadcast_to(np.arange(3)[:,None,None],(3,64,64)).copy(); nxt=ncs[cur,ai,bi];nq=Q[nxt,ai,bi];r['feedback_changed']=count(~eq(Q,nq));r['feedback_hidden']=count(~eq(Q,nq)&sameproj(Q,nq));r['feedback_cases']=12288
 # dynamic circuit output vs fixed AND; 3-state controller finite cycles
 seen=[cur.copy()]; periods=np.zeros_like(cur)
 for step in range(1,5):
  cur=ncs[cur,ai,bi];seen.append(cur.copy())
  for prior in range(step):
   hit=(periods==0)&(cur==seen[prior]);periods[hit]=step-prior
 r['cycles']={str(k):count(periods==k) for k in (1,2,3)}; assert periods.all()
 res[m]=r
# Independent classical truth tables on all 256 event subsets complementary evidence.
cl=np.array([[(i>>j)&1 for j in range(8)] for i in range(256)],bool);a=np.stack((cl,~cl),axis=1)[:,None];b=np.stack((cl,~cl),axis=1)[None,:];ca=cl[:,None];cb=cl[None,:];ref={'AND':ca&cb,'OR':ca|cb,'XOR':ca^cb,'IMP':~ca|cb,'EQ':ca==cb};checks=0
for k,f in ops.items():
 y=f(a,b);assert np.array_equal(y[...,0,:],ref[k]) and np.array_equal(y[...,1,:],~ref[k]);checks+=256**2
assert np.array_equal(neg(a)[...,0,:],~ca);checks+=256
# QEC-inspired exact reversible parity extraction and single bit error correction (classical reference, not QPU)
errchecks=0; doublefails=0
for v in (0,1):
 for flips in it.product((0,1),repeat=3):
  w=np.array(flips)^v; syndrome=(int(w[0]^w[1]),int(w[1]^w[2])); recovered=int(w.sum()>=2)
  if sum(flips)<=1:assert recovered==v;errchecks+=1
  elif sum(flips)==2:doublefails+=int(recovered!=v)
# Pauli archive identities, actual matrix calculation
X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1,-1]);xx,yy,zz=[np.kron(i,i) for i in (X,Y,Z)];pauli=max(np.linalg.norm(a@b+c) for a,b,c in [(xx,yy,zz),(yy,zz,xx),(zz,xx,yy)])
# Continuous source state: coupled Hilbert dynamics R5 contraction, different source drive pairs.
conv={}
for d in (8,16,32,64):
 j=np.arange(1,d+1);f=2.**(-j/2)*np.cos(j*.7);g=2.**(-j/2)*np.sin(j*1.2);x=np.zeros(d);y=x.copy()
 for _ in range(100):x,y=np.tanh(.45*x+.25*y+.2*f),np.tanh(.25*x+.45*y+.2*g)
 conv[d]={'residual':float(np.linalg.norm(np.r_[np.tanh(.45*x+.25*y+.2*f)-x,np.tanh(.25*x+.45*y+.2*g)-y])),'tail_bound':float(.2*math.sqrt(2)*2**(-d/2)/.3)}
pairs={a+' / '+b:count(~eq(matrices[a],matrices[b])) for a,b in it.combinations(M,2)}
result={'models':res,'classical_checks':checks,'single_error_checks':errchecks,'double_error_failures':doublefails,'pauli_residual':pauli,'contraction':conv,'pairs':pairs,'scope':'finite evidence-set model (Belnap/Dunn style); geometric transport and feedback are candidate rules; not independent axiomatic consistency or physical QEC'}
(P/'results.json').write_text(json.dumps(result,indent=2,ensure_ascii=False));print(json.dumps(result,indent=2))
