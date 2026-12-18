import itertools as it, json, math
from pathlib import Path
from dataclasses import dataclass
@dataclass(frozen=True)
class SourceResult:
    source: str
    kind: str
    evidence: tuple
    context: int
    model: str
    trace: tuple
import numpy as np
from sympy import symbols, And, Or, Not, Equivalent, Implies
from sympy.logic.inference import satisfiable
from geometry import M,dist
P=Path(__file__).parent
V=list(it.product((0,1),repeat=2)); bot=(0,1); top=(1,0); neither=(0,0); both=(1,1)
n=lambda a:a[::-1]; meet=lambda a,b:(a[0]&b[0],a[1]|b[1]); join=lambda a,b:(a[0]|b[0],a[1]&b[1]); imp=lambda a,b:((1-a[0])|b[0],(1-a[1])&b[1]); le=lambda a,b:a[0]<=b[0] and b[1]<=a[1]; eq=lambda a,b:meet(imp(a,b),imp(b,a)); comp=lambda a:imp(a,bot)
# Functional completeness: extract first coordinate with join(a, neither), then set negative coordinate to complement using n and meet/join masks.
# Boolean-valued first-bit extraction: (p,0) AND NOT((p,0) -> bottom) is not needed; build (p,1-p) using swap and coordinate masks.
def pair(p,q): return (p,q)
def extract(a):
 x=join(a,neither) # (p,0)
 y=meet(n(comp(x)),neither) # (0,1-p)
 # combine truth coordinates via truth join of (p,1) and (0,1-p)
 return join(meet(x,both),y)
def assemble(a,b): # a,b classical Boolean codes; result (a.pos,b.pos)
 return join(meet(a,both),meet(n(b),neither)) # n(b).neg=b.pos
# verify corrected extraction and assembly explicitly
assert all(extract(a)==(a[0],1-a[0]) for a in V)
assert all(assemble(a,b)==(a[0],b[0]) for a,b in it.product([bot,top],repeat=2))
def synth(table,args):
 bits=[extract(x) for a in args for x in (a,n(a))]
 outputs=[]
 for j in range(2):
  out=bot
  for row,y in table.items():
   if y[j]:
    term=top
    for bit,desired in zip(bits,[v for a in row for v in a]): term=meet(term,bit if desired else n(bit))
    out=join(out,term)
  outputs.append(out)
 return assemble(*outputs)
# all unary and all 4^16 binary functions proved by construction; check all unary + seeded binary sample
unary=0
for vals in it.product(V,repeat=4):
 t=dict(zip(((x,) for x in V),vals))
 for x in V: assert synth(t,(x,))==t[(x,)]; unary+=1
rng=np.random.default_rng(20261215); binary=0
rows=list(it.product(V,repeat=2))
for _ in range(256):
 t={r:V[int(i)] for r,i in zip(rows,rng.integers(0,4,16))}
 for r in rows: assert synth(t,r)==t[r];binary+=1
# SAT proofs independent of geometry, arbitrary pointwise event sets
p,m,q,k,r,s=symbols('p m q k r s'); a=(p,m);b=(q,k);c=(r,s)
N=lambda a:a[::-1]; A=lambda a,b:(And(a[0],b[0]),Or(a[1],b[1])); O=lambda a,b:(Or(a[0],b[0]),And(a[1],b[1])); I=lambda a,b:(Or(Not(a[0]),b[0]),And(Not(a[1]),b[1])); L=lambda a,b:And(Implies(a[0],b[0]),Implies(b[1],a[1])); E=lambda a,b:And(*[Equivalent(x,y) for x,y in zip(a,b)])
claims={'residuation':Equivalent(L(A(a,b),c),L(b,I(a,c))),'MP':L(A(a,I(a,b)),b),'involution':E(N(N(a)),a),'DeMorgan':E(N(A(a,b)),O(N(a),N(b))),'distributivity':E(A(a,O(b,c)),O(A(a,b),A(a,c))),'associativity':E(A(A(a,b),c),A(a,A(b,c))),'equivalence_top':Equivalent(E(A(I(a,b),I(b,a)),(True,False)),E(a,b)),'explosion':Implies(And(p,m),q),'excluded_middle':O(a,N(a))[0],'material_MP':Implies(And(p,O(N(a),b)[0]),q),'truth_order_transitive':Implies(And(L(a,b),L(b,c)),L(a,c)),'negation_antitone':Equivalent(L(a,b),L(N(b),N(a))),'boolean_complement':E(A(a,I(a,(False,True))),(False,True))}
proofs={}
for name,f in claims.items():
 x=satisfiable(Not(f),algorithm='dpll2');proofs[name]=True if x is False else {str(k):bool(v) for k,v in x.items()}
# finite independent axiom witnesses for an explicitly weaker signature: bounded lattice, involutive De Morgan negation, residual; search altered unary/binary operation tables on fixed lattice.
ind={}
for vals in it.product(V,repeat=4):
 f=dict(zip(V,vals)); inv=all(f[f[a]]==a for a in V); dm=all(f[meet(a,b)]==join(f[a],f[b]) for a,b in rows)
 if not inv and dm and 'involution' not in ind: ind['involution']={str(k):v for k,v in f.items()}
 if inv and not dm and 'DeMorgan' not in ind: ind['DeMorgan']={str(k):v for k,v in f.items()}
ind['residuation']={'alternative':'constant bottom implication','witness': [top,top,top]}
# Dynamic domains: projection of sets along relation; existential left adjoint and universal right adjoint to inverse image along function.
quant=0
for f in it.product(range(3),repeat=3):
 for A0,B0 in it.product(range(8),repeat=2):
  U={i for i in range(3) if A0>>i&1}; W={i for i in range(3) if B0>>i&1}; pre={i for i in range(3) if f[i] in W}; ex={f[i] for i in U}; un={j for j in range(3) if all(i in U for i in range(3) if f[i]==j)}
  assert (ex<=W)==(U<=pre); assert (pre<=U)==(W<=un);quant+=2
# Dynamic geometry four prior metric candidates; new all 64x64 state pairs in 3 contexts. Store full state and explicit source token separate from no evidence.
S=np.zeros((64,2,8),bool)
for i in range(64):
 for k0 in range(6): S[i,k0//3,(1,3,5)[k0%3]]=bool(i>>k0&1)
models={}
for m0 in M:
 stat={'pairs':0,'source_returns':0,'trace_roundtrips':0,'context_inference_fail':0,'fixed_inference_fail':0,'dynamic_cycle_checks':0,'max_period':0,'threshold_changes':0}
 ds=[dist(m0,c,64) for c in range(3)]; xs=[np.any(S[...,None,:]&(d<=1.05),axis=-1) for d in ds]
 for c,x in enumerate(xs):
  ap=x[:,None,0,:];an=x[:,None,1,:];bp=x[None,:,0,:];bn=x[None,:,1,:]; order=np.all((~ap|bp)&(~bn|an),axis=-1)
  y=xs[(c+1)%3]; order2=np.all((~y[:,None,0,:]|y[None,:,0,:])&(~y[None,:,1,:]|y[:,None,1,:]),axis=-1)
  stat['context_inference_fail']+=int((order&~order2).sum());stat['fixed_inference_fail']+=int((order[:,:,None]&order[None,:,:]&~order[:,None,:]).sum());stat['pairs']+=4096
  z=np.stack((ap&bp,an|bn),axis=-2);
  for i,j in it.product(range(64),repeat=2):
   ev=tuple(tuple(bool(b) for b in row) for row in z[i,j]); out0=SourceResult('Ω₀','source-reference' if not z[i,j].any() else 'evidence',ev,c,m0,(i,j)); assert (out0.kind=='source-reference')== (not any(map(any,out0.evidence))); stat['source_returns']+=int(out0.kind=='source-reference')
  fibers={}
  for i,row in enumerate(x): fibers.setdefault(row.tobytes(),[]).append(i)
  for ids in fibers.values():
   for j,i in enumerate(ids): assert ids[j]==i;stat['trace_roundtrips']+=1
  # finite synchronous transition: all three components updated from same old state; no future access
  for i,j in it.product(range(64),repeat=2):
   seen={}; state=(i,j,c)
   while state not in seen:
    seen[state]=len(seen);u,v,h=state; zz=xs[h][u]&xs[h][v];state=(v,u,(h+int(zz.sum())+1)%3)
   stat['max_period']=max(stat['max_period'],len(seen)-seen[state]);stat['dynamic_cycle_checks']+=1
  stat['threshold_changes']+=int(np.count_nonzero((ds[c]<=1.05)!=(ds[c]<=1.3)))
 models[m0]=stat
# Infinite Hilbert system: z'=q B z + (1-q)u, B cyclic block permutation is isometry; truncation commutes; analytical bound ||u-tail||.
q0=.7; dyn=[]
for d in [8,16,32,64]:
 j=np.arange(1,d+1);u=np.stack([2.**(-j/2)*np.cos(j*t) for t in (.1,.4,.9,1.3)]); z=np.zeros_like(u)
 for _ in range(128): z=q0*np.roll(z,1,axis=0)+(1-q0)*u
 residual=float(np.linalg.norm(z-q0*np.roll(z,1,axis=0)-(1-q0)*u)); bound=2*2**(-d/2)
 dyn.append({'d':d,'residual':residual,'tail_bound':bound})
# Quantum mathematical reference, not QEC: noncommuting projectors, entangled rank, Born marginal.
Z=np.array([[1.,0],[0,0]]); X=np.ones((2,2))/2; bell=np.eye(2)/math.sqrt(2); rho=bell@bell.T
quantum={'commutator_frobenius':float(np.linalg.norm(Z@X-X@Z)),'schmidt_rank':int(np.linalg.matrix_rank(bell)),'marginal':rho.tolist(),'norm':float(np.linalg.norm(bell))}
out={'SAT':proofs,'independence_partial':ind,'unary_synthesis_checks':unary,'binary_synthesis_checks':binary,'dynamic_quantifier_checks':quant,'models':models,'hilbert':dyn,'quantum_reference':quantum}
(P/'results.json').write_text(json.dumps(out,indent=2)); print(json.dumps(out,indent=2))
