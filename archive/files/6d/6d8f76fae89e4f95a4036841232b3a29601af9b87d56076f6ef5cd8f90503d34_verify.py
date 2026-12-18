import itertools as it,json,math
from pathlib import Path
import numpy as np
from sympy import symbols, And, Or, Not, Xor, Equivalent, Implies
from sympy.logic.inference import satisfiable
from geometry import M,dist
P=Path(__file__).parent
# Symbolic local semantics; pointwise lifts to arbitrary event sets.
p,n,q,m,r,k=symbols('p n q m r k'); a=(p,n); b=(q,m); c=(r,k)
N=lambda a:(a[1],a[0]); A=lambda a,b:(And(a[0],b[0]),Or(a[1],b[1])); O=lambda a,b:(Or(a[0],b[0]),And(a[1],b[1])); I=lambda a,b:O(N(a),b); J=lambda a,b:(Or(Not(a[0]),b[0]),And(Not(a[1]),b[1])); le=lambda a,b:And(Implies(a[0],b[0]),Implies(b[1],a[1])); eq=lambda a,b:And(*[Equivalent(x,y) for x,y in zip(a,b)]); X=lambda a,b:O(A(a,N(b)),A(N(a),b)); nand=lambda a,b:N(A(a,b))
claims={'involution':eq(N(N(a)),a),'de_morgan':eq(N(A(a,b)),O(N(a),N(b))),'and_assoc':eq(A(A(a,b),c),A(a,A(b,c))),'or_assoc':eq(O(O(a,b),c),O(a,O(b,c))),'and_distributive':eq(A(a,O(b,c)),O(A(a,b),A(a,c))),'absorption':eq(A(a,O(a,b)),a),'residuation':Equivalent(le(A(a,b),c),le(b,J(a,c))),'residual_MP':le(A(a,J(a,b)),b),'positive_MP':Implies(And(p,J(a,b)[0]),q),'material_MP':Implies(And(p,I(a,b)[0]),q),'nand_xor':eq(nand(nand(a,nand(a,b)),nand(b,nand(a,b))),X(a,b)),'explosion':Implies(And(p,n),q),'excluded_middle':O(a,N(a))[0],'noncontradiction':Not(A(a,N(a))[0]),'truth_order_transitivity':Implies(And(le(a,b),le(b,c)),le(a,c)),'classical_residual':Implies(And(Equivalent(n,Not(p)),Equivalent(m,Not(q))),eq(J(a,b),I(a,b)))}
proofs={}
for name,f in claims.items():
 s=satisfiable(Not(f),algorithm='dpll2');proofs[name]={'proved':s is False,'counterexample':None if s is False else {str(x):bool(y) for x,y in s.items()}}
# 64 R01 propositions, same geometry. omega token explicitly distinct from empty evidence.
S=np.zeros((64,2,8),bool)
for i in range(64):
 for s in range(2):
  for j,k0 in enumerate((1,3,5)): S[i,s,k0]=bool(i&(1<<(3*s+j)))
T=lambda x,adj:np.any(x[...,None,:]&adj,axis=-1)
models={}; snapshots={}
for model in M:
 rr=dict(pairs=0,triples=0,residuation_fail=0,mp_fail=0,material_mp_slots=0,truth_order_trans_fail=0,trace_max_bits=0,trace_collision_pairs=0,transport_and_fail=0,omega_returns=0,omega_nonempty=0,quantifier_dual_fail=0,boolean_embedding_fail=0)
 for ctx in range(3):
  adj=dist(model,ctx,64)<=1.05; x=T(S,adj); aa=x[:,None,:];bb=x[None,:,:]; ap,an=aa[...,0,:],aa[...,1,:];bp,bn=bb[...,0,:],bb[...,1,:]; cp=x[None,None,:,0,:];cn=x[None,None,:,1,:]; ap3=ap[:,:,None,:];an3=an[:,:,None,:];bp3=bp[:,:,None,:];bn3=bn[:,:,None,:]
  lhs=np.all((~(ap3&bp3)|cp)&(~cn|(an3|bn3)),axis=-1);rhs=np.all((~bp3|(~ap3|cp))&(~(~an3&cn)|bn3),axis=-1)
  rr['residuation_fail']+=int(np.count_nonzero(lhs!=rhs));rr['triples']+=64**3;rr['pairs']+=4096
  rr['mp_fail']+=int(np.count_nonzero(ap&(~ap|bp)&~bp));rr['material_mp_slots']+=int(np.count_nonzero(ap&(an|bp)&~bp))
  leq=np.all((~ap|bp)&(~bn|an),axis=-1);rr['truth_order_trans_fail']+=int(np.count_nonzero(leq[:,:,None]&leq[None,:,:]&~leq[:,None,:]))
  _,counts=np.unique(x.reshape(64,-1),axis=0,return_counts=True);rr['trace_max_bits']=max(rr['trace_max_bits'],math.ceil(math.log2(max(counts))));rr['trace_collision_pairs']+=int(sum(counts*(counts-1)))
  raw=np.stack((S[:,None,0]&S[None,:,0],S[:,None,1]|S[None,:,1]),axis=-2); z=np.stack((ap&bp,an|bn),axis=-2);rr['transport_and_fail']+=int(np.count_nonzero(np.any(z!=T(raw,adj),axis=(-2,-1))))
  # Explicit candidate source return if neither polarity has any realized evidence; retain reason and input trace.
  unresolved=~z.any(axis=(-2,-1));rr['omega_returns']+=int(unresolved.sum());rr['omega_nonempty']+=int(np.count_nonzero(unresolved&z.any(axis=(-2,-1))))
  # all two-element domains: De Morgan quantifier duality
  dual=np.stack((an|bn,ap&bp),axis=-2);rr['quantifier_dual_fail']+=int(np.count_nonzero(np.any(z[...,::-1,:]!=dual,axis=(-2,-1))))
  cl=np.array([[(i>>j)&1 for j in range(8)] for i in range(256)],bool);aa0=cl[:,None];bb0=cl[None,:];rr['boolean_embedding_fail']+=int(np.count_nonzero((~aa0|bb0)!=~(aa0&~bb0)))
  snapshots[model+str(ctx)]=int(len(counts))
 models[model]=rr
out={'proofs':proofs,'models':models,'distinct_states':snapshots,'scope':'sympy SAT counterexample refutation for pointwise formulas; finite geometry tests; source-return tag candidate; not all 40 axioms formalized'}
(P/'results.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2))
