"""R04 integrated finite-source arithmetic, sets, evidence, relations, quantum lift."""
import sympy as s, numpy as np, json, itertools, math
from dataclasses import dataclass
from collections import Counter, defaultdict
from pathlib import Path
P=Path(__file__).parent
e=s.Symbol('eps',positive=True)
@dataclass(frozen=True)
class State:
    id:int
    a:object
    h:object
    q:object
    context:str
    model:str
    direction:tuple
    p:int
    coefficient:object
    projection:str
def project(f):
    v=s.limit(f,e,0,dir='+')
    if v==0 and f!=0:return '-0' if f.as_leading_term(e).as_coeff_Mul()[0]<0 else '+0'
    return str(v)
def visible(st):
    return '0' if st.projection in ('+0','-0','0') else st.projection
MODELS={'ONL':(1,), 'OMNL':(0,1), 'OONL':(1,1,1),'ONNL+':(1,1,1,1)}
states=[]
# SOURCE, DIR, SCALE, DIM: each source tag is a context, not an extra center.
for m,v in MODELS.items():
    for a in [s.Integer(0),s.Integer(7),e,2*e,e**2,-e]:
        for h,c,p in [(e,1,1),(-e,-1,1),(2*e,2,1),(e**2,1,2),(-3*e**2,-3,2),(None,0,0)]:
            q=s.cancel(a/h) if h is not None else None
            d=tuple((1 if c>=0 else -1)*x for x in v)
            states.append(State(len(states),a,h,q,'Omega0:'+m,m,d,p,c,project(q) if q is not None else 'FORMAL'))
E=set(range(len(states))); st={x.id:x for x in states}
def proj(A):return {visible(st[i]) for i in A}
def source(A,v):return {i for i in A if visible(st[i])==v}
def angle(a,b):
    n=max(len(a),len(b)); x=np.pad(a,(0,n-len(a)));y=np.pad(b,(0,n-len(b)))
    return float(x@y/(np.linalg.norm(x)*np.linalg.norm(y)))
def radial(a,b):return abs(a-b)/(1+abs(a)+abs(b))
def region(p):return 'center' if p==0 else 'inner' if p>0 else 'outer'
def transform(f,l,r=1):return s.cancel(f.subs(e,s.Rational(l)*e**r))
def transport(A,R):return {y for x,y in R if x in A}
def adjoint(B,R,U):return {x for x in U if all(y in B for a,y in R if a==x)}
def compose(R,S):return {(x,z) for x,y in R for y2,z in S if y==y2}
def classify(A,K,J,U):
    result={}
    for y in U:
        a={x for x in A if (x,y) in K};b={x for x in A if (x,y) in J}
        result[y]=int(bool(a))+2*int(bool(b))+int(bool(a&b))
    return result
# SET + TRACE/RECOVER: full source identity and scalar projection separated.
fibers=defaultdict(list)
for i in sorted(E):fibers[visible(st[i])].append(i)
trace={i:(visible(st[i]),fibers[visible(st[i])].index(i)) for i in E}
assert all(fibers[v][k]==i for i,(v,k) in trace.items())
# pointwise four-valued evidence lattice (archive R02)
def AND(x,y):return x[0]&y[0],x[1]|y[1]
def OR(x,y):return x[0]|y[0],x[1]&y[1]
def NOT(x):return x[1],x[0]
def le(x,y):return x[0]<=y[0] and y[1]<=x[1]
def impl(x,y,U):return (U-x[0])|y[0],y[1]-x[1]
# pointwise exhaustive residuation and De Morgan
U={0}
L=[(set(a),set(b)) for a in [[],[0]] for b in [[],[0]]]
logic_checks=0
for a,b,c in itertools.product(L,repeat=3):
    assert le(AND(a,b),c)==le(b,impl(a,c,U));logic_checks+=1
for a,b in itertools.product(L,repeat=2):
    assert NOT(AND(a,b))==OR(NOT(a),NOT(b)); logic_checks+=1
    assert NOT(OR(a,b))==AND(NOT(a),NOT(b)); logic_checks+=1
# CONTEXT + SELECT/RESOLVE: independent evidence policies, do not conflate with proven truth.
# Rule P: verified algebraic reconstruction advocates admissibility.
# Rule N: task requires selected direction; other directions veto. Formal state is not automatically false.
def evidence(A,desired,strict=False):
    pos={i for i in A if st[i].q is not None and s.cancel(st[i].q*st[i].h-st[i].a)==0}
    neg={i for i in A if st[i].h is not None and (st[i].coefficient*desired<0)}
    if strict:neg|={i for i in A if st[i].h is None or st[i].projection in ('oo','-oo')}
    return pos,neg
def evidence_count(A,p,n):
    return dict(Counter(('both' if i in p and i in n else 'positive_only' if i in p else 'negative_only' if i in n else 'neither') for i in A))
def resolve(A,desired,strict=False):
    p,n=evidence(A,desired,strict); accepted=p-n
    return accepted,{visible(st[i]) for i in accepted},evidence_count(A,p,n)
# a shared task: 7 / projected source-zero across models
A7={i for i in E if st[i].a==7}; Aeps={i for i in E if st[i].a==e}
contexts={}
for name,A in [('7/0',A7),('eps/0',Aeps),('all',E)]:
    for sign in [1,-1]:
        for strict in [False,True]:
            a,v,c=resolve(A,sign,strict)
            contexts[f'{name}|dir={sign}|finite={strict}']={'accepted':len(a),'visible_results':sorted(v),'evidence':c}
# membership and projection laws: selected deterministic subsets
set_checks=0; rng=np.random.default_rng(21)
for _ in range(128):
    A={i for i in E if rng.random()<.3}; B={i for i in E if rng.random()<.3}
    assert proj(A|B)==proj(A)|proj(B);set_checks+=1
    assert proj(A&B)<=proj(A)&proj(B);set_checks+=1
    assert A==(A&B)|(A-B);set_checks+=1
    assert all(source(A,v)<=A for v in proj(A));set_checks+=1
# Integrated witness graph using six candidate source states from ONL/eps numerator.
# K=same denominator direction, J=same scale order (nonformal); input sets vary.
V=sorted(i for i in E if st[i].model=='ONL' and st[i].a==e)
W=set(V)
K={(x,y) for x in W for y in W if st[x].h is not None and st[y].h is not None and st[x].coefficient*st[y].coefficient>0}
J={(x,y) for x in W for y in W if st[x].p==st[y].p and st[x].h is not None}
subsets=[{v for j,v in enumerate(V) if mask>>j&1} for mask in range(1<<len(V))]
relation_checks=0; labels=Counter()
for A in subsets:
    C=classify(A,K,J,W);labels.update(C.values())
    for B in subsets:
        assert (transport(A,K)<=B)==(A<=adjoint(B,K,W));relation_checks+=1
        assert (transport(A,J)<=B)==(A<=adjoint(B,J,W));relation_checks+=1
    assert transport(A,K|J)==transport(A,K)|transport(A,J);relation_checks+=1
    assert transport(A,compose(K,J))==transport(transport(A,K),J);relation_checks+=1
    assert transport(A,K&J)<=transport(A,K)&transport(A,J);relation_checks+=1
# FEEDBACK/FIX: simultaneously update using old state, monotone closure; UNIFY union.
active={V[0]}; feedback=[sorted(active)]
while True:
    new=active|transport(active,K)|transport(active,J)
    if new==active:break
    active=new;feedback.append(sorted(active))
assert len(feedback)<=len(W)+1
# TRANSFORM scale alignment between source contexts; recovery after transport of expressions.
alignment=0
for x in states:
    if x.q is None:continue
    for l in [2,s.Rational(1,2),3]:
        a,h,q=(transform(f,l) for f in (x.a,x.h,x.q))
        assert s.cancel(q*h-a)==0;alignment+=1
        assert s.cancel(transform(q,1/s.Rational(l))-x.q)==0;alignment+=1
# Geometry: actual finite directional comparisons (not physics).
geometry=0
for x,y in itertools.product(states,repeat=2):
    assert -1-1e-12<=angle(x.direction,y.direction)<=1+1e-12
    assert 0<=radial(x.p,y.p)<1
    assert region(x.p) in ('inner','center','outer');geometry+=3
# QFLAG/QFILTER/QPHASE/QKEEP/QSEQ/QBACK/QCONTROL/QVERIFY mathematical simulator.
# choose witness input producing maximal classes; verify all finite choices.
N=len(V); qchecks=0; fidelities=[]; witness3=[]
for A in subsets:
    t=classify(A,K,J,W)
    for y,k in t.items():
        if k==3 and not witness3:
            witness3.append({'target':str(st[y].h),'K_witnesses':[str(st[x].h) for x in sorted(A) if (x,y) in K],'J_witnesses':[str(st[x].h) for x in sorted(A) if (x,y) in J]})
    Ps=[np.diag([float(t[v]==k) for v in V]).astype(complex) for k in range(5)]
    assert np.allclose(sum(Ps),np.eye(N));qchecks+=1
    for j,h in itertools.product(range(5),repeat=2):
        assert np.allclose(Ps[j]@Ps[h],Ps[j] if j==h else np.zeros((N,N)));qchecks+=1
    images=[8*i+(flag^t[v]) for i,v in enumerate(V) for flag in range(8)]
    assert len(set(images))==8*N;qchecks+=1 # QFLAG bijective
    phase=sum(np.exp(1j*k/3)*Ps[k] for k in range(5))
    assert np.allclose(phase.conj().T@phase,np.eye(N));qchecks+=1
    psi=np.ones(N,dtype=complex)/math.sqrt(N);rho=np.outer(psi,psi.conj())
    def keep(r):return sum(p@r@p for p in Ps)
    for p in Ps:
        mass=float(np.real(np.trace(p@rho@p)))
        if mass>1e-12:
            filtered=p@rho@p/mass
            assert np.isclose(np.trace(filtered),1) and np.allclose(p@filtered@p,filtered);qchecks+=1
    z=keep(rho)
    assert np.isclose(np.trace(z),1) and np.linalg.eigvalsh(z).min()>=-1e-10;qchecks+=1
    assert np.allclose(keep(z),z);qchecks+=1 # QSEQ
    O=np.outer(np.arange(N),np.arange(N)).astype(complex)
    assert np.allclose(np.trace(O@z),np.trace(keep(O)@rho));qchecks+=1 # QBACK
    # QCONTROL: condition class phases, Kraus K_i = U_i P_i; TP via sum K_i^* K_i=I
    Ks=[np.diag(np.exp(1j*(k+1)*np.arange(N)/7))@p for k,p in enumerate(Ps)]
    assert np.allclose(sum(q.conj().T@q for q in Ks),np.eye(N));qchecks+=1
    controlled=sum(q@rho@q.conj().T for q in Ks)
    assert np.isclose(np.trace(controlled),1) and np.linalg.eigvalsh(controlled).min()>=-1e-10;qchecks+=1
    fidelities.append(float(np.real(psi.conj()@z@psi)))
R={'source_states':len(E),'formally_unresolved':sum(x.q is None for x in states),'reconstructed':sum(x.q is not None for x in states),'models':dict(Counter(x.model for x in states)),'projection_fibers':{v:len(z) for v,z in fibers.items()},'trace_bits_max':max(math.ceil(math.log2(len(z))) for z in fibers.values()),'trace_recovery':len(trace),'set_checks':set_checks,'logic_checks':logic_checks,'contexts':contexts,'relation_checks':relation_checks,'class_counts':dict(labels),'separate_witness_example':witness3,'feedback_steps':feedback,'alignment_checks':alignment,'geometry_checks':geometry,'quantum_simulation_checks':qchecks,'mean_fidelity_uniform':float(np.mean(fidelities)),'fine_measurement_fidelity':1/N}
(P/'results.json').write_text(json.dumps(R,indent=2))
print(json.dumps(R,indent=2))
import csv
with (P/'states.csv').open('w',newline='') as f:
    w=csv.writer(f)
    w.writerow(['id','model','context','numerator','source_lift','quotient','direction','scale_order','coefficient','typed_projection','visible_class','fiber_index'])
    for x in states:
        w.writerow([x.id,x.model,x.context,x.a,x.h,x.q,x.direction,x.p,x.coefficient,x.projection,visible(x),trace[x.id][1]])
