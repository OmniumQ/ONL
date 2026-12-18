from itertools import combinations, product
from collections import Counter
from fractions import Fraction
import random, json, csv, math, time
from pathlib import Path
P=Path(__file__).parent
# Finite witnesses only: labels are realizations, not independent universal sources.
# Each atom is (value, layer, direction); zero directions share one base point.
U={
 'ONL':tuple((v,0,d) for v in (-1,0,1) for d in (-1,1)),
 'OMNL':tuple((v,l,d) for v in (-1,0,1) for l in range(3) for d in (-1,1)),
 'OONL':tuple((v,0,d) for v in (-1,0,1) for d in range(6))}

def encode(m,S):
 if m=='ONL': return sum(1<<U[m].index(a) for a in S)
 if m=='OMNL': return tuple(sum(1<<((-1,0,1).index(v)*2+(d==1)) for v,ll,d in S if ll==l) for l in range(3))
 return tuple(sum(1<<d for vv,l,d in S if vv==v) for v in (-1,0,1))
def decode(m,z):
 if m=='ONL':return frozenset(a for i,a in enumerate(U[m]) if z>>i&1)
 if m=='OMNL':return frozenset((v,l,d) for v,l,d in U[m] if z[l]>>((-1,0,1).index(v)*2+(d==1))&1)
 return frozenset((v,l,d) for v,l,d in U[m] if z[(-1,0,1).index(v)]>>d&1)
def op(m,a,b,f):
 return f(a,b) if m=='ONL' else tuple(f(x,y) for x,y in zip(a,b))
def union(m,a,b):return op(m,a,b,lambda x,y:x|y)
def inter(m,a,b):return op(m,a,b,lambda x,y:x&y)
def diff(m,a,b):return op(m,a,b,lambda x,y:x&~y)
def xor(m,a,b):return op(m,a,b,lambda x,y:x^y)
def proj(S):return frozenset(a[0] for a in S)
def subsets(u):return [frozenset(a for i,a in enumerate(u) if k>>i&1) for k in range(1<<len(u))]

def classical_laws(A,B,C,U0):
 return [A|B==B|A,A&B==B&A,(A|B)|C==A|(B|C),(A&B)&C==A&(B&C),A&(B|C)==(A&B)|(A&C),A|(B&C)==(A|B)&(A|C),A|(A&B)==A,A&(A|B)==A,U0-(A|B)==(U0-A)&(U0-B),U0-(A&B)==(U0-A)|(U0-B),A|A==A,A&A==A,A|(U0-A)==U0,A&(U0-A)==frozenset(),(U0-(U0-A))==A,len(A|B)+len(A&B)==len(A)+len(B)]

def lifted_laws(m,a,b,c,u):
 U=lambda x,y:union(m,x,y); I=lambda x,y:inter(m,x,y); D=lambda x,y:diff(m,x,y); e=D(u,u)
 return [U(a,b)==U(b,a),I(a,b)==I(b,a),U(U(a,b),c)==U(a,U(b,c)),I(I(a,b),c)==I(a,I(b,c)),I(a,U(b,c))==U(I(a,b),I(a,c)),U(a,I(b,c))==I(U(a,b),U(a,c)),U(a,I(a,b))==a,I(a,U(a,b))==a,D(u,U(a,b))==I(D(u,a),D(u,b)),D(u,I(a,b))==U(D(u,a),D(u,b)),U(a,a)==a,I(a,a)==a,U(a,D(u,a))==u,I(a,D(u,a))==e,D(u,D(u,a))==a,len(decode(m,U(a,b)))+len(decode(m,I(a,b)))==len(decode(m,a))+len(decode(m,b))]
# Explicit trial transition. Simultaneous update uses pre-state of BOTH operands.
# Not derived uniquely from ontology; chosen to exercise direction, layer, and feedback.
def transform(m,S,k,reverse=False):
 out=set()
 for v,l,d in S:
  if m=='ONL': a=(v,l,-d if k%2 else d)
  elif m=='OMNL': a=(v,(l+(-k if reverse else k))%3,-d if k%2 else d)
  else:a=(v,l,(d+(-k if reverse else k))%6)
  out.add(a)
 return frozenset(out)
def condition(A,B,c):return (c+len(A&B)+2*len(A^B))%6

def evolve(m,A,B,c):
 k=condition(A,B,c); return transform(m,A,k),transform(m,B,k),k

def audit():
 rng=random.Random(20261215); rows=[]; traces=[]; projections=[]; geo=[]; extras=[]
 for m,atoms in U.items():
  # same-size exhaustive slice: two representatives per base value
  sl=tuple(a for v in (-1,0,1) for a in [x for x in atoms if x[0]==v][:2]); su=frozenset(sl); allS=subsets(sl); coded=[encode(m,A) for A in allS]; u=encode(m,su)
  t=time.perf_counter(); classical=lifted=0
  for i,j,k in product(range(64),repeat=3):
   A,B,C=allS[i],allS[j],allS[k]
   z=classical_laws(A,B,C,su); y=lifted_laws(m,coded[i],coded[j],coded[k],u)
   assert all(z) and all(y); classical+=len(z); lifted+=len(y)
  # full universe independently sampled
  mism=0; random_checks=0; feedback=0; loss=Counter(); diffs=Counter(); witness={}
  for _ in range(2000):
   A,B,C=[frozenset(a for a in atoms if rng.getrandbits(1)) for _ in range(3)]; a,b,c=map(lambda S:encode(m,S),(A,B,C)); uu=encode(m,frozenset(atoms)); assert all(lifted_laws(m,a,b,c,uu)); random_checks+=16
   for name,f,ref in [('union',union,A|B),('intersection',inter,A&B),('difference',diff,A-B),('xor',xor,A^B)]:
    assert decode(m,f(m,a,b))==ref; mism+=1
   for name,x,y in [('union',proj(A|B),proj(A)|proj(B)),('intersection',proj(A&B),proj(A)&proj(B)),('difference',proj(A-B),proj(A)-proj(B)),('complement',proj(frozenset(atoms)-A),frozenset((-1,0,1))-proj(A))]:
    if x!=y:
     diffs[name]+=1
     witness.setdefault(name,{'A':sorted(A),'B':sorted(B),'actual':sorted(x),'naive':sorted(y)})
   q=rng.randrange(6); X,Y,k=evolve(m,A,B,q)
   assert transform(m,X,k,True)==A and transform(m,Y,k,True)==B
   assert proj(X)==proj(A) and proj(Y)==proj(B)
   assert len(X&Y)==len(A&B) and len(X|Y)==len(A|B)
   feedback+=6
   # Compare against deliberately frozen context; not a claim of advantage.
   if (X,Y)!=(A,B):loss['changed']+=1
   if k!=q:loss['condition_changed']+=1
  # projection collision exact counts on six-element slice (each fiber two)
  counts=Counter(tuple(sorted(proj(A))) for A in allS)
  assert sum(counts.values())==64 and len(counts)==8
  # additional finite powerset/cartesian product/membership checks on all 4096 pairs
  extra=0
  for A in allS:
   p=subsets(tuple(sorted(A))); assert len(p)==2**len(A) and all(B<=A for B in p);extra+=2
   for B in allS:
    assert len(A)*len(B)==len(set(product(A,B))); assert (A<=B)==(A&B==A);extra+=2
  extras.append(dict(model=m,checks=extra))
  rows.append(dict(model=m,full_atoms=len(atoms),exhaustive_slice_atoms=6,triples=64**3,classical_law_checks=classical,source_law_checks=lifted,full_random_law_checks=random_checks,full_random_operation_checks=mism,feedback_checks=feedback,elapsed_s=round(time.perf_counter()-t,3)))
  traces.append(dict(model=m,random_cases=2000,**loss,projection_classes=len(counts),max_preimages=max(counts.values()),min_worst_case_trace_bits=math.ceil(math.log2(max(counts.values())))))
  projections.append(dict(model=m,cases=2000,**diffs,witness=witness))
 # non-Cartesian geometry trial: polar hyperbolic metric dr²+sinh²(r)dtheta²
 # curvature scale and path functions vary with the pre-state condition; sample convergence.
 for m in U:
  for k in (0,1,2):
   # different finite path witnesses; not ontology-derived universal dynamics
   w={'ONL':1,'OMNL':2,'OONL':3}[m]; chi=k/1000; K=1+chi*w
   def path(t):return (.8+.15*math.sin(w*t+chi),w*t+.3*math.sin(2*t+chi))
   def length(n):
    total=0.; a,b=path(0)
    for i in range(1,n+1):
     c,d=path(2*math.pi*i/n);r=(a+c)/2
     total+=math.hypot(c-a,math.sinh(K*r)/K*(d-b));a,b=c,d
    return total
   l1,l2=length(1024),length(2048)
   r,th=path(.7);rp,thp=path(.701); dr=rp-r; da=thp-th
   # local tangent direction, not global intersection angle
   ang=math.degrees(math.atan2(math.sinh(K*(r+rp)/2)/K*da,dr))
   geo.append(dict(model=m,condition=chi,curvature=-K*K,length_1024=l1,length_2048=l2,refinement_difference=abs(l2-l1),local_step_length=math.hypot(dr,math.sinh(K*(r+rp)/2)/K*da),local_tangent_angle_deg=ang))
 result=dict(laws=rows,feedback=traces,projection=projections,additional=extras,geometry=geo)
 (P/'results.json').write_text(json.dumps(result,indent=2,ensure_ascii=False))
 for name,data in [('laws',rows),('feedback',traces),('additional',extras),('geometry',geo),('projection',[{k:v for k,v in d.items() if k!='witness'} for d in projections])]:
  with (P/(name+'.csv')).open('w',newline='') as f:
   writer=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for d in data for k in d)));writer.writeheader();writer.writerows(data)
 print(json.dumps({k:v if k!='projection' else [{a:b for a,b in x.items() if a!='witness'} for x in v] for k,v in result.items()},indent=2))
if __name__=='__main__':audit()
