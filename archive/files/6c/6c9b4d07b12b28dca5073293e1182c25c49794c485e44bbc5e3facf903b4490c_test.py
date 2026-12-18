from itertools import product,combinations
from collections import Counter
from pathlib import Path
import json, math
ROOT='Ω₀'; labels=('−2','−1','−0',ROOT,'+0','+1','+2'); models=('ONL','OMNL','OONL','ONNL+')
# All four share a rooted event space: label, upper direction, local sign, radius region, angle index.
# A finite sample, not the ontology itself. Root is never a scalar or an element required in every visible set.
E=tuple(product(labels,(-1,1),(-1,1),('i','s','o'),range(8)))
# Small exhaustive family, two events on each of three labels; includes separate signed-zero fibers.
U=tuple((l,u,u,r,t) for l,r,t in [('−0','i',0),('+0','s',2),('+1','o',4)] for u in (-1,1))
S=[frozenset(e for i,e in enumerate(U) if m>>i&1) for m in range(64)]
L=frozenset(U); empty=frozenset(); shadow=lambda a:frozenset(e[0] for e in a)
# Rooted sets have visible events and explicitly tracked latent events. Common latent reservoir.
latent=frozenset(e for e in E if e[0]==ROOT and e[1]==e[2] and e[3]=='i' and e[4]==0)
# Fixed condition reversible action on all E; different candidates, no arbitrary new elements except explicit reservoir.
def T(e,m,c):
 l,u,s,r,t=e; ri=('i','s','o').index(r)
 t=(t+c*s+ri)%8
 u=u*(-1 if (t+c)%2 else 1)
 if m=='ONL': shift=c*s
 elif m=='OMNL': shift=c*u
 elif m=='OONL': shift=c*s+int(t>=4)*u
 else: shift=c*s+int(t>=4)*u+ri*u
 return labels[(labels.index(l)+shift)%7],u,s,r,t
# Cyclic label shifts are finite test permutations, not a periodic number line.
def act(a,m,c):return frozenset(T(e,m,c) for e in a)
def R(a,b,m,c):
 # Simultaneous context: both input cardinalities enter; explicit latent activation when c=2.
 x=act(a|(latent if c==2 else empty),m,(c+len(b))%3)
 y=act(b|(latent if c==2 else empty),m,(c+len(a))%3)
 return x&y
# Structural carrier checks independent of model; finite Boolean algebra on U.
checks=Counter(); fibers=Counter(shadow(a) for a in S)
for a,b in product(S,repeat=2):
 assert (a<=b)==all(e in b for e in a); checks['subset']+=1
 assert (a|b)==(b|a) and (a&b)==(b&a) and (a-b)==(a& (L-b)); checks['classical_pair']+=3
 assert (a==b)==(a<=b and b<=a); checks['extensionality']+=1
for a in S:
 p=[b for b in S if b<=a]; assert len(p)==2**len(a); checks['powerset']+=1
 assert a|(L-a)==L and a&(L-a)==empty; checks['complement']+=2
# Nested well-founded sets, all subsets of four finite sets; no self membership.
V=[empty,frozenset([empty]),frozenset([frozenset([empty])]),frozenset([empty,frozenset([empty])])]
for a in V:
 for b in V:
  q=frozenset([a,b]); assert a in q and b in q; checks['pairing']+=1
  assert frozenset().union(*q)==a|b;checks['union_axiom']+=1
# All relations on 3x3, functions are total single-valued. independent enumeration.
rel_count=func_count=0
for mask in range(512):
 rel={(i,j) for i,j in product(range(3),repeat=2) if mask>>(3*i+j)&1};rel_count+=1
 if all(sum(i==k for i,j in rel)==1 for k in range(3)):func_count+=1
assert func_count==27
out={}
for m in models:
 q=Counter(); examples={}; maps={c:{e:T(e,m,c) for e in E} for c in range(3)}
 for c in range(3):
  assert len(set(maps[c].values()))==len(E);q['bijection_events']+=len(E)
  for a in S:
   x=act(a,m,c); assert len(x)==len(a);q['cardinality_preservation']+=1
   # every subset is transported bijectively; all powerset members preserved.
   for b in S:
    y=act(b,m,c);assert (a<=b)==(x<=y);q['subset_transport']+=1
    assert act(a&b,m,c)==x&y;assert act(a|b,m,c)==x|y;q['boolean_transport']+=2
    z=R(a,b,m,c);assert z==R(b,a,m,c);q['coupled_intersections']+=1
    q['visible_diff']+=shadow(z)!=shadow(a&b);q['empty_classical']+=not(a&b);q['empty_generated']+=not(a&b) and bool(z)
    nc=(c+len(a)+len(b)+len(z))%3; zz=R(a,b,m,nc)
    q['feedback_visible']+=shadow(z)!=shadow(zz);q['feedback_hidden']+=shadow(z)==shadow(zz) and z!=zz
    q['membership_changes']+=len(shadow(z)^shadow(a&b))
    if not(a&b) and z and 'activation' not in examples:examples['activation']={'A':sorted(a),'B':sorted(b),'condition':c,'result':sorted(z)}
  # geometric kernel, full circle analytic companion. Distinct event directions retained.
  for e,f in product(E[::24],repeat=2):
   t=(e[4]-f[4])*math.pi/4; k=(2*math.cos(t)-1)/(5-4*math.cos(t)); approx=sum(2**(-j)*math.cos(j*t) for j in range(1,17));assert abs(k-approx)<=2**-16+1e-12;q['geometry_checks']+=1
 out[m]=dict(q,examples=examples)
res={'root':ROOT,'events':len(E),'sets':len(S),'structural':dict(checks),'shadow_distinct':len(fibers),'shadow_equal_distinct_pairs':sum(n*(n-1)//2 for n in fibers.values()),'relations':rel_count,'functions':func_count,'models':out}
Path(__file__).with_name('results.json').write_text(json.dumps(res,ensure_ascii=False,indent=2));print(json.dumps(res,ensure_ascii=False,indent=2))
