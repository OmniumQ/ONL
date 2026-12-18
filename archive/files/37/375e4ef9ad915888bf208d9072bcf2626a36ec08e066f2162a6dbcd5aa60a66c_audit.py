# Independent verification of the relational laws by exhaustive relations on two events.
import itertools as it,json
from pathlib import Path
P=Path(__file__).parent
V=set(range(2)); subsets=[set(i for i in V if m>>i&1) for m in range(4)]; edges=list(it.product(V,repeat=2)); rels=[set(e for i,e in enumerate(edges) if m>>i&1) for m in range(16)]
def T(r,a):return {y for x,y in r if x in a}
counts=dict(union=0,intersection_inclusion=0,intersection_strict=0,monotone=0,adjunction=0)
for r,s,a in it.product(rels,rels,subsets):
 assert T(r|s,a)==T(r,a)|T(s,a);counts['union']+=1
 x=T(r&s,a);y=T(r,a)&T(s,a);assert x<=y;counts['intersection_inclusion']+=1;counts['intersection_strict']+=x!=y
for r,a,b in it.product(rels,subsets,subsets):
 if a<=b:assert T(r,a)<=T(r,b);counts['monotone']+=1
 right={x for x in V if T(r,{x})<=b};assert (T(r,a)<=b)==(a<=right);counts['adjunction']+=1
(P/'audit.json').write_text(json.dumps(counts,indent=2));print(counts)
