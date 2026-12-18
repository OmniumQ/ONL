from test import U,proj,subsets,evolve
from itertools import product
from collections import Counter
from math import ceil,log2
from pathlib import Path
import json
P=Path(__file__).parent
result={}
for m,u in U.items():
 fibers=[[a for a in u if a[0]==v] for v in (-1,0,1)]
 n=len(fibers[0]); maskmax=(1<<n)-1
 # Exact rank of nonempty subset within each nonempty projected fiber.
 def encode(A):
  vals=[]; rank=0; factor=1
  for v,F in zip((-1,0,1),fibers):
   z=sum(1<<j for j,a in enumerate(F) if a in A)
   if z:vals.append(v);rank+=(z-1)*factor;factor*=maskmax
  return tuple(vals),rank
 def decode(vals,rank):
  out=set()
  for v,F in zip((-1,0,1),fibers):
   if v in vals:
    z=rank%maskmax+1;rank//=maskmax
    out.update(a for j,a in enumerate(F) if z>>j&1)
  assert rank==0
  return frozenset(out)
 count=Counter();checks=0
 for masks in product(range(1<<n),repeat=3):
  A=frozenset(a for F,z in zip(fibers,masks) for j,a in enumerate(F) if z>>j&1)
  p,r=encode(A);assert decode(p,r)==A;assert frozenset(p)==proj(A);count[p]+=1;checks+=1
 # A split/merge across changing carriers with 1-to-many relation, not a bijection
 a,b=('a','b');x,y,z=('x','y','z'); R={a:{x,y},b:{y,z}}; AA=[set(),{a},{b},{a,b}]
 image=lambda A:set().union(*(R[t] for t in A))
 union_checks=intersection_fail=0
 for A,B in product(AA,repeat=2):
  assert image(A|B)==image(A)|image(B);union_checks+=1
  intersection_fail+=image(A&B)!=image(A)&image(B)
 result[m]=dict(fiber_size=n,states=checks,projection_classes=len(count),max_preimages=max(count.values()),max_trace_bits=ceil(log2(max(count.values()))),roundtrips=checks,split_merge_union_checks=union_checks,split_merge_intersection_fail=intersection_fail)
(P/'trace_results.json').write_text(json.dumps(result,indent=2))
print(json.dumps(result,indent=2))
