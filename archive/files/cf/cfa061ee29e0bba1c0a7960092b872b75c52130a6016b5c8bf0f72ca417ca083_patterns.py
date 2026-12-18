import test as t
import numpy as np,json,itertools
from pathlib import Path
# All distinct pair distances define complete threshold partition for this finite sample.
res={}; witnesses={}
for c in range(3):
 d=[t.dist(m,c,64) for m in t.M]; cuts=sorted(set(float(x) for D in d for x in D[np.triu_indices(8,1)])); thresholds=[0]+[(a+b)/2 for a,b in zip(cuts,cuts[1:])]+[cuts[-1]+1]; thresholds+=cuts
 r=[]
 for z in thresholds:
  e=[D<=z for D in d];r.append(int(np.sum(e[2]!=e[3])))
 res[str(c)]={'thresholds':len(r),'OONL_ONNLplus_distinct_adjacency':sum(x>0 for x in r),'max_directed_edge_difference':max(r)}
 if max(r):
  z=thresholds[r.index(max(r))]; i,j=np.argwhere((d[2]<=z)!=(d[3]<=z))[0]; witnesses[str(c)]={'threshold':z,'event_indices':[int(i),int(j)],'distances':[float(d[2][i,j]),float(d[3][i,j])]}
# Associativity of endpoint operator on arbitrary singleton triples; find explicit counterexamples.
assoc={}
for m in t.M:
 n=0; first=None
 for c in range(3):
  adj=t.dist(m,c,64)<=1.05
  def op(a,b):return {i for i in a if any(adj[i,j] for j in b)}|{j for j in b if any(adj[i,j] for i in a)}
  for i,j,k in itertools.product(range(8),repeat=3):
   l=op(op({i},{j}),{k});r=op({i},op({j},{k}))
   if l!=r:
    n+=1
    if first is None:first={'c':c,'indices':[i,j,k],'left':sorted(l),'right':sorted(r)}
 assoc[m]={'checks':1536,'failures':n,'witness':first}
Path('patterns.json').write_text(json.dumps({'threshold_scan':res,'witnesses':witnesses,'associativity':assoc},indent=2));print(json.dumps({'threshold_scan':res,'witnesses':witnesses,'associativity':assoc},indent=2))
