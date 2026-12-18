"""Exact one-step ONL-AS source selection, integer squared weights; no SAT."""
import itertools,random,csv
from pathlib import Path
rng=random.Random(20261207);out=[]
for j in range(48):
 n=8;w=[rng.randrange(1,50) for _ in range(n)];old={0}|{i for i in range(1,n) if rng.randrange(2)};budget=rng.randrange(1,sum(w)//2+1);target=sum(w)-w[0]-budget
 groups=[sorted(old-{0},key=lambda i:(-w[i],i)),sorted(set(range(n))-old-{0},key=lambda i:(-w[i],i))]
 best=None
 for a in range(len(groups[0])+1):
  for b in range(len(groups[1])+1):
   S={0}|set(groups[0][:a])|set(groups[1][:b]);loss=sum(w[i] for i in range(n) if i not in S)
   if loss<=budget:
    v=(4*len(S)+len(S^old),len(S),a,b)
    if best is None or v<best[0]:best=(v,S)
 brute=min(4*len(S)+len(S^old) for mask in itertools.product([False,True],repeat=n-1) for S in [{0}|{i+1 for i,x in enumerate(mask) if x}] if sum(w[i] for i in range(n) if i not in S)<=budget)
 assert best[0][0]==brute
 nl={0};order=sorted(range(1,n),key=lambda i:(-w[i],i))
 for i in order:
  if sum(w[k] for k in range(n) if k not in nl)<=budget:break
  nl.add(i)
 out.append(dict(case=j,weight_budget=budget,optimal_cost_times4=brute,cardinality=len(best[1]),switches=len(best[1]^old),greedy_cost_times4=4*len(nl)+len(nl^old),greedy_switches=len(nl^old),changed=best[1]!=nl))
with (Path(__file__).parent/'selection_exact.csv').open('w',newline='') as f:
 wr=csv.DictWriter(f,fieldnames=list(out[0]));wr.writeheader();wr.writerows(out)
print('48/48',sum(r['optimal_cost_times4']<r['greedy_cost_times4'] for r in out),sum(r['changed'] for r in out))
