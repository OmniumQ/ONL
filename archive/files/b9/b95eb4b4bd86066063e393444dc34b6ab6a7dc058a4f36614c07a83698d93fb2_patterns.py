# Same source graph, different explicitly requested observations; no change to dynamics.
from pathlib import Path
P=Path(__file__).parent
ns={'__file__':str(P/'experiment.py')};exec((P/'experiment.py').read_text().split('rows=[]; graphs=[]')[0],ns)
build,partition,evolve=map(ns.get,['build','partition','evolve'])
from time import perf_counter
from statistics import median
import csv
rows=[]; graphs=[]
for m in [2,3,4,5,6,7,8,9,11,13,16,17,19,23,32]:
 s,e,o,starts=build(m)
 for query,obs in [('condition',[c for x,c in s]),('norm',[( (x[0]*x[0]+x[0]*x[1]-x[1]*x[1])%m,c) for x,c in s]),('zero',[(x[0]%m==0 and x[1]%m==0,c) for x,c in s])]:
  t=perf_counter();p,ee,oo,rounds,work=partition(e,obs);prep=(perf_counter()-t)*1000
  graphs.append(dict(mod=m,query=query,states=len(s),classes=len(ee),rounds=rounds,refine_edges=work,refine_ms=prep))
  for n in [5,9,16,32]:
   for k in [0,4,8]:
    a,ca=evolve(e,obs,starts[k],n);b,cb=evolve(ee,oo,p[starts[k]],n);assert a==b and sum(a.values())==3**n
    # Stronger direct observation-specific baseline for condition: exact mod2 state, not full m graph.
    if query=='condition':
     S,E,O,K=build(2);z,cz=evolve(E,[c for x,c in S],K[k],n);assert z==a
    else:cz=ca
    rows.append(dict(mod=m,query=query,depth=n,start=k,baseline_edges=ca,strong_edges=cz,quotient_edges=cb,correct=True))
for name,data in [('pattern_graphs',graphs),('pattern_checks',rows)]:
 with (P/(name+'.csv')).open('w') as f:w=csv.DictWriter(f,fieldnames=data[0]);w.writeheader();w.writerows(data)
for q in ['condition','norm','zero']:
 g=[r for r in graphs if r['query']==q];a=[r for r in rows if r['query']==q];print(q,[(r['mod'],r['states'],r['classes']) for r in g]);print('checks',len(a),'edges',*[sum(r[k] for r in a) for k in ['baseline_edges','strong_edges','quotient_edges']], 'prep',sum(r['refine_edges'] for r in g))
