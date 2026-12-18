from pathlib import Path
import csv,json,time,math
from collections import Counter,defaultdict
P=Path(__file__).parent
old=P.parent/'ONL_D3_D17_R01_20261215'
# Only load definitions, never reexecute the historical experiment.
exec((old/'experiment.py').read_text().split('rows=[];formulas=[]')[0].replace('P=Path(__file__).parent',''))

def tree_count(F):
    # Connected acyclic bipartite variable/clause graph; two-state sum-product.
    V=vs(F); adj=defaultdict(list)
    for i,c in enumerate(F):
        cl=('c',i)
        for l in c:
            v=('v',abs(l));adj[cl].append(v);adj[v].append(cl)
    root=('v',min(V));parent={root:None};order=[root]
    for u in order:
        for v in adj[u]:
            if v==parent[u]:continue
            if v in parent:return None
            parent[v]=u;order.append(v)
    if len(order)!=len(V)+len(F):return None
    msg={}
    for u in reversed(order):
        kids=[v for v in adj[u] if parent.get(v)==u]
        if u[0]=='v':msg[u]=tuple(math.prod(msg[v][b] for v in kids) for b in (0,1))
        else:
            lit={abs(l):l>0 for l in F[u[1]]};pv=parent[u][1]
            total=math.prod(sum(msg[v]) for v in kids)
            unsat=math.prod(msg[v][int(not lit[v[1]])] for v in kids)
            msg[u]=tuple(total if bool(b)==lit[pv] else total-unsat for b in (0,1))
    return sum(msg[root]),len(order)

class Feedback(Solver):
 def __init__(self,tree,group):super().__init__('source');self.tree=tree;self.group=group
 def count(self,F):
    self.s['calls']+=1
    if self.s['calls']>200000:raise OverflowError
    if () in F:return 0
    if not F:return 1
    F=canon(F)
    if F in self.cache:self.s['hits']+=1;return self.cache[F]
    self.s['expanded']+=1;V=vs(F);unit=next((c[0] for c in F if len(c)==1),None)
    if unit is not None:
        G=restrict(F,unit);self.s['restrictions']+=1;ans=2**(len(V-vs(G))-1)*self.count(G)
    else:
        groups=split(F)
        if len(groups)>1:
            self.s['splits']+=1
            if self.group:
                g=Counter(canon(f) for f in groups);self.s['group_saved']+=len(groups)-len(g)
                ans=math.prod(self.count(f)**k for f,k in g.items())
            else:ans=math.prod(self.count(f) for f in groups)
        elif self.tree and sum(map(len,F))==len(V)+len(F)-1:
            out=tree_count(F);assert out is not None;ans,nodes=out;self.s['trees']+=1;self.s['tree_nodes']+=nodes
        else:
            freq=Counter(abs(l) for c in F for l in c);mid=(min(V)+max(V))/2
            v=min(V,key=lambda x:(-freq[x],abs(x-mid),x));ans=0
            for l in (v,-v):
                G=restrict(F,l);self.s['restrictions']+=1;ans+=2**(len(V-vs(G))-1)*self.count(G)
    self.cache[F]=ans;return ans

cases=json.loads((old/'formulas.json').read_text()); refs={r['case']:r for r in csv.DictReader((old/'results.csv').open())}
rows=[]
for x in cases:
    r=refs[x['case']];F=x['clauses'];n=x['n'];ref=int(r['reference'])
    for mode,tree,group in [('R01',False,False),('tree',True,False),('group',False,True),('both',True,True)]:
        s=Feedback(tree,group);t=time.perf_counter();val=s.solve(n,F);ms=(time.perf_counter()-t)*1000
        assert val==ref,(x['case'],mode,val,ref)
        rows.append(dict(case=x['case'],kind=r['kind'],n=n,mode=mode,count=val,ms=ms,**{k:s.s[k] for k in ['calls','expanded','restrictions','hits','splits','trees','tree_nodes','group_saved']}))
with (P/'feedback.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
for kind in ['historical','new','structured','all']:
    print(kind)
    for mode in ['R01','tree','group','both']:
        rr=[r for r in rows if r['mode']==mode and (kind=='all' or r['kind']==kind)];print(mode,len(rr),{k:round(sum(r[k] for r in rr),3) for k in ['calls','expanded','restrictions','ms','trees','tree_nodes','group_saved']})
for r in rows:
    if r['case'] in ['chain_1024','disjoint_1024'] and r['mode'] in ['R01','both']:print(r)
