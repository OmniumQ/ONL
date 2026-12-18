import csv,json,math,time
from collections import Counter
from pathlib import Path
P=Path(__file__).parent

def canon(F):return tuple(sorted(set(tuple(sorted(set(c))) for c in F if not any(-l in c for l in c))))
def cof(F,v,b):
    l=v if b else -v
    return canon(tuple(x for x in c if x!=-l) for c in F if l not in c)
def vs(F):return {abs(l) for c in F for l in c}
def pot(F):return sum(2.0**(3-len(c)) for c in F)
class DSU:
    def __init__(self,V):self.p={v:v for v in V};self.q={v:0 for v in V}
    def find(self,v):
        if self.p[v]!=v:
            r,b=self.find(self.p[v]);self.q[v]^=b;self.p[v]=r
        return self.p[v],self.q[v]
    def union(self,x,y,b):
        a,p=self.find(x);c,q=self.find(y)
        if a==c:return p^q==b,False
        if a>c:a,c=c,a;p,q=q,p
        self.p[c]=a;self.q[c]=p^q^b
        return True,True

def affine(F,V):
    D=DSU(V);cs=set(F);m=0
    for c in F:
        if len(c)!=2:continue
        a,b=c;opp=tuple(sorted((-a,-b)))
        if opp not in cs or c>opp:continue
        good,new=D.union(abs(a),abs(b),1^(a<0)^(b<0))
        if not good:return None,None,m
        m+=new
    if not m:return F,V,0
    def lit(l):
        r,b=D.find(abs(l));return -r if b^(l<0) else r
    return canon(tuple(lit(l) for l in c) for c in F),{D.find(v)[0] for v in V},m

def components(F):
    D=DSU(vs(F));out={}
    for c in F:
        for l in c[1:]:D.union(abs(c[0]),abs(l),0)
    for c in F:out.setdefault(D.find(abs(c[0]))[0],[]).append(c)
    return [tuple(v) for v in out.values()]

def width(F,order):
    pos={v:i for i,v in enumerate(order)};end=pos.copy();ev=[0]*(len(order)+1)
    for c in F:
        e=max(pos[abs(l)] for l in c)
        for l in c:end[abs(l)]=max(end[abs(l)],e)
    for v in order:
        if end[v]>pos[v]:ev[pos[v]]+=1;ev[end[v]]-=1
    s=m=0
    for e in ev:s+=e;m=max(s,m)
    return m

def count(F,n,mode,cap=20000):
    S=Counter();cache={};start=time.perf_counter();hy=mode!='baseline';onl=mode.startswith('onl'); normalized=mode.endswith('_cached')
    def wfa(F,order):
        mass={F:1};peak=1
        for v in order:
            nxt=Counter()
            for g,m in mass.items():
                for b in (0,1):
                    h=cof(g,v,b);S['transitions']+=1
                    if () not in h:nxt[h]+=m
            mass=nxt;peak=max(peak,len(mass))
            if len(mass)>256:return None
        S['wfa_peak']=max(S['wfa_peak'],peak);S['wfa_calls']+=1
        return mass.get((),0)
    def rec(F,V,depth=0):
        S['nodes']+=1
        if S['nodes']>cap or time.perf_counter()-start>0.5:raise OverflowError
        if () in F:return 0
        active=vs(F);factor=1<<len(V-active);V=active
        if not F:return factor
        key=F
        if normalized:
            ren={v:i+1 for i,v in enumerate(sorted(V))}
            key=canon(tuple(ren[abs(l)]*(1 if l>0 else -1) for l in c) for c in F)
        if key in cache:S['cache_hits']+=1;return factor*cache[key]
        while True:
            if () in F:cache[key]=0;return 0
            u=next((c[0] for c in F if len(c)==1),None)
            if u is not None:
                v=abs(u);V.remove(v);F=cof(F,v,int(u>0));S['units']+=1
            elif hy:
                F2,V2,m=affine(F,V);S['affine_merges']+=m
                if F2 is None:S['affine_conflicts']+=1;cache[key]=0;return 0
                if not m:break
                F,V=F2,V2
            else:break
        active=vs(F);mult=1<<len(V-active);V=active
        if not F:ans=mult
        elif hy and len(cs:=components(F))>1:
            S['splits']+=1;S['components']+=len(cs);ans=mult
            for g in cs:
                ans*=rec(g,vs(g),depth)
                if not ans:break
        else:
            ans=None
            if hy and len(V)>=8:
                order=sorted(V)
                if width(F,order)<=5:ans=wfa(F,order)
            if ans is None:
                cnt=Counter(abs(l) for c in F for l in c);cand=[]
                for v in sorted(cnt,key=lambda v:(-cnt[v],v))[:6 if onl else 1]:
                    c0,c1=cof(F,v,0),cof(F,v,1);S['cofactors']+=2
                    z0,z1=pot(c0),pot(c1);q=(z0-z1)/max(1,z0+z1);theta=7*depth/max(n,1)+.65*q
                    score=(z0+z1)*(1+.2*q*q)-abs(z0-z1)*abs(math.cos(theta)) if onl else 0
                    cand.append((score,v,c0,c1))
                _,v,c0,c1=min(cand,key=lambda a:(a[0],a[1]));S['branches']+=1
                ans=rec(c0,V-{v},depth+1)+rec(c1,V-{v},depth+1)
            ans*=mult
        cache[key]=ans;return factor*ans
    try:r=rec(F,set(range(1,n+1)));status='OK'
    except OverflowError:r=None;status='LIMIT'
    return dict(status=status,count=r,seconds=time.perf_counter()-start,**{k:S[k] for k in ('nodes','units','affine_merges','affine_conflicts','splits','components','cache_hits','branches','cofactors','wfa_calls','wfa_peak','transitions')})

if __name__=='__main__':
    cases=json.loads((P/'instances_original.json').read_text());original=len(cases)
    b=next(x for x in cases if x['family']=='random' and x['n']==8 and x['reference_count']>0)
    for k in (2,4,8,16):
        F=[];N=8*k;target=b['reference_count']**k
        for j in range(k):
            for c in b['clauses']:F.append(tuple((abs(l)+8*j)*(1 if l>0 else -1) for l in c))
        cases.append(dict(family='independent_3cnf',n=N,case=0,clauses=F,reference_count=target))
        G=[]
        for c in F:G.append(tuple(((-1 if abs(l)%2 else 1)*(1 if l>0 else -1))*(abs(l)+N) if abs(l)%3==0 else l for l in c))
        for v in range(1,N+1):
            w=v+N;G.extend([(-v,w),(v,-w)] if v%2==0 else [(v,w),(-v,-w)])
        cases.append(dict(family='signed_copy_3cnf',n=2*N,case=0,clauses=list(G),reference_count=target))
        G.extend([(-1,N+1),(1,-(N+1))]);cases.append(dict(family='signed_conflict',n=2*N,case=0,clauses=G,reference_count=0))
    rows=[]
    for i,x in enumerate(cases):
        F=canon(x['clauses']);n=x['n'];ref=x['reference_count']
        for mode in ('baseline','structural','onl','structural_cached','onl_cached'):
            a=count(F,n,mode);assert a['status']=='LIMIT' or a['count']==ref,(i,mode,a,ref)
            rows.append(dict(index=i,family=x['family'],n=n,case=x['case'],reference=ref,mode=mode,**a))
        if i%10==0:print(i,flush=True)
    with (P/'results.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
    (P/'instances.json').write_text(json.dumps(cases,indent=1))
    for group in ('original','extra','all'):
        for mode in ('baseline','structural','onl','structural_cached','onl_cached'):
            R=[r for r in rows if r['mode']==mode and (group=='all' or (r['index']<original)==(group=='original'))]
            print(group,mode,len(R),sum(r['status']=='OK' for r in R),{k:sum(r[k] for r in R) for k in ('nodes','branches','affine_merges','splits','wfa_calls','transitions','cofactors','seconds')},flush=True)
