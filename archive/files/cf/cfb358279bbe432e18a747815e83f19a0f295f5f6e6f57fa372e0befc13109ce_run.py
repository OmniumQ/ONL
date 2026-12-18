import random, math, csv, time, json
from pathlib import Path
from collections import Counter
P=Path(__file__).parent

def canon(F):
    return tuple(sorted(set(tuple(sorted(set(c))) for c in F if not any(-l in c for l in c))))
def cof(F,v,b):
    l=v if b else -v
    return canon(tuple(x for x in c if x!=-l) for c in F if l not in c)
def ok(F,x):return all(any(x.get(abs(l),0)==int(l>0) for l in c) for c in F)
def count_brute(F,n):return sum(ok(F,{i+1:(x>>i)&1 for i in range(n)}) for x in range(1<<n))
def units(F):
    a={}
    while True:
        if () in F:return F,a
        u=next((c[0] for c in F if len(c)==1),None)
        if u is None:return F,a
        a[abs(u)]=int(u>0);F=cof(F,abs(u),int(u>0))
def potential(F):return sum(1<<(3-len(c)) for c in F)
def greedy_witness(F):
    a={}
    while F:
        assert () not in F
        v=min(abs(l) for c in F for l in c);a0,a1=cof(F,v,0),cof(F,v,1)
        b=int(potential(a1)<potential(a0));a[v]=b;F=(a0,a1)[b]
    return a

def solve(F,mode,cap=20000):
    dead=set();nodes=0;evals=0;shortcuts=0;qmax=0;start=time.perf_counter()
    n=max((abs(l) for c in F for l in c),default=1)
    def rec(F,depth):
        nonlocal nodes,evals,shortcuts,qmax
        nodes+=1
        if nodes>cap:raise OverflowError
        F,a=units(F)
        if () in F:return None
        if not F:return a
        if F in dead:return None
        if potential(F)<8:
            shortcuts+=1;return a|greedy_witness(F)
        cnt=Counter(abs(l) for c in F for l in c)
        vs=sorted(cnt,key=lambda v:(-cnt[v],v))[:6]
        if mode=='occ':
            v=vs[0]; c=[cof(F,v,b) for b in (0,1)];evals+=2
        else:
            choices=[]
            for v in vs:
                c=[cof(F,v,b) for b in (0,1)];evals+=2
                z=[potential(g) for g in c];q=(z[0]-z[1])/max(1,z[0]+z[1]);theta=7*depth/max(1,n)+.65*q
                score=sum(z) if mode=='look' else sum(z)*(1+.2*q*q)-abs(z[0]-z[1])*abs(math.cos(theta))
                choices.append((score,v,c,q))
            _,v,c,q=min(choices,key=lambda z:(z[0],z[1]));qmax=max(qmax,abs(q))
        for b in sorted((0,1),key=lambda b:(potential(c[b]),b)):
            w=rec(c[b],depth+1)
            if w is not None:return a|{v:b}|w
        dead.add(F);return None
    try:
        w=rec(F,0);res='SAT' if w is not None else 'UNSAT'
    except OverflowError:w=None;res='LIMIT'
    if w is not None:assert ok(F,w)
    return dict(result=res,nodes=nodes,cofactors=evals,shortcuts=shortcuts,max_abs_q=qmax,seconds=time.perf_counter()-start,witness=json.dumps(w,sort_keys=True) if w is not None else '')

def frontier_order(F,n):
    rem=set(range(1,n+1));done=set();scopes=[set(map(abs,c)) for c in F];out=[]
    while rem:
        def score(v):
            A=done|{v};B=rem-{v};boundary=set().union(*(c&A for c in scopes if c&B))
            return len(boundary),v
        v=min(rem,key=score);out.append(v);done.add(v);rem.remove(v)
    return out

def compile_wfa(F,order,cap=4096):
    start=time.perf_counter();layers=[{F:0}];edges=[];mass={F:1};peak=1;trans=0
    for v in order:
        nxt={};edge=[];nm=Counter()
        for g,i in layers[-1].items():
            pair=[]
            for b in (0,1):
                h=cof(g,v,b);trans+=1
                if () in h:h=((),)
                if h not in nxt:nxt[h]=len(nxt)
                pair.append(nxt[h]);nm[h]+=mass[g]
                if len(nxt)>cap:return dict(status='LIMIT',count='',peak=max(peak,len(nxt)),states=sum(map(len,layers)),min_states='',transitions=trans,seconds=time.perf_counter()-start)
            edge.append(tuple(pair))
        layers.append(nxt);edges.append(edge);mass=nm;peak=max(peak,len(nxt))
    assert all(g in ((),((),)) for g in mass)
    sig=[int(g==()) for g in layers[-1]];minimum=len(set(sig))
    for edge in reversed(edges):
        seen={};s=[]
        for a,b in edge:
            key=(sig[a],sig[b]);s.append(seen.setdefault(key,len(seen)))
        sig=s;minimum+=len(seen)
    return dict(status='OK',count=mass.get((),0),peak=peak,states=sum(map(len,layers)),min_states=minimum,transitions=trans,seconds=time.perf_counter()-start)

def save(name,rows):
    with (P/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
rng=random.Random(20261206);cases=[]
for n in (6,8,10,12,14):
    for j in range(8):
        F=canon(tuple(v*rng.choice((-1,1)) for v in rng.sample(range(1,n+1),3)) for _ in range(round(4.26*n)))
        cases.append(('random',n,j,F,count_brute(F,n)))
for n in (8,12,16,32,64,128):
    F=canon(c for v in range(1,n) for c in ((-v,v+1),(v,-v-1)))
    cases.append(('equality_chain',n,0,F,2))
    cases.append(('contradiction_chain',n,0,canon(list(F)+[(1,),(-n,)]),0))
    F=canon(c for v in range(1,n//2+1) for c in ((-v,v+n//2),(v,-v-n//2)))
    cases.append(('paired_equality',n,0,F,2**(n//2)))
    a,b=0,1
    for _ in range(n+2):a,b=b,a+b
    F=canon((v,v+1) for v in range(1,n));cases.append(('path',n,0,F,a))
rows=[];wfa=[]
for fam,n,j,F,count in cases:
    ref='SAT' if count else 'UNSAT'
    for mode in ('occ','look','onl'):
        r=solve(F,mode);assert r['result'] in (ref,'LIMIT');rows.append(dict(family=fam,n=n,case=j,reference=ref,mode=mode,**r))
    for name in ('natural','frontier'):
        t=time.perf_counter();order=list(range(1,n+1)) if name=='natural' else frontier_order(F,n);order_seconds=time.perf_counter()-t
        r=compile_wfa(F,order);assert r['status']=='LIMIT' or r['count']==count;wfa.append(dict(family=fam,n=n,case=j,reference_count=count,order=name,order_seconds=order_seconds,**r))
    print(fam,n,j,flush=True)
save('decision.csv',rows);save('automata.csv',wfa)
(P/'instances.json').write_text(json.dumps([dict(family=f,n=n,case=j,clauses=F,reference_count=c) for f,n,j,F,c in cases],indent=1))
for mode in ('occ','look','onl'):
    r=[x for x in rows if x['mode']==mode];print(mode,len(r),sum(x['nodes'] for x in r),sum(x['cofactors'] for x in r),sum(x['seconds'] for x in r),sum(x['shortcuts'] for x in r))
for mode in ('natural','frontier'):
    r=[x for x in wfa if x['order']==mode];print(mode,len(r),sum(x['status']=='OK' for x in r),sum(x['transitions'] for x in r),sum(x['seconds']+x['order_seconds'] for x in r))
