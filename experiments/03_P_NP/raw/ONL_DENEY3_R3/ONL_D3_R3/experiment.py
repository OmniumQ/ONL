import csv, random, itertools, math
from collections import defaultdict, Counter
from pathlib import Path
P=Path(__file__).parent
rng=random.Random(20261206)

def canonical(f):
    return tuple(sorted(tuple(sorted(c)) for c in f))

def transition(f,v,x):
    yes=v if x else -v; no=-yes
    out=[]; e=0
    for c in f:
        if yes in c: continue
        c=tuple(l for l in c if l!=no)
        if not c: e+=1
        else: out.append(c)
    return tuple(sorted(out)),e

def dp(f,order):
    # state = residual multiset of clauses, value = exact coefficient histogram
    d={canonical(f):{0:1}}; widths=[1]
    for v in order:
        nd={}
        for r,h in d.items():
            for x in (0,1):
                s,e=transition(r,v,x)
                hh=nd.setdefault(s,defaultdict(int))
                for j,c in h.items(): hh[j+e]+=c
        d=nd; widths.append(len(d))
    assert set(d)=={()}
    return dict(d[()]),widths

def brute(f,n):
    h=Counter()
    for mask in range(1<<n):
        e=sum(not any(bool(mask & (1<<(abs(l)-1)))==(l>0) for l in c) for c in f)
        h[e]+=1
    return dict(h)

def minfill(f,n):
    g={i:set() for i in range(1,n+1)}
    for c in f:
        for a,b in itertools.combinations(map(abs,c),2): g[a].add(b);g[b].add(a)
    order=[]
    while g:
        v=min(g,key=lambda v:(sum(b not in g[a] for a,b in itertools.combinations(g[v],2)),len(g[v]),v))
        ns=list(g[v]);order.append(v)
        for a,b in itertools.combinations(ns,2):g[a].add(b);g[b].add(a)
        for a in ns:g[a].remove(v)
        del g[v]
    return order

def randf(n,m):
    return [tuple(v*rng.choice([-1,1]) for v in rng.sample(range(1,n+1),3)) for _ in range(m)]

def grid(L):
    return [(i*L+j+1,i*L+j+2) for i in range(L) for j in range(L-1)]+[(i*L+j+1,(i+1)*L+j+1) for i in range(L-1) for j in range(L)]

def run():
    rows=[]; profiles=[]
    def test(f,n,family,case,orders,ref=None):
        for name,o in orders:
            h,w=dp(f,o)
            assert sum(h.values())==1<<n
            if ref is not None: assert h==ref,(family,case,name)
            # exact scaled rational value at t=2^(-n-2)
            m=len(f); D=1<<((n+2)*m)
            num=sum(c*(1<<((n+2)*(m-j))) for j,c in h.items())
            assert num//D==h.get(0,0)
            rows.append([family,case,n,m,name,max(w),sum(w),h.get(0,0),ref is not None])
            profiles.append([family,case,name,' '.join(map(str,w))])
    for n in (8,10,12,14):
        for alpha in (3,4.26,5.5):
            for i in range(3):
                f=randf(n,round(alpha*n)); test(f,n,'random',f'{n}_{alpha}_{i}',[('natural',list(range(1,n+1))),('minfill',minfill(f,n))],brute(f,n))
    for r in (2,4,6,8,10,12):
        f=[c for i in range(1,r+1) for c in [(-i,r+i),(i,-(r+i))]]
        h={k:(1<<r)*math.comb(r,k) for k in range(r+1)}
        test(f,2*r,'equality',str(r),[('blocked',list(range(1,2*r+1))),('paired',[v for i in range(1,r+1) for v in (i,r+i)])],h)
    for L in (2,3,4,5):
        f=grid(L);n=L*L
        o=list(range(1,n+1)); c=sorted(o,key=lambda v:(((v-1)//L+(v-1)%L)%2,v))
        ref=brute(f,n) if L<=3 else None
        test(f,n,'grid',str(L),[('row',o),('checkerboard',c)],ref)
        assert rows[-1][7]==rows[-2][7]
    for fname,header,vals in [('results.csv',['family','case','n','m','order','peak_states','sum_states','sat_count','independent_histogram_check'],rows),('profiles.csv',['family','case','order','state_counts_by_step'],profiles)]:
        with (P/fname).open('w',newline='') as out:
            w=csv.writer(out);w.writerow(header);w.writerows(vals)
    print('rows',len(rows),'independent',sum(r[-1] for r in rows))
    for n in (8,10,12,14):
        for mode in ('natural','minfill'):
            a=[r[5] for r in rows if r[0]=='random' and r[2]==n and r[4]==mode]; print('random',n,mode, min(a),max(a),sum(a)/len(a))
    for r in rows:
        if r[0]!='random': print(r)
if __name__=='__main__':run()
