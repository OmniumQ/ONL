import itertools, random, csv
from pathlib import Path
# F2 Boolean quotient: monomial encoded by bitmask; polynomial by set of monomials.
ONE={0}; ZERO=set(); CAP=4096
class Limit(Exception):pass
def mul(a,b,cap=CAP):
    out=set()
    for x in a:
        for y in b:
            z=x|y
            if z in out:out.remove(z)
            else:out.add(z)
            if len(out)>cap:raise Limit
    return out
def scope(a):
    z=0
    for x in a:z|=x
    return z
def cof(a,v,b):
    out=set()
    for x in a:
        if not b and x&v:continue
        y=x&~v
        if y in out:out.remove(y)
        else:out.add(y)
    return out
def clause(c):
    # unsatisfied indicator: positive literal -> (1+x); negative -> x
    u=ONE
    for l in c:
        v=1<<(abs(l)-1);u=mul(u,{0,v} if l>0 else {v})
    return ONE^u
def solve(F,n,order=None,cap=CAP):
    P=[clause(c) for c in F]; peak=max(map(len,P),default=0); done=0
    if any(not p for p in P):return 'UNSAT',peak,done
    P=[p for p in P if p!=ONE]
    try:
        for step in range(n):
            U=0
            for p in P:U|=scope(p)
            if not U:return 'SAT',peak,done
            def score(v):
                s=0;k=0
                for p in P:
                    w=scope(p)
                    if w&v:s|=w;k+=len(p)
                return (s.bit_count(),k,v)
            v=(1<<order[step]) if order is not None else min((1<<j for j in range(n) if U>>j&1),key=score)
            bucket=[p for p in P if scope(p)&v]
            P=[p for p in P if not scope(p)&v]
            if not bucket:continue
            a,b=ONE,ONE
            for p in bucket:
                a=mul(a,cof(p,v,0),cap);b=mul(b,cof(p,v,1),cap)
                peak=max(peak,len(a),len(b))
            r=a^b^mul(a,b,cap);peak=max(peak,len(r))
            if len(r)>cap:raise Limit
            done+=1
            if not r:return 'UNSAT',peak,done
            if r!=ONE:P.append(r)
        return 'SAT' if all(p==ONE for p in P) else 'UNRESOLVED',peak,done
    except Limit:return 'LIMIT',peak,done
def brute(F,n):
    return 'SAT' if any(all(any(bool(x>>(abs(l)-1)&1)==(l>0) for l in c) for c in F) for x in range(1<<n)) else 'UNSAT'
rng=random.Random(20261206); rows=[]
for n in (6,8,10,12,14):
    for idx in range(12):
        F=[tuple(v*rng.choice((-1,1)) for v in rng.sample(range(1,n+1),3)) for _ in range(round(4.26*n))]
        ref=brute(F,n); a,peak,done=solve(F,n);rows.append(('random',n,idx,ref,a,peak,done))
for r in (2,4,6,8,12,16,24,32):
    F=[(-1,-i) for i in range(2,r+2)]+[(1,-i) for i in range(r+2,2*r+2)]
    # x=0 or x=1 selects one independent all-negative group
    for name,order in [('star_pivot_first',list(range(2*r+1))),('star_adaptive',None)]:
        a,peak,done=solve(F,2*r+1,order);rows.append((name,2*r+1,r,'SAT',a,peak,done))
# Complementary binary clauses imply a parity relation. Collapse with parity DSU.
def collapse(F,n):
    parent=list(range(n));par=[0]*n
    def find(a):
        if parent[a]!=a:
            r,t=find(parent[a]);par[a]^=t;parent[a]=r
        return parent[a],par[a]
    def union(a,b,v):
        ra,pa=find(a);rb,pb=find(b)
        if ra==rb:return (pa^pb)==v
        parent[ra]=rb;par[ra]=pa^pb^v;return True
    pairs={frozenset(c) for c in F if len(c)==2 and abs(c[0])!=abs(c[1])}
    for c in pairs:
        if frozenset(-x for x in c) in pairs:
            a,b=sorted(c,key=abs)
            if not union(abs(a)-1,abs(b)-1, int((a>0)==(b>0))):return None
    out=set()
    for c in F:
        cc=set()
        for l in c:
            root,t=find(abs(l)-1);positive=(l>0)^bool(t);cc.add((root+1)*(1 if positive else -1))
        if any(-l in cc for l in cc):continue
        out.add(tuple(sorted(cc)))
    return sorted(out)
for n in (5,9,12,13,14,16,20,32):
    F=[c for i in range(1,n+1) for j in range(i+1,n+1) for c in ((-i,j),(i,-j))]
    for name,ff in [('equality_raw',F),('equality_affine',collapse(F,n))]:
        a,peak,done=solve(ff,n);rows.append((name,n,0,'SAT',a,peak,done))
# random tests of affine preprocessing, including contradictory parity relations
for idx in range(40):
    n=10; F=[tuple(v*rng.choice((-1,1)) for v in rng.sample(range(1,n+1),3)) for _ in range(18)]
    for _ in range(4):
        a,b=rng.sample(range(1,n+1),2);b*=rng.choice((-1,1));F.extend([(-a,b),(a,-b)])
    ref=brute(F,n);ff=collapse(F,n)
    a,peak,done=('UNSAT',0,0) if ff is None else solve(ff,n)
    rows.append(('mixed_affine',n,idx,ref,a,peak,done))
path=Path(__file__).parent/'results.csv'
with path.open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['family','n','case','reference','result','peak_completed_monomials','eliminations']);w.writerows(rows)
for n in (6,8,10,12,14):
    q=[x for x in rows if x[0]=='random' and x[1]==n];print(n,len(q),sum(x[3]==x[4] for x in q),sum(x[4]=='LIMIT' for x in q),max(x[5] for x in q),sum(x[3]=='SAT' for x in q))
for row in rows[60:92]:print(row)
print("mixed",sum(x[3]==x[4] for x in rows[92:]),len(rows[92:]))
assert all(x[3]==x[4] or x[4]=='LIMIT' for x in rows)
