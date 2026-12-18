import itertools, json, csv, math
from pathlib import Path
import numpy as np
D=Path(__file__).resolve().parent

def support(n,F):
    factors=[]
    for clause in F:
        scope=tuple(sorted({i for i,s in clause})); pos={v:k for k,v in enumerate(scope)}
        vals=[1<<int(all(((a>>pos[i])&1)!=s for i,s in clause)) for a in range(1<<len(scope))]
        factors.append((scope,vals))
    rem=set(range(n)); width=0; peak=1; ops=0
    def convolve(a,b):
        if a.bit_count()>b.bit_count():a,b=b,a
        out=0
        while a:
            l=a&-a; out|=b<<(l.bit_length()-1);a^=l
        return out
    while rem:
        # min-neighbor ordering; deterministic tie by variable index
        v=min(rem,key=lambda v:(len(set().union(*(set(s) for s,_ in factors if v in s))-{v}),v))
        rem.remove(v); local=[f for f in factors if v in f[0]]
        if not local:continue
        factors=[f for f in factors if v not in f[0]]
        scope=tuple(sorted(set().union(*(set(s) for s,_ in local))-{v}));width=max(width,len(scope));peak=max(peak,1<<len(scope))
        pos={i:k for k,i in enumerate(scope)}
        projections=[[(j, -1 if i==v else pos[i]) for j,i in enumerate(s)] for s,_ in local]
        vals=[]
        for a in range(1<<len(scope)):
            union=0
            for b in (0,1):
                val=1
                for proj,(_,table) in zip(projections,local):
                    idx=sum((b if k==-1 else (a>>k)&1)<<j for j,k in proj)
                    val=convolve(val,table[idx]);ops+=1
                union|=val
            vals.append(union)
        factors.append((scope,vals))
    out=1
    for s,vals in factors:
        assert not s;out=convolve(out,vals[0])
    return [j for j in range(out.bit_length()) if (out>>j)&1],width,peak,ops

def hist(n,F):
    x=(np.arange(1<<n,dtype=np.int64)[:,None]>>np.arange(n))&1
    e=np.zeros(len(x),dtype=np.int64)
    for C in F:
        bad=np.ones(len(x),dtype=bool)
        for i,s in C:bad&=x[:,i]!=s
        e+=bad
    return np.bincount(e,minlength=len(F)+1).tolist()

def rank_mod(a,p):
    a=[list(row) for row in a]; nr=len(a);nc=len(a[0]);r=0
    for col in range(nc):
        pivot=next((i for i in range(r,nr) if a[i][col]%p),None)
        if pivot is None:continue
        a[r],a[pivot]=a[pivot],a[r];u=pow(a[r][col],-1,p)
        a[r]=[(z*u)%p for z in a[r]]
        for i in range(r+1,nr):
            z=a[i][col]%p
            if z:a[i][col:]=[(x-z*y)%p for x,y in zip(a[i][col:],a[r][col:])]
        r+=1
        if r==nr:break
    return r

def hankel(S,m,p=65537):
    assert p>m
    # d=max(S)+1 enough after computing support; rank over F_p exact because V full column rank
    d=max(S)+1
    mu=[sum(pow(j,k,p) for j in S)%p for k in range(2*d)]
    return rank_mod([[mu[i+j] for j in range(d)] for i in range(d)],p),rank_mod([[mu[i+j+1] for j in range(d)] for i in range(d)],p)

def local_moments(n,F,kmax=3):
    sums=[1<<n]
    for k in range(1,kmax+1):
        s=0
        for subset in itertools.combinations(F,k):
            a={};valid=True
            for C in subset:
                for v,b in C:
                    if v in a and a[v]!=b:valid=False;break
                    a[v]=b
                if not valid:break
            if valid:s+=1<<(n-len(a))
        sums.append(s)
    return [sums[0],sums[1],sums[1]+2*sums[2],sums[1]+6*sums[2]+6*sums[3]]

def ring(r,odd):
    F=[]
    for i in range(r):
        j=(i+1)%r;b=int(odd and i==r-1)
        for v in (0,1):
            w=v^(1-b)
            for z in (0,1):F.append([(i,1-v),(j,1-w),(r,z)])
    return F

if __name__=='__main__':
    cases=json.loads((D/'instances_R4.json').read_text())['cases'];rows=[]
    for name,n,F in cases:
        S,w,peak,ops=support(n,F);g=hist(n,F);ref=[j for j,v in enumerate(g) if v];rg,rh=hankel(S,len(F));mu=local_moments(n,F);exact=[sum(v*j**k for j,v in enumerate(g)) for k in range(4)]
        assert S==ref and rg==len(S) and rh==len(S)-int(0 in S) and mu==exact
        rows.append([name,n,len(F),w,peak,ops,len(S),rg,rh,rg-rh,g[0],True,True])
    with (D/'replay.csv').open('w') as f:
        wr=csv.writer(f);wr.writerow(['case','n','m','width','max_table_rows','factor_products','support_size','rank','shifted_rank','difference','reference_solutions','support_match','first_four_moments_match']);wr.writerows(rows)
    large=[]
    for n in (20,50,100,200,500):
        F=[[(i,1),(i+1,1),(i+2,1)] for i in range(n-2)];S,w,peak,ops=support(n,F);assert S==list(range(n-1))
        large.append(['chain',n,len(F),w,peak,ops,len(S),int(0 in S),True])
    for r in (10,20,50,100,200):
        for odd in (0,1):
            F=ring(r,odd);S,w,peak,ops=support(r+1,F);assert S==list(range(odd,r+1,2))
            large.append([f'xor-{odd}',r+1,len(F),w,peak,ops,len(S),int(0 in S),True])
    with (D/'structured.csv').open('w') as f:
        wr=csv.writer(f);wr.writerow(['case','n','m','width','max_table_rows','factor_products','support_size','rank_difference','analytic_match']);wr.writerows(large)
    print('replay',len(rows),'SAT',sum(r[9] for r in rows),'width range',min(r[3] for r in rows),max(r[3] for r in rows));print('large',large)
    for n in (6,8,10,12):
        rr=[r for r in rows if r[1]==n and r[0].startswith('random')];print(n,'width min max',min(r[3] for r in rr),max(r[3] for r in rr),'peak',max(r[4] for r in rr))
