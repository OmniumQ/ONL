import csv, itertools, random
from collections import defaultdict, Counter
from experiment import randf, grid, brute, minfill, dp, P
import experiment

def energy_poly(f):
    d=defaultdict(int)
    for c in f:
        h={0:1}
        for l in c:
            v=1<<(abs(l)-1); z=defaultdict(int)
            for s,k in h.items():
                if l>0:z[s]+=k; z[s|v]-=k
                else:z[s|v]+=k
            h=z
        for s,k in h.items():d[s]+=k
    return tuple(sorted((s,k) for s,k in d.items() if s and k)),d[0]

def sub(p,v,x):
    d=defaultdict(int); bit=1<<(v-1)
    for s,k in p:
        if not s&bit:d[s]+=k
        elif x:d[s^bit]+=k
    return tuple(sorted((s,k) for s,k in d.items() if s and k)),d[0]

def semdp(f,order):
    p,c=energy_poly(f);d={p:{c:1}};w=[1]
    for v in order:
        nd={}
        for p,h in d.items():
            for x in (0,1):
                q,e=sub(p,v,x);hh=nd.setdefault(q,defaultdict(int))
                for j,k in h.items():hh[j+e]+=k
        d=nd;w.append(len(d))
    assert set(d)=={()}
    return dict(d[()]),w

def gridref(L):
    # transfer-matrix histogram, row states with horizontal and vertical clause violations
    S=range(1<<L);mask=(1<<L)-1
    hor={x:(((~x)&mask)&(((~x)&mask)>>1)).bit_count() for x in S}
    d={x:{hor[x]:1} for x in S}
    for _ in range(1,L):
        nd={x:defaultdict(int) for x in S}
        for x,y in itertools.product(S,S):
            k=hor[y]+((~(x|y))&mask).bit_count()
            for j,c in d[x].items():nd[y][j+k]+=c
        d=nd
    h=Counter()
    for a in d.values():h.update(a)
    return dict(h)

def run():
    rows=[];experiment.rng=random.Random(20261206)
    for n in (8,10,12,14):
        for a in (3,4.26,5.5):
            for i in range(3):
                f=randf(n,round(a*n)); ref=brute(f,n)
                for name,o in [('natural',list(range(1,n+1))),('minfill',minfill(f,n))]:
                    h,w=dp(f,o);h2,w2=semdp(f,o);assert h==h2==ref
                    rows.append(['random',f'{n}_{a}_{i}',n,name,max(w),max(w2),sum(w),sum(w2),h.get(0,0)])
    for L in (2,3,4,5):
        n=L*L;f=grid(L);ref=gridref(L);o=list(range(1,n+1));c=sorted(o,key=lambda v:(((v-1)//L+(v-1)%L)%2,v))
        for name,order in [('row',o),('checkerboard',c)]:
            h,w=dp(f,order);h2,w2=semdp(f,order);assert h==h2==ref
            rows.append(['grid',str(L),n,name,max(w),max(w2),sum(w),sum(w2),h.get(0,0)])
    # exact energy cancellation: (x or y) and (!x or y) together equal violation of y
    f=[(1,2),(-1,2)]; h,w=dp(f,[1,2]);h2,w2=semdp(f,[1,2]);assert h==h2=={0:2,1:2}
    # stronger example: opposite signs with auxiliary varying residual syntax but same energy polynomial
    f=[(1,2),(-1,2,3),(-1,2,-3)]
    h,w=dp(f,[1,2,3]);h2,w2=semdp(f,[1,2,3]);assert h==h2==brute(f,3)
    rows.append(['identity','split_clause',3,'natural',max(w),max(w2),sum(w),sum(w2),h.get(0,0)])
    with (P/'semantic.csv').open('w',newline='') as o:
        wr=csv.writer(o);wr.writerow(['family','case','n','order','syntactic_peak','semantic_peak','syntactic_total','semantic_total','sat_count']);wr.writerows(rows)
    print('semantic',len(rows),'strict peak reductions',sum(r[5]<r[4] for r in rows),'strict total reductions',sum(r[7]<r[6] for r in rows))
    for n in (8,10,12,14):
        rr=[r for r in rows if r[0]=='random' and r[2]==n];print(n,'peak mean syntactic',sum(r[4] for r in rr)/len(rr),'semantic',sum(r[5] for r in rr)/len(rr),'max',max(r[5] for r in rr))
    for r in rows:
        if r[0]!='random':print(r)
if __name__=='__main__':run()
