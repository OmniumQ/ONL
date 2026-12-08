import csv,json,random,time,statistics,itertools,platform,math
from pathlib import Path
import numpy as np
from onl_sort import *
P=Path(__file__).parent
rng=random.Random(271828)
X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]],complex);Z=np.diag([1,-1]);psi=[(1,0),(0,1),(1,1),(1,-1),(1,1j),(1,-1j)]
for s,u in enumerate(psi):
    u=np.array(u,complex);norm=np.vdot(u,u)
    vals=tuple(round(float((np.vdot(u,A@u)/norm).real)) for A in (X,Y,(X@Y-Y@X)/(2j)))
    assert vals==BLOCH[s] and np.allclose(X@Y,1j*Z) and np.allclose(Y@X,-1j*Z)

def ref(rows,t):
    sites=list(set(r.v for r in rows));labels={}
    for v in sites:
        seen={v};stack=[v]
        while stack:
            a=stack.pop()
            for b in sites:
                if b not in seen and sum(abs(x-y) for x,y in zip(a,b))==1:seen.add(b);stack.append(b)
        labels[v]=min(seen)
    def key(i):
        r=rows[i];p,q=r.p,r.q;prod=np.convolve(p,q)+np.convolve(q,q)
        coeff=tuple(sum(int(prod[j])*math.comb(j,k)*t**(j-k) for j in range(k,5)) for k in range(3))
        a,b,c=p;v=r.v;u=np.array(psi[r.state],complex)
        qs=tuple(round(float((np.vdot(u,A@u)/np.vdot(u,u)).real)) for A in (X,Y,(X@Y-Y@X)/(2j)))
        return (a+b*t+c*t*t,(b+2*c*t,c),coeff,(sum(x*x for x in v),-v[0]**2+sum(x*x for x in v[1:])),(labels[v],v),qs,i)
    return sorted(range(len(rows)),key=key)
pool=[Source((0,0,0),(0,0,0),(0,0),0),Source((0,1,0),(1,0,0),(0,1),1),Source((0,-1,0),(0,1,0),(1,0),2),Source((0,0,1),(0,0,0),(0,0),3),Source((0,0,0),(0,0,0),(0,0),4),Source((0,0,0),(1,0,0),(0,0),5)]
checks=diff=0;stage=[0]*6
for n in range(5):
    for rows in itertools.product(pool,repeat=n):
        for t in (-1,0,1):
            m=Model(rows,t);a=m.sort();assert a==ref(rows,t)==Model(rows,t).eager()==Model(rows,t).lazy_comparator();assert sorted(a)==list(range(n))
            diff+=a!=sorted(range(n),key=lambda i:jet(rows[i].p,t)[0]);checks+=1;stage=[x+y for x,y in zip(stage,m.calls)]
geometry=0
for d,t in itertools.product((2,4,8,16),range(30)):
    v=tuple(rng.randint(-5,5) for _ in range(d));w=(v[0],)+tuple(-x for x in reversed(v[1:]));assert Model([Source((0,0,0),(0,0,0),v,0)],0).key(0,3)==Model([Source((0,0,0),(0,0,0),w,0)],0).key(0,3);geometry+=1
balance=nonzero=0
for a,b,t in itertools.product(pool,pool,(-1,0,1)):
    p,q=jet(a.p,t),jet(b.p,t);s=tuple(x-y for x,y in zip(p,q))
    if p[0]==q[0]:assert s[0]==0;balance+=1;nonzero+=any(s)
network=((0,1),(2,3),(0,2),(1,3),(1,2))
def forward(keys,flags):
    x=list(keys);f=list(flags)
    for k,(i,j) in enumerate(network):
        f[k]^=int(x[i]>x[j])
        if f[k]:x[i],x[j]=x[j],x[i]
    return tuple(x),tuple(f)
def reverse(keys,flags):
    x=list(keys);f=list(flags)
    for k,(i,j) in reversed(list(enumerate(network))):
        if f[k]:x[i],x[j]=x[j],x[i]
        f[k]^=int(x[i]>x[j])
    return tuple(x),tuple(f)
basis=list(itertools.product(range(4),repeat=4));states=[(x,f) for x in basis for f in itertools.product(range(2),repeat=5)];lookup={x:i for i,x in enumerate(states)}
perm=np.array([lookup[forward(*x)] for x in states]);assert len(set(perm))==len(states)
for x in states:assert reverse(*forward(*x))==x
for x in basis:assert forward(x,(0,)*5)[0]==tuple(sorted(x))
encoded=0
for rows in itertools.product(pool,repeat=4):
    ranks=ref(rows,0);code={i:r for r,i in enumerate(ranks)};out,_=forward(tuple(code[i] for i in range(4)),(0,)*5);assert tuple(ranks[k] for k in out)==tuple(ranks);encoded+=1
maxerr=0.
for seed in range(8):
    g=np.random.default_rng(seed);v=g.normal(size=len(states))+1j*g.normal(size=len(states));v/=np.linalg.norm(v);w=np.empty_like(v);w[perm]=v;maxerr=max(maxerr,float(np.linalg.norm(w[perm]-v)),abs(float(np.linalg.norm(w))-1))
print('Exact checks and quantum completed',checks,encoded,flush=True)
def data(n,d,kind):
    r=random.Random(n*103+d*17+len(kind));rows=[]
    for i in range(n):
        p=(i,0,0) if kind=='unique' else (i//4,r.randrange(2),0) if kind=='mixed' else (0,0,0)
        q=(r.randrange(4),r.randrange(3),r.randrange(2)) if kind!='equal' else (0,0,0);v=tuple(r.randrange(-3,4) for _ in range(d)) if kind!='equal' else (0,)*d
        rows.append(Source(p,q,v,r.randrange(6) if kind!='equal' else 0))
    r.shuffle(rows);return rows
records=[]
for n,d,kind,t in itertools.product((128,1024,8192),(2,8),('unique','mixed','null','equal'),(-1,0,1)):
    rows=data(n,d,kind);answers={};times={};counts={};tops={}
    for method in ('eager','lazy_comparator','sort'):
        elapsed=[]
        for _ in range(3):
            start=time.perf_counter_ns();m=Model(rows,t);a=getattr(m,method)();elapsed.append((time.perf_counter_ns()-start)/1e6)
        answers[method]=a;times[method]=statistics.median(elapsed);counts[method]=sum(m.calls);tops[method]=m.topology_builds
        if method=='sort':by_stage=m.calls
    assert answers['eager']==answers['lazy_comparator']==answers['sort']
    records.append(dict(n=n,d=d,kind=kind,t=t,**{f'{k}_ms':v for k,v in times.items()},**{f'{k}_keys':v for k,v in counts.items()},**{f'{k}_topology':v for k,v in tops.items()},**{f'R_stage_{i}':v for i,v in enumerate(by_stage)}))
with (P/'benchmark.csv').open('w') as f:
    w=csv.DictWriter(f,fieldnames=records[0]);w.writeheader();w.writerows(records)
summary=dict(exhaustive=checks,changed_scalar_order=diff,exhaustive_stage_calls=stage,geometry=geometry,balanced_pairs=balance,nonzero_null_pairs=nonzero,pauli=6,quantum_basis_all_flags=len(states),quantum_sorted_inputs=len(basis),quantum_onl_rank_encodings=encoded,quantum_superpositions=8,quantum_max_error=maxerr,benchmark_cases=len(records),python=platform.python_version(),numpy=np.__version__,benchmark_total_records=sum(x['n'] for x in records))
for k in ('eager','lazy_comparator'):
    ratios=[x[f'{k}_ms']/x['sort_ms'] for x in records];summary[k+'_comparison']={'wins':sum(v>1 for v in ratios),'median_speedup':statistics.median(ratios),'min':min(ratios),'max':max(ratios),'total_keys':sum(x[f'{k}_keys'] for x in records)}
summary['onl_total_keys']=sum(x['sort_keys'] for x in records)
summary['by_kind']={k:{'median_eager_speedup':statistics.median(x['eager_ms']/x['sort_ms'] for x in records if x['kind']==k),'median_lazy_speedup':statistics.median(x['lazy_comparator_ms']/x['sort_ms'] for x in records if x['kind']==k),'eager_keys':sum(x['eager_keys'] for x in records if x['kind']==k),'onl_keys':sum(x['sort_keys'] for x in records if x['kind']==k)} for k in ('unique','mixed','null','equal')}
(P/'results.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2))
