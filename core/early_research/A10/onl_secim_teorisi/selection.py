import csv, json, random, itertools, statistics
from pathlib import Path
from fractions import Fraction
from collections import Counter
P=Path(__file__).parent
D=12; SCALE=10**D; STEPS=(1,2,4,8,12)
rng=random.Random(20261205)
def bounds(x,p):
    q=10**(D-p); l=x//q*q
    return l, (x+q-1)//q*q
# Exact integer interval oracle; work is summed requested fractional digits, no reuse.
def select(costs):
    active=list(range(len(costs))); work=0; queries=0
    for p in STEPS:
        bd={i:bounds(costs[i],p) for i in active}; work+=p*len(active); queries+=len(active)
        u=min(v[1] for v in bd.values()); active=[i for i in active if bd[i][0]<=u]
        if len(active)==1 or p==D: return active,work,queries,p
    raise AssertionError
rows=[]
for t in range(1000):
    typ=['wide','near','tie','all_near'][t%4]; n=8
    base=rng.randrange(0,SCALE)
    if typ=='wide': c=[base]+[base+rng.randrange(SCALE//100,SCALE) for _ in range(n-1)]
    elif typ=='near': c=[base,base+10**rng.randrange(0,9)]+[base+rng.randrange(SCALE//100,SCALE) for _ in range(n-2)]
    elif typ=='tie': c=[base,base]+[base+rng.randrange(SCALE//100,SCALE) for _ in range(n-2)]
    else: c=[base+rng.randrange(0,100) for _ in range(n)]
    rng.shuffle(c); truth=[i for i,v in enumerate(c) if v==min(c)]
    ans,work,q,p=select(c); assert ans==truth
    rows.append(dict(trial=t,kind=typ,correct=ans==truth,work=work,fixed=n*D,queries=q,final_precision=p,ties=len(truth)))
def dp(c,sw):
    m=len(c[0]); v=list(c[0]); paths=[(j,) for j in range(m)]
    for row in c[1:]:
        pairs=[min((v[i]+sw[i][j]+row[j], paths[i]+(j,)) for i in range(m)) for j in range(m)]
        v,paths=map(list,zip(*pairs))
    return min(zip(v,paths))
def total(c,sw,path): return sum(c[t][j] for t,j in enumerate(path))+sum(sw[i][j] for i,j in zip(path,path[1:]))
paths=[]
for t in range(200):
    m=3; h=6; sw=[[0 if i==j else SCALE//5 for j in range(m)] for i in range(m)]
    typ=['stable','switching','near'][t%3]
    c=[]
    for k in range(h):
        if typ=='stable': row=[rng.randrange(0,SCALE//10),rng.randrange(SCALE//2,SCALE),rng.randrange(SCALE//2,SCALE)]
        elif typ=='switching': row=[rng.randrange(0,SCALE//10) if i==k//2 else rng.randrange(SCALE//2,SCALE) for i in range(m)]
        else:
            base=rng.randrange(0,SCALE); row=[base+rng.randrange(100) for i in range(m)]
        c.append(row)
    opt,pstar=dp(c,sw); exhaustive=min(total(c,sw,p) for p in itertools.product(range(m),repeat=h)); assert opt==exhaustive
    work=0; tol=10**6 # 1e-6 absolute normalized objective
    for p in STEPS:
        b=[[bounds(x,p) for x in row] for row in c]; work+=m*h*p
        l,_=dp([[x[0] for x in row] for row in b],sw)
        u,chosen=dp([[x[1] for x in row] for row in b],sw)
        if u-l<=tol: break
    val=total(c,sw,chosen); assert l<=opt<=val<=u and val-opt<=tol
    fixed=min(sum(row[j] for row in c) for j in range(m)); greedy=tuple(min(range(m),key=lambda j:row[j]) for row in c)
    paths.append(dict(trial=t,kind=typ,optimal=opt/SCALE,chosen=val/SCALE,fixed=fixed/SCALE,greedy=total(c,sw,greedy)/SCALE,gap=(u-l)/SCALE,regret=(val-opt)/SCALE,work=work,uniform=m*h*D,final_precision=p))
# 100 prior domain rows: applicability mapping, not 100 new algorithm benchmarks.
with open(P/'replay/results.csv',encoding='utf-8-sig') as f: prior=list(csv.DictReader(f))
assert len(prior)==100
for row in prior:
    k=row['sinif']; row['yeni_operator_denetimi']={'D':'T1: uygun izomorfizm/degismezlik; maliyet modeli yok','B':'T3/T4: bilgi kaybi, hata siniri veya metrik ayrimi; alan bazli performans olculmedi','M':'T2/T3/T5: aday model secimi icin kayip ve gecis maliyeti gerekli; eski parametre degisimi yeni secim deneyi degil'}[k]
    row['kapsam']='onceki temsil ornegi yeniden calistirildi; yeni alan-bazli secici performansi acik'
def save(name,a):
    with open(P/name,'w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=a[0].keys());w.writeheader();w.writerows(a)
save('selection_trials.csv',rows);save('path_trials.csv',paths);save('100_area_audit.csv',prior)
summary={}
for typ in ['wide','near','tie','all_near','all']:
    a=[r for r in rows if typ=='all' or r['kind']==typ]
    summary[typ]={'n':len(a),'mean_work':statistics.mean(r['work'] for r in a),'fixed_work':96,'less':sum(r['work']<96 for r in a),'more':sum(r['work']>96 for r in a),'precision':dict(Counter(r['final_precision'] for r in a))}
summary['path']={}
for typ in ['stable','switching','near','all']:
    a=[r for r in paths if typ=='all' or r['kind']==typ]
    summary['path'][typ]={'n':len(a),'mean_opt':statistics.mean(r['optimal'] for r in a),'mean_fixed':statistics.mean(r['fixed'] for r in a),'mean_greedy':statistics.mean(r['greedy'] for r in a),'max_regret':max(r['regret'] for r in a),'max_gap':max(r['gap'] for r in a),'mean_work':statistics.mean(r['work'] for r in a),'uniform':216}
summary['prior_counts']=dict(Counter(r['sinif'] for r in prior))
(P/'summary.json').write_text(json.dumps(summary,indent=2)); print(json.dumps(summary,indent=2))
