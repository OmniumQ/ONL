import json,csv,math,time
from pathlib import Path
P=Path(__file__).parent
cases=json.loads((P/'instances.json').read_text())
old={(int(r['index']),r['mode']):r for r in csv.DictReader((P/'static_reference.csv').open())}
def cof(F,v,b):
 l=v if b else -v
 return frozenset(tuple(x for x in c if x!=-l) for c in F if l not in c)
def prop(F):
 forced={}
 while F:
  if () in F:return F,forced,False
  u=next((c[0] for c in sorted(F) if len(c)==1),None)
  if u is None:break
  forced[abs(u)]=int(u>0); F=cof(F,abs(u),u>0)
 return F,forced,True
def pot(F):return math.fsum(2.**(-len(c)) for c in F)
def branchp(F,v):
 c0,c1=pot(cof(F,v,0)),pot(cof(F,v,1));q=(c0-c1)/max(.125,c0+c1)
 return .5+.25*q*math.cos(.65*q)
def calc(F,n,mode):
 order=sorted(range(1,n+1),key=lambda v:(-sum(v in c or -v in c for c in F),v))
 useup=mode.endswith('_up'); onl=mode.startswith('onl'); nodes=0;weights=0; forcednodes=0; start=time.perf_counter()
 def rec(F,j):
  nonlocal nodes,weights,forcednodes
  nodes+=1
  if () in F:return 0.,0
  if not F:return 1.,2**(n-j)
  assert j<n
  G,forced,ok=prop(F) if useup else (F,{},True)
  if not ok:return 0.,0
  v=order[j]
  if v in forced:
   forcednodes+=1
   return rec(cof(F,v,forced[v]),j+1)
  p=branchp(G,v) if onl else .5
  weights+=int(onl)
  a,m=rec(cof(F,v,0),j+1);b,k=rec(cof(F,v,1),j+1)
  return (1-p)*a+p*b,m+k
 a,M=rec(F,0)
 return a,M,nodes,weights,forcednodes,time.perf_counter()-start
rows=[]
for ix,c in enumerate(cases):
 n=c['n']; F=frozenset(map(tuple,c['F']))
 if n>16:continue
 for mode in ('onl_cond','uniform_up','onl_cond_up'):
  a,M,nodes,weights,forced,sec=calc(F,n,mode);assert M==c['reference'],(ix,mode,M,c['reference']);assert 0<=a<=1+1e-12
  sched=int(old[ix,'onl']['schedule_m']); angle=math.asin(math.sqrt(min(1,a)))
  mean=math.fsum(math.sin((2*j+1)*angle)**2 for j in range(sched))/sched
  rows.append(dict(index=ix,n=n,solutions=M,mode=mode,initial_success=a,mean_success=mean,evaluation_nodes=nodes,weights=weights,forced_nodes=forced,seconds=sec,schedule_m=sched))
 print(ix,n,c['reference'],flush=True)
with (P/'results.csv').open('w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
for mode in ('onl_cond','uniform_up','onl_cond_up'):
 rr=[r for r in rows if r['mode']==mode and r['solutions']]; base=[float(old[r['index'],'onl']['initial_success']) for r in rr]; uu=[next(s['initial_success'] for s in rows if s['index']==r['index'] and s['mode']=='uniform_up') for r in rr]
 print(mode,'n',len(rr),'mean a',sum(r['initial_success'] for r in rr)/len(rr),'mean amplified',sum(r['mean_success'] for r in rr)/len(rr),'vs static',sum(r['initial_success']>b+1e-12 for r,b in zip(rr,base)),'vs UP',sum(r['initial_success']>b+1e-12 for r,b in zip(rr,uu)),sum(r['initial_success']<b-1e-12 for r,b in zip(rr,uu)),'nodes',sum(r['evaluation_nodes'] for r in rows if r['mode']==mode),'seconds',sum(r['seconds'] for r in rows if r['mode']==mode))
