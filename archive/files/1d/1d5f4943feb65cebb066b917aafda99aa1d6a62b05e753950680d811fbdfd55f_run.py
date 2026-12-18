import time,random,math,csv,json,itertools,sys
from pathlib import Path
from collections import Counter
import networkx as nx
from prior import canon,cof,vs,affine,components,count
P=Path(__file__).parent

def masks(F):return frozenset((sum(1<<(l-1) for l in c if l>0),sum(1<<(-l-1) for l in c if l<0)) for c in F)
def bits(x):
 while x:
  b=x&-x;yield b;x^=b

def sat(F,n,mode,limit=.25):
 t=time.perf_counter();S=Counter();cache=set();onl=mode.startswith('onl');elim=mode not in ('base','onl_branch');dp=mode=='dp'
 def chk():
  if time.perf_counter()-t>limit or S['nodes']>30000:raise TimeoutError
 def shrink(F,b,val):
  return frozenset((p,m&~b) for p,m in F if not p&b) if val else frozenset((p&~b,m) for p,m in F if not m&b)
 def sub(F):
  out=[]
  for p,m in sorted(F,key=lambda c:((c[0]|c[1]).bit_count(),c)):
   if any(a&p==a and z&m==z for a,z in out):S['subsumed']+=1
   else:out.append((p,m))
  return frozenset(out)
 def pot(F):return sum(2.**(-(p|m).bit_count()) for p,m in F)
 def score(a,c,depth):
  z0,z1=pot(a),pot(c);q=(z0-z1)/max(.125,z0+z1);theta=7*depth/n+.65*q
  return (z0+z1)*(1+.2*q*q)-abs(z0-z1)*abs(math.cos(theta)) if onl else 0.,z0,z1
 def solve(F,depth=0):
  S['nodes']+=1;chk();orig=F;trail={};frames=[]
  if F in cache:return None
  while F:
   chk();S['peak_clauses']=max(S['peak_clauses'],len(F))
   if (0,0) in F:cache.add(orig);return None
   unit=next(((p,m) for p,m in F if (p|m).bit_count()==1),None)
   if unit:
    p,m=unit;b=p|m;val=bool(p);trail[b]=val;F=shrink(F,b,val);S['units']+=1;continue
   pos=Counter();neg=Counter()
   for p,m in F:pos.update(bits(p));neg.update(bits(m))
   V=set(pos)|set(neg);pure=next((b for b in sorted(V) if not pos[b] or not neg[b]),None)
   if pure:
    val=bool(pos[pure]);trail[pure]=val;F=shrink(F,pure,val);S['pure']+=1;continue
   cand=[]
   if elim:
    for b in sorted(V,key=lambda b:(pos[b]*neg[b],b))[:6]:
     chk();a=[(p&~b,m) for p,m in F if p&b];c=[(p,m&~b) for p,m in F if m&b]
     if len(a)*len(c)>256:continue
     R=set();S['candidates']+=1
     for p,m in a:
      for pp,mm in c:
       S['pairs']+=1;u=p|pp;v=m|mm
       if not u&v:R.add((u,v))
     rest=frozenset((p,m) for p,m in F if not (p|m)&b);G=sub(rest|R)
     S['peak_candidate']=max(S['peak_candidate'],len(G))
     if len(G)>1200 or (not dp and len(G)>len(F)):continue
     sc=score(shrink(F,b,False),shrink(F,b,True),depth)[0];S['cofactors']+=2
     cand.append((len(G),sc,len(a)*len(c),b,G,a,c))
    if cand:
     _,_,_,b,F,a,c=min(cand,key=lambda x:x[:4]);frames.append((b,a,c));S['eliminations']+=1;continue
    if dp:raise TimeoutError
   cnt=pos+neg;choices=[]
   for b in sorted(V,key=lambda b:(-cnt[b],b))[:6 if onl else 1]:
    a,c=shrink(F,b,False),shrink(F,b,True);S['cofactors']+=2;sc,z0,z1=score(a,c,depth);choices.append((sc,b,a,c,z0,z1))
   _,b,a,c,z0,z1=min(choices,key=lambda x:x[:2]);S['branches']+=1;r=None
   for val,g in sorted([(False,a),(True,c)],key=lambda x:z1 if x[0] else z0):
    r=solve(g,depth+1)
    if r is not None:r[b]=val;break
   if r is None:cache.add(orig);return None
   break
  else:r={}
  r.update(trail)
  def ok(p,m):return any(r.get(v,False) for v in bits(p)) or any(not r.get(v,False) for v in bits(m))
  for b,a,c in reversed(frames):
   need1=any(not ok(p,m) for p,m in a);need0=any(not ok(p,m) for p,m in c)
   assert not(need1 and need0);r[b]=need1
  return r
 try:
  r=solve(masks(F));status='OK';answer=r is not None;witness=None
  if answer:
   witness={i:bool(r.get(1<<(i-1),False)) for i in range(1,n+1)}
   assert all(any(witness[abs(l)]==(l>0) for l in c) for c in F)
 except TimeoutError:status='LIMIT';answer=None;witness=None
 return dict(status=status,sat=answer,seconds=time.perf_counter()-t,**{k:S[k] for k in ('nodes','branches','eliminations','pure','units','pairs','candidates','cofactors','subsumed','peak_clauses','peak_candidate')}),witness

def bitcount(F,n):
 N=1<<n;full=(1<<N)-1;v=[]
 for i in range(n):
  block=(1<<(1<<i))-1;v.append(full//((1<<(2<<i))-1)*(block<<(1<<i)))
 t=full
 for c in F:
  g=0
  for l in c:g|=v[abs(l)-1] if l>0 else full^v[abs(l)-1]
  t&=g
  if not t:break
 return t.bit_count()

def width(F,n):
 G=nx.Graph();G.add_nodes_from(range(1,n+1))
 for c in F:G.add_edges_from(itertools.combinations(map(abs,c),2))
 H=G.copy();w=0
 while H:
  v=min(H,key=lambda x:(sum(not H.has_edge(a,b) for a,b in itertools.combinations(H[x],2)),len(H[x]),x));ns=list(H[v]);w=max(w,len(ns));H.add_edges_from(itertools.combinations(ns,2));H.remove_node(v)
 return nx.is_connected(G),w

def php(p,h):
 v=lambda i,j:i*h+j+1
 F=[tuple(v(i,j) for j in range(h)) for i in range(p)];F += [(-v(i,j),-v(k,j)) for j in range(h) for i,k in itertools.combinations(range(p),2)]
 return canon(F)

def makecases():
 rng=random.Random(20261206);cases=[]
 for n in (12,16,20):
  for ratio in (3.6,4.3,5.0):
   for k in range(4):
    while True:
     F=canon(tuple(v*rng.choice((-1,1)) for v in rng.sample(range(1,n+1),3)) for _ in range(round(ratio*n)));conn,w=width(F,n)
     if conn and len(vs(F))==n:break
    cases.append(dict(family='random3',n=n,F=F,reference=bitcount(F,n),width=w))
 for h in (3,4,5,6):
  for p in (h,h+1):
   F=php(p,h);conn,w=width(F,p*h);assert conn;cases.append(dict(family='pigeonhole',n=p*h,F=F,reference=math.factorial(h) if p==h else 0,width=w))
 return cases

if __name__=='__main__':
 cases=makecases();rows=[];witnesses={};(P/'instances.json').write_text(json.dumps(cases));lo=int(sys.argv[1]) if len(sys.argv)>1 else 0;hi=int(sys.argv[2]) if len(sys.argv)>2 else len(cases)
 for i in range(lo,hi):
  c=cases[i];F,n=c['F'],c['n'];ref=c['reference'];a,_,m=affine(F,set(range(1,n+1)));assert not m and a is not None and len(components(F))==1
  for mode in ('base','onl_branch','hybrid','onl_hybrid','dp'):
   r,w=sat(F,n,mode);assert r['status']=='LIMIT' or r['sat']==bool(ref),(i,mode,r,ref)
   if w:witnesses[f'{i}/{mode}']=w
   rows.append(dict(i=i,family=c['family'],n=n,m=len(F),minfill_width=c['width'],reference=ref,mode=mode,**r))
  print(i,n,ref,[r['status'] for r in rows[-5:]],flush=True)
 with (P/f'decision_{lo}_{hi}.csv').open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
 (P/f'witnesses_{lo}_{hi}.json').write_text(json.dumps(witnesses))
