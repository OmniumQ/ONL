import random,json,pathlib
P=pathlib.Path(__file__).parent
cases=[]
def add(name,n,cs,density=0,seed=0):cases.append(dict(id=f'{name}_{n}_{density}_{seed}',family=name,n=n,ratio=density,seed=seed,clauses=cs))
for n in [20,25,30,35,40,45,50]:
 for d in [3,4,4.26,5,6]:
  for seed in range(30):
   r=random.Random(100000*n+1000*round(d*100)+seed); cs=[tuple(v*r.choice([-1,1]) for v in r.sample(range(1,n+1),3)) for _ in range(round(n*d))];add('random3',n,cs,d,seed)
for n in [20,30,40,50]:
 for seed in range(3):
  r=random.Random(100*n+seed)
  add('chain',n,[(-i,i+1) for i in range(1,n)],0,seed)
  add('tree',n,[(r.choice([-1,1])*r.randrange(1,i),r.choice([-1,1])*i) for i in range(2,n+1)],0,seed)
  add('bandwidth3',n,[tuple(v*r.choice([-1,1]) for v in r.sample(range(i,i+4),3)) for i in range(1,n-2) for _ in range(3)],0,seed)
  # 3-XOR parity encoding (all four forbidden assignments), bounded-band versus scrambled long-range
  for family in ['xor_chain','xor_random']:
   cs=[]
   for i in range(1,n-1):
    vs=[i,i+1,i+2] if family=='xor_chain' else r.sample(range(1,n+1),3); parity=r.randrange(2)
    for b in range(8):
     if b.bit_count()%2!=parity:cs.append(tuple(-v if b>>j&1 else v for j,v in enumerate(vs)))
   add(family,n,cs,0,seed)
  # grid planar primal graph (binary clauses)
  width=int(n**.5);cs=[]
  for i in range(1,n+1):
   for j in [i+1 if i%width else n+1,i+width]:
    if j<=n:cs.append((i*r.choice([-1,1]),j*r.choice([-1,1])))
  add('planar_grid',n,cs,0,seed)
  add('disjoint3',n,[(i,i+1,i+2) for i in range(1,n-1,3)],0,seed)
  p=n//2;add('matching',n,[c for i in range(1,p+1) for c in [(-i,i+p),(i,-i-p)]],0,seed)
(P/'sweep_inputs.json').write_text(json.dumps(cases,separators=(',',':')))
with (P/'sweep.in').open('w') as f:
 print(len(cases),file=f)
 for x in cases:
  print(x['id'],x['family'],x['n'],x['ratio'],x['seed'],len(x['clauses']),file=f)
  for c in x['clauses']:print(len(c),*c,file=f)
print(len(cases))
