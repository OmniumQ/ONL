import numpy as np, math, csv, json
from pathlib import Path
D=Path(__file__).resolve().parent
rows=[]
for r in range(3,17):
 X=((np.arange(1<<r,dtype=np.uint64)[:,None]>>np.arange(r,dtype=np.uint64))&1).astype(int)
 diff=X^np.roll(X,-1,axis=1);e=diff.sum(axis=1);odd=diff.copy();odd[:,0]^=1;f=odd.sum(axis=1)
 g=np.bincount(e,minlength=r+1);h=np.bincount(f,minlength=r+1)
 target_g=[2*math.comb(r,j) if j%2==0 else 0 for j in range(r+1)];target_h=[2*math.comb(r,j) if j%2 else 0 for j in range(r+1)]
 assert list(g)==target_g and list(h)==target_h
 # Each parity edge is 2 CNF clauses, each padded with z and ¬z; z reused globally.
 for parity,expected in [(0,e),(1,f)]:
  C=[]
  for i in range(r):
   j=(i+1)%r;b=parity if i==0 else 0
   # forbid pairs with XOR != b
   for a,c in [(0,0),(0,1),(1,0),(1,1)]:
    if a^c!=b:
     p=-(i+1) if a else i+1;q=-(j+1) if c else j+1
     C.extend([(p,q,r+1),(p,q,-(r+1))])
  for z in (0,1):
   Y=np.column_stack((X,np.full(len(X),z)));E=sum(np.prod([1-Y[:,l-1] if l>0 else Y[:,-l-1] for l in c],axis=0) for c in C)
   assert np.array_equal(E,expected)
 for k in range(r+1):
  m0=sum(int(v)*j**k for j,v in enumerate(g))*2;m1=sum(int(v)*j**k for j,v in enumerate(h))*2
  assert (m0==m1)==(k<r)
  rows.append(dict(cycle_length=r,variables=r+1,clauses=4*r,moment_order=k,sat_trace=m0,unsat_trace=m1,equal=m0==m1,sat_count=4,unsat_count=0))
with (D/'tseitin_moments.csv').open('w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
print('moment rows',len(rows),'all assertions passed; examples',rows[:4])
