import csv,itertools
from pathlib import Path
P=Path(__file__).parent
rows=[]
for m in (2,3,4,8,12,16,20):
    F=[tuple(range(1,m+1))]+[c for i in range(1,m+1) for c in [(-i,m+2*i-1),(-i,m+2*i)]]
    if m<=4:
        C=list(itertools.product(*[(m+2*i-1,m+2*i) for i in range(1,m+1)]))
        for y in itertools.product((0,1),repeat=2*m):
            D={m+j+1:b for j,b in enumerate(y)}
            ex=any(all(any((D[abs(l)] if abs(l)>m else (s>>(abs(l)-1))&1)==(l>0) for l in c) for c in F) for s in range(1<<m))
            assert ex==any(y[2*i] and y[2*i+1] for i in range(m))==all(any(D[l] for l in c) for c in C)
    rows.append(dict(m=m,variables=3*m,input_clauses=2*m+1,minimum_projected_CNF_clauses=2**m,exhaustive_projection_checked=m<=4))
with (P/'projection.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
