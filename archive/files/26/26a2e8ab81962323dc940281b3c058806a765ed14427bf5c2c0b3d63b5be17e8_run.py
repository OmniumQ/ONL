import csv, json, sys, itertools, random
from pathlib import Path
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D/'R5_reference'))
from run_reference import support, hist

def lift(n,F):
    y=n; G=[[(y,1)]]
    for j,(a,b,c) in enumerate(F):
        u=n+1+2*j; z=u+1
        G.extend([[(y,0),a,(u,1)],[(u,0),b,c],[(y,1),(u,1),(z,1)]])
    return n+1+2*len(F),G

def gadget(a,b,c,y,u,z):
    return int(not ((not y) or a or u))+int(not ((not u) or b or c))+int(not (y or u or z))
for a,b,c,y in itertools.product((0,1),repeat=4):
    S={gadget(a,b,c,y,u,z) for u,z in itertools.product((0,1),repeat=2)}
    assert max(S)<=1
    assert (0 in S)==(not y or a or b or c)
    if y==0: assert S=={0,1}
rows=[]
for name,n,F in json.loads((D/'R5_reference'/'instances_R4.json').read_text())['cases']:
    N,G=lift(n,F); m=len(F); ref=hist(n,F)[0]>0
    S,w,peak,ops=support(N,G)
    expected=list(range(0 if ref else 1,m+2))
    assert S==expected,(name,S,expected)
    rows.append([name,n,m,N,len(G),int(ref),len(S),m+1,int(0 in S),w,peak,True])
with (D/'results.csv').open('w') as f:
    wr=csv.writer(f);wr.writerow(['case','original_n','original_m','lifted_n','lifted_m','reference_sat','rank','shifted_rank','rank_difference','width','peak_rows','support_match']);wr.writerows(rows)
r=random.Random(20261206); tiny=[]
for i in range(64):
    n=3;m=1+i%5
    F=[[(v,r.randrange(2)) for v in r.sample(range(n),3)] for _ in range(m)]
    N,G=lift(n,F); ref=hist(n,F)[0]>0
    S=[j for j,c in enumerate(hist(N,G)) if c]
    assert S==list(range(0 if ref else 1,m+2))
    tiny.append([i,n,m,N,len(G),int(ref),len(S),m+1,True])
# All eight distinct sign patterns on three variables: unsatisfiable.
F=[[(i,s) for i,s in enumerate(signs)] for signs in itertools.product((0,1),repeat=3)]
N,G=lift(3,F); S=[j for j,c in enumerate(hist(N,G)) if c]; assert S==list(range(1,10)); tiny.append([64,3,8,N,len(G),0,len(S),9,True])
with (D/'exhaustive.csv').open('w') as f:
    wr=csv.writer(f);wr.writerow(['case','n','m','lifted_n','lifted_m','sat','rank','shifted_rank','match']);wr.writerows(tiny)
print('archive:',len(rows),'SAT:',sum(r[5] for r in rows),'UNSAT:',sum(not r[5] for r in rows),'max lifted variables:',max(r[3] for r in rows),'max lifted clauses:',max(r[4] for r in rows),'width max:',max(r[9] for r in rows));print('exhaustive:',len(tiny),'gadget truth table: 64 assignments')
