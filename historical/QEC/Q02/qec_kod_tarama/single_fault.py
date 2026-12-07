import itertools,csv,collections
from pathlib import Path
from ideal_scan import CODES,anti
P=Path(__file__).parent
co=CODES[3];n=co.n
# General controlled Pauli (syndrome ancilla -> data, or syndrome ancilla -> flag X).
# Schedule flag CNOTs straddling internal data interactions; no added ancilla noise in coefficient.
def schedule(flag=False,positions=(1,3),orders=None):
 gates=[]
 for j,(gx,gz) in enumerate(co.g):
  seq=[(k,(gx>>k)&1,(gz>>k)&1) for k in range(n) if ((gx|gz)>>k)&1]
  if orders:seq=[seq[i] for i in orders[j]]
  for i in range(len(seq)+1):
   if flag and i in positions:gates.append((j,'f',j,1,0))
   if i<len(seq):k,X,Z=seq[i];gates.append((j,'d',k,X,Z))
 return gates

def propagate(gates,loc=-1,f=0):
 x=z=0;ax=[0]*co.m;az=[0]*co.m;fx=[0]*co.m;fz=[0]*co.m
 for h,(j,target,k,X,Z) in enumerate(gates):
  if target=='d':
   az[j]^=((x>>k)&1)*Z^((z>>k)&1)*X;x^=(ax[j]*X)<<k;z^=(ax[j]*Z)<<k
  else:az[j]^=fz[k];fx[k]^=ax[j]
  if h==loc:
   ax[j]^=f&1;az[j]^=(f>>1)&1
   if target=='d':x^=((f>>2)&1)<<k;z^=((f>>3)&1)<<k
   else:fx[k]^=(f>>2)&1;fz[k]^=(f>>3)&1
 s=sum(v<<i for i,v in enumerate(az));fl=sum(v<<i for i,v in enumerate(fx));return s,fl,int(co.synd[x,z]),int(co.cls[x,z])

def analyze(gates):
 counts=collections.defaultdict(collections.Counter);counts[(0,0,0)][0]+=10000000
 for loc in range(len(gates)):
  for f in range(1,16):
   s,fl,final,l=propagate(gates,loc,f);counts[s,fl,final][l]+=1
 bad=sum(sum(c.values())-max(c.values()) for c in counts.values());amb=sum(len(c)>1 for c in counts.values());return bad,amb,bad/15,len(gates),counts
rows=[]
for flag in [False,True]:
 for pos in ([(1,3)] if not flag else list(itertools.combinations(range(5),2))):
  bad,amb,coef,ng,c=analyze(schedule(flag,pos));rows.append(dict(flag=flag,positions=str(pos),gates=ng,single_faults=15*ng,unavoidable_bad=bad,ambiguous_records=amb,first_order_coefficient=coef));print(rows[-1])
with (P/'single_fault.csv').open('w') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
