import json,csv,pathlib
P=pathlib.Path(__file__).parent
xs=json.load(open(P/'sweep_inputs.json'));ref={r['id']:r for r in csv.DictReader(open(P/'sweep_all.csv')) if r['method']=='guarded'};rows=[]
for x in xs:
 if x['family'] not in ['xor_chain','xor_random']:continue
 n=x['n'];cs=x['clauses'];basis={};inconsistent=False
 for j in range(0,len(cs),4):
  block=cs[j:j+4];vs=tuple(abs(l) for l in block[0]); forbidden=[sum(l<0 for l in c)%2 for c in block];assert len(set(forbidden))==1 and all(tuple(abs(l) for l in c)==vs for c in block)
  mask=sum(1<<(v-1) for v in vs);b=1-forbidden[0];q=mask|(b<<n)
  while q&((1<<n)-1):
   v=(q&((1<<n)-1)).bit_length()-1
   if v in basis:q^=basis[v]
   else:basis[v]=q;break
  else:
   if q>>n:inconsistent=True
 count=0 if inconsistent else 1<<(n-len(basis));r=ref[x['id']]
 if r['ref_status']=='EXACT':assert int(float(r['ref_count']))==count
 if r['status']=='EXACT':assert int(float(r['count']))==count
 rows.append(dict(id=x['id'],family=x['family'],n=n,rank=len(basis),inconsistent=inconsistent,count=count,guarded_status=r['status'],guarded_peak=r['peak']))
with open(P/'xor_rank.csv','w') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
print(len(rows),sum(r['inconsistent'] for r in rows))
