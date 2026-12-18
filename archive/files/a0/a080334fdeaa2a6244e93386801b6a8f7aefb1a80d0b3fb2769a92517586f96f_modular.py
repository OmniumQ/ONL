import json,csv,math
from pathlib import Path
P=Path(__file__).parent
src=(P/'experiment.py').read_text().split('rows=[];formulas=[]')[0]
# specialize count to finite fields; reductions at every cached state and root
src=src.replace('def __init__(self,mode):self.mode=mode;', 'def __init__(self,mode,p):self.p=p;self.mode=mode;').replace('return 2**(n-len(vs(F)))*self.count(F)','return (pow(2,n-len(vs(F)),self.p)*self.count(F))%self.p').replace('self.cache[F]=ans;return ans','ans%=self.p;self.cache[F]=ans;return ans').replace('2**(len(V-vs(G))-1)', 'pow(2,len(V-vs(G))-1,self.p)')
exec(src)
F=json.loads((P/'formulas.json').read_text());refs={r['case']:int(r['reference']) for r in csv.DictReader((P/'results.csv').open())}
rows=[];total=0;hidden=0
for f in F:
 n=f['n'];name=f['case']
 if n>20:continue
 ref=refs[name];x=0;M=1;rs=[]
 for p in [2,3,5,7,11,13,17,19,23]:
  a=Solver('source',p).solve(n,f['clauses']);assert a==ref%p;total+=1;hidden+=int(ref>0 and a==0)
  x+=M*((a-x)*pow(M,-1,p)%p);M*=p;rs.append((p,a))
  if M>2**n:break
 assert M>2**n and x==ref
 rows.append(dict(case=name,n=n,reference=ref,reconstructed=x,modulus_product=M,residues=json.dumps(rs)))
with (P/'crt.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
print('CRT',len(rows),'modular checks',total,'positive count zero residues',hidden)
(P/'crt_summary.json').write_text(json.dumps(dict(cases=len(rows),checks=total,positive_zero_residues=hidden)))
