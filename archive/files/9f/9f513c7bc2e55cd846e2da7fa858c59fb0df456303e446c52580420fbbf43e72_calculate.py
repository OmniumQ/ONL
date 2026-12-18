from pathlib import Path
from fractions import Fraction
import csv, json, sympy as s
P=Path(__file__).parent
I=s.eye(2); Z=s.diag(1,-1); X=s.Matrix([[0,1],[1,0]]); Y=s.Matrix([[0,-s.I],[s.I,0]])
labels=['-3','-2','-1','-0','Omega','+0','+1','+2','+3']
ns=[-3,-2,-1,0,0,0,1,2,3]; bs=[-1,-1,-1,-1,1,1,1,1,1]
# Exact coordinate reconstruction in a nontrivial common chart; it is the
# dimensionless displacement, not the absolute value, that enters arithmetic.
o=Fraction(10); h=Fraction(2)
coords=[(o+h*n-o)/h for n in ns]; assert coords==ns
# All representations use a faithful 2x2 matrix algebra; the first is scalar.
def pair(a,b,t): return s.Matrix([[a,t*b],[b,a]])
pauli=[-X,-Z,-Z,-Z,Y,Z,Z,Z,X]
models={ 'standard': [n*I for n in ns], 'quantum': [n*I+e if n else s.zeros(2) for n,e in zip(ns,pauli)], 'ONL_dual':[pair(n,b,0) for n,b in zip(ns,bs)], 'OMNL_split':[pair(n,b,1) for n,b in zip(ns,bs)], 'OONL':[n*I+e for n,e in zip(ns,pauli)], 'quantum_matched':[n*I+e for n,e in zip(ns,pauli)], 'ONL_tau_minus1':[pair(n,b,-1) for n,b in zip(ns,bs)] }
def simp(M): return M.applyfunc(s.expand_complex).applyfunc(s.simplify)
def fmt(M,model):
 if M is None: return 'UNDEFINED'
 a=s.trace(M)/2
 if model=='standard': return str(a)
 if model in ('ONL_dual','OMNL_split','ONL_tau_minus1'): return str(s.expand(a+M[1,0]*s.Symbol('E')))
 return str(s.expand(a+s.trace(X*M)/2*s.Symbol('X')+s.trace(Y*M)/2*s.Symbol('Y')+s.trace(Z*M)/2*s.Symbol('Z')))
summary={}; allrows=[]
for model,arr in models.items():
 inv=[simp(a.inv()) if a.det()!=0 else None for a in arr]; tables={}; checks=0; undefined=0; noncomm=0
 for op in ['+','-','*','/']:
  rows=[]
  for i,a in enumerate(arr):
   row=[]
   for j,b in enumerate(arr):
    if op=='+': c=simp(a+b); assert simp(c-b)==a; checks+=1
    elif op=='-': c=simp(a-b); assert simp(c+b)==a; checks+=1
    elif op=='*': c=simp(a*b); noncomm+=int(c!=simp(b*a)); assert simp(c)==simp(a*b); checks+=1
    elif inv[j] is None: c=None; undefined+=1
    else: c=simp(a*inv[j]); assert simp(c*b)==a; checks+=1
    v=fmt(c,model); row.append(v); allrows.append([model,op,labels[i],labels[j],v,'' if c is None else str(s.trace(c)/2)])
   rows.append(row)
  tables[op]=rows
  with (P/f'{model}_{dict(zip(["+","-","*","/"],["add","subtract","multiply","divide"]))[op]}.csv').open('w',encoding='utf-8',newline='') as f:
   w=csv.writer(f); w.writerow(['A / B',*labels]); w.writerows([[l,*row] for l,row in zip(labels,rows)])
 summary[model]={'checks':checks,'undefined_divisions':undefined,'noncommuting_ordered_pairs':noncomm,'source_square':tables['*'][4][4],'source_div_source':tables['/'][4][4],'2_plus_3':tables['+'][7][8],'2_minus_3':tables['-'][7][8],'2_times_3':tables['*'][7][8],'3_times_2':tables['*'][8][7],'2_div_3':tables['/'][7][8],'2_div_source':tables['/'][7][4],'source_div_2':tables['/'][4][7],'2_plus_source':tables['+'][7][4],'2_times_source':tables['*'][7][4],'source_times_2':tables['*'][4][7]}
 with (P/f'{model}_tables.txt').open('w',encoding='utf-8') as f:
  f.write(f'{model}\nRows A, columns B. E, X,Y,Z are algebra generators. I implicit in scalar.\n')
  for op,rows in tables.items():
   f.write(f'\n{op}\n'+' | '.join(['A/B',*labels])+'\n'); f.writelines(' | '.join([l,*row])+'\n' for l,row in zip(labels,rows))
assert all(fmt(a,'OONL')==fmt(b,'quantum_matched') for a,b in zip(models['OONL'],models['quantum_matched']))
with (P/'all_results.csv').open('w',encoding='utf-8',newline='') as f:
 w=csv.writer(f);w.writerow(['model','op','A','B','result','scalar_projection']);w.writerows(allrows)
(P/'summary.json').write_text(json.dumps(summary,indent=2,ensure_ascii=False),encoding='utf-8')
print(json.dumps(summary,indent=2)); print('cells',len(allrows),'checks',sum(v['checks'] for v in summary.values()),'undefined',sum(v['undefined_divisions'] for v in summary.values()))
