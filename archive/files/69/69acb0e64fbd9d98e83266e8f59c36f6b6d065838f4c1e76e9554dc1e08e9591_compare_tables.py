import csv, sympy as sp, numpy as np
from pathlib import Path
from functools import lru_cache
P=Path(__file__).parent
labels=['-3','-2','-1','-0','Omega','+0','+1','+2','+3'];ops={'+':'add','-':'subtract','*':'multiply','/':'divide'}
E,X,Y,Z=sp.symbols('E X Y Z');sym={'E':E,'X':X,'Y':Y,'Z':Z,'I':sp.I};zero={s:0 for s in (E,X,Y,Z)}
@lru_cache(None)
def coefficients(s):
    p=sp.expand(sp.sympify(s,locals=sym));return complex(p.subs(zero)),*[complex(p.coeff(v)) for v in (E,X,Y,Z)]
new={(r['model'],int(r['i']),int(r['j']),r['op']):r for r in csv.DictReader(open(P/'algebra_cells.csv'))};out=[]
for r in csv.DictReader(open(P/'original/all_results.csv')):
    m=r['model'];a=new[m,labels.index(r['A']),labels.index(r['B']),ops[r['op']]];defined=r['result']!='UNDEFINED';ok=defined==(a['defined']=='1');err=0.
    if defined and ok:
        c,e,x,y,z=coefficients(r['result']);v=np.zeros(8,complex);v[0]=c;v[1]=x;v[2]=z;v[3]=1j*y
        if m in ('ONL_dual','OMNL_split','ONL_tau_minus1'):v[{'ONL_dual':4,'OMNL_split':2,'ONL_tau_minus1':3}[m]]=e
        err=float(np.linalg.norm(v-np.array([complex(t) for t in a['coefficients'].split(';')])));ok=err<1e-12
    out.append(dict(model=m,op=r['op'],A=r['A'],B=r['B'],defined=int(defined),match=int(ok),error=err))
with open(P/'table_comparison.csv','w') as f:w=csv.DictWriter(f,fieldnames=list(out[0]));w.writeheader();w.writerows(out)
print('comparison',len(out),sum(r['match'] for r in out),max(r['error'] for r in out));assert all(r['match'] for r in out)
