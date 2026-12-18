import csv,json,ctypes as C, pathlib,itertools,functools,hashlib,time,random,collections
import numpy as np
P=pathlib.Path(__file__).resolve().parent; R=P.parent/'ONL_SETH_D13_R01_20261211'
def write(name,rows):
 with (P/name).open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
# Independent Z3 C API; SMT-LIB parsing and native SAT engine.
z=C.CDLL('libz3.so.4'); ptr=C.c_void_p
for name,rest,args in [('Z3_mk_config',ptr,[]),('Z3_mk_context',ptr,[ptr]),('Z3_del_config',None,[ptr]),('Z3_del_context',None,[ptr]),('Z3_mk_solver',ptr,[ptr]),('Z3_solver_inc_ref',None,[ptr,ptr]),('Z3_solver_dec_ref',None,[ptr,ptr]),('Z3_solver_from_string',None,[ptr,ptr,C.c_char_p]),('Z3_solver_check',C.c_int,[ptr,ptr])]:
 fn=getattr(z,name);fn.restype=rest;fn.argtypes=args
def sat(f,n):
 cfg=z.Z3_mk_config();ctx=z.Z3_mk_context(cfg);z.Z3_del_config(cfg);s=z.Z3_mk_solver(ctx);z.Z3_solver_inc_ref(ctx,s)
 txt='\n'.join([f'(declare-const x{i} Bool)' for i in range(1,n+1)]+['(assert '+ ('(or '+' '.join(f'x{x}' if x>0 else f'(not x{-x})' for x in cl)+')' if cl else 'false')+')' for cl in f]);z.Z3_solver_from_string(ctx,s,txt.encode());a=z.Z3_solver_check(ctx,s);z.Z3_solver_dec_ref(ctx,s);z.Z3_del_context(ctx);return a
# Independent recursive #DPLL with signed literals, unit propagation, component factorization; no shared R01 implementation.
def count(f,n):
 def simp(cs,l):return tuple(sorted(set(tuple(x for x in c if x!=-l) for c in cs if l not in c)))
 @functools.lru_cache(None)
 def rec(cs,vs):
  if any(not c for c in cs):return 0
  if not cs:return 1<<len(vs)
  used={abs(l) for c in cs for l in c}; free=len(vs)-len(used)
  if free:return (1<<free)*rec(cs,tuple(sorted(used)))
  u=next((c[0] for c in cs if len(c)==1),None)
  if u:return rec(simp(cs,u),tuple(v for v in vs if v!=abs(u)))
  adj={v:set() for v in vs}
  for c in cs:
   a={abs(l) for l in c}
   for v in a:adj[v].update(a)
  todo=set(vs); comps=[]
  while todo:
   st=[todo.pop()]; comp=set(st)
   while st:
    new=adj[st.pop()]&todo;todo-=new;comp|=new;st.extend(new)
   comps.append(comp)
  if len(comps)>1:
   from math import prod
   return prod(rec(tuple(c for c in cs if abs(c[0]) in co),tuple(sorted(co))) for co in comps)
  score=collections.Counter(abs(l) for c in cs for l in c);v=max(vs,key=lambda v:(score[v],-v)); rem=tuple(x for x in vs if x!=v)
  return rec(simp(cs,v),rem)+rec(simp(cs,-v),rem)
 a=rec(tuple(sorted(set(tuple(sorted(c)) for c in f))),tuple(range(1,n+1)));return a,rec.cache_info().currsize
cases={x['id']:x for x in json.loads((R/'inputs.json').read_text())}; wx=json.loads((R/'width_inputs.json').read_text()); wc={(str(x['k']),str(x['seed'])):x for x in wx}; allrows=[];refs={};times=[]
for file in ['results.csv','guarded_results.csv','widths.csv']:
 for r in csv.DictReader((R/file).open()):
  if file=='widths.csv': x=wc[(r['k'],r['seed'])];key='width_'+r['k']+'_'+r['seed']
  else:key=r['id'];x=cases[key]
  f=x['clauses'];n=x['n'];
  if key not in refs:
   t=time.perf_counter();a,nodes=count(f,n);dt=time.perf_counter()-t;t=time.perf_counter();s=sat(f,n);st=time.perf_counter()-t;refs[key]=(a,s);times.append(dict(id=key,n=n,count=a,z3=s,dpll_nodes=nodes,dpll_seconds=dt,z3_seconds=st))
  a,s=refs[key];w=int(r['witness']) if r['witness'] else None;valid=(all(any(bool(w>>(abs(l)-1)&1)==(l>0) for l in cl) for cl in f) and w<2**n) if w is not None else ''
  allrows.append(dict(file=file,id=key,order=r.get('order',''),status=r['status'],witness=r['witness'],witness_valid=valid,reported_count=r['count'],reference_count=a,reference_z3=s,count_match=(int(r['count'])==a) if r['count'] else '',decision_match=((r['status']=='SAT')==(s==1)) if r['status']!='UNKNOWN_CAP' else ''))
write('r01_audit.csv',allrows);write('r01_independent.csv',times)
# Explicit density calculation for one valid assignment in both orders and for small archived cases.
X=np.array([[0,1],[1,0]],complex);S=np.diag([1,1j]);rho=np.array([[3,1+1j],[1-1j,1]],complex);U=[X,S]
co=[]
for key,x in cases.items():
 if x['n']>12:continue
 f=x['clauses'];n=x['n'];
 for r in [r for r in csv.DictReader((R/'results.csv').open()) if r['id']==key and r['status']!='UNKNOWN_CAP']:
  seq=list(map(int,r['variable_order'].split()));M=np.zeros((2,2),complex)
  for bits in itertools.product([0,1],repeat=n):
   if all(any(bool(bits[abs(l)-1])==(l>0) for l in cl) for cl in f):
    A=rho.copy()
    for v in seq:A=U[bits[v-1]]@A@U[bits[v-1]].conj().T
    M+=A
  co.append(dict(id=key,order=r['order'],re=M[0,1].real,im=M[0,1].imag,reported_re=r['coherence_re'],reported_im=r['coherence_im'],match=M[0,1]==complex(float(r['coherence_re']),float(r['coherence_im']))))
write('coherence_check.csv',co)
print('audit',len(allrows),collections.Counter(r['status'] for r in allrows),'witness',collections.Counter(str(r['witness_valid']) for r in allrows),'counts',collections.Counter(str(r['count_match']) for r in allrows),'decision',collections.Counter(str(r['decision_match']) for r in allrows),'coherence',len(co),sum(r['match'] for r in co),flush=True)
for order in [(0,1),(1,0)]:
 A=rho.copy()
 for b in order:A=U[b]@A@U[b].conj().T
 print(order,A)
