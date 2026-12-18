import os
os.environ['OPENBLAS_NUM_THREADS']='1'; os.environ['OMP_NUM_THREADS']='1'
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla, pandas as pd
from scipy.linalg import eigh
from pathlib import Path
from time import perf_counter
import sys, ast, importlib.util
from collections import deque
P=Path(__file__).resolve().parent; O=P/'original';sys.path[:0]=[str(O),str(O/'ONL_UCM_BIRLESIK_R01')]
import maze_previous as old
spec=importlib.util.spec_from_file_location('archived_ucm',O/'ONL_UCM_BIRLESIK_R01/run.py');R=importlib.util.module_from_spec(spec);spec.loader.exec_module(R)
from onl_sort import Source, Model
from onl_as import select
from scipy.sparse.csgraph import shortest_path
# Original GD partition function only; module's top-level historical experiment not executed.
node=next(n for n in ast.parse((O/'gd_shells.py').read_text()).body if isinstance(n,ast.FunctionDef) and n.name=='partition')
ns={'np':np,'shortest_path':shortest_path};exec(compile(ast.Module(body=[node],type_ignores=[]),'gd_shells.py','exec'),ns);original_gd=ns['partition']
def quotient(L,t):
 n=L.shape[0]; adj=(sp.diags(L.diagonal())-L).tocsr();adj.eliminate_zeros(); lab=np.zeros(n,dtype=int);lab[t]=1; it=0
 while True:
  sig=[]
  for i in range(n):
   jj=adj.indices[adj.indptr[i]:adj.indptr[i+1]];sig.append((int(lab[i]),*np.bincount(lab[jj],minlength=lab.max()+1).tolist()))
  key={s:i for i,s in enumerate(sorted(set(sig)))};new=np.array([key[s] for s in sig]);it+=1
  if len(key)==len(set(lab)):lab=new;break
  lab=new
 B=sp.csr_matrix((1/np.sqrt(np.bincount(lab)[lab]),(np.arange(n),lab)),shape=(n,len(key)));Q=(B.T@L@B).tocsc();return B,Q,lab,it,float(sla.norm(L@B-B@Q))
def incidence(n,es):
 m=len(es);return sp.csr_matrix((np.tile([-1.,1.],m),(np.repeat(np.arange(m),2),es.ravel())),shape=(m,n))
def readout(f,es,s,t):
 adj=old.adjlist(len(f),es); route=[s];scans=0
 if f[s]<=0:return None,scans
 while route[-1]!=t:
  a=route[-1];scans+=len(adj[a]);
  if not adj[a]:return None,scans
  b=max(adj[a],key=lambda i:f[i]);
  if f[b]<=f[a] or len(route)>len(f):return None,scans
  route.append(b)
 return route,scans
def feedback(A,b,B,Q,sol,mu,mode):
 # Exact global field is computed first; then representation alternatives, not alternative maze paths.
 rec=(('Omega0',mode,'global-field'),sol);sol=R.source_identity(rec,rec)
 x=B@sol;n=len(x);d=1
 while 3**d<n:d+=1
 norm=np.linalg.norm(x);vals,U=eigh(Q.toarray()+mu*np.eye(Q.shape[0]));c=U.T@sol
 weights=abs(c)**2/max(np.dot(c,c),1e-300);qd=float(weights@(1/vals)) # Tr(rho I A^-1)
 r=b-A@x;root=float(np.linalg.norm(r));
 # DISC-inspired (not original DISC R01): state-dependent chart and compression tolerance.
 chi=float(np.tanh(qd/(1+qd)));h=1/(1+chi);o=chi;coord=(sol-o)/h;mt=(sol+chi)-o
 # ROOT-inspired residual zero reference separate from Omega0; not ROOT R03 implementation.
 old_set=set(range(len(c))); hist=[];target=1e-6*max(1.,norm);cap=1e-3*max(1.,norm)*h;chosen=None
 for k in range(4):
  tol=cap*(.01**k);sel=select(dict(enumerate(abs(c))),old_set,tol,.25,'onl');old_set=sel
  mask=np.array([i in sel for i in range(len(c))]);a=B@(U@(c*mask));cut1=float(np.linalg.norm(x-a))
  pad=np.zeros((1,8,3**d));pad[0,0,:n]=a/h
  out,storage,rank,tail=R.tt_sector(pad,d,tol/h);z=out[0,0,:n]*h;cut2=float(np.linalg.norm(a-z))
  sr=float(np.linalg.norm(z+(a-z)+(x-a)-x));res=float(np.linalg.norm(b-A@z));cert=res/mu
  # Fixed comparison: count spectral coefficients + basis overhead separately; do not claim wall-time speedup.
  # Source field alternatives use original SORT with certification as primary key and stored scalars as secondary.
  cand=[(z,cert,storage,'AS_RAD'),(a,float(np.linalg.norm(b-A@a))/mu,len(sel),'AS'),(x,root/mu,len(sol),'exact_GD')]
  rr=[Source((float(v[1]>target)*1e9+v[2],0.,0.),(float(v[1]),0.,0.),(int(v[2]),i),0) for i,v in enumerate(cand)]
  model=Model(rr,0);order=model.sort();best=cand[order[0]]
  hist.append(dict(step=k+1,tol=tol,AS_active=len(sel),rank=rank,TT_storage=storage,AS_cut=cut1,RAD_cut=cut2,SR_error=sr,TT_tail=tail*h,residual=res,bound=cert,target=target,selected=best[3],sort_keys=sum(model.calls),actual_error=float(np.linalg.norm(z-x)),h=h,chi=chi,root_residual=root))
  chosen=best
  if best[3]!='exact_GD' and best[1]<=target:break
  # No path search: tighter global representation from remaining source error budget.
 z,cert,storage,choice=chosen
 return x,z,dict(qd=qd,mt_error=float(np.linalg.norm(mt-sol)),sim_error=float(np.linalg.norm(o+h*coord-sol)),root_residual=root,selected=choice,storage=storage,certificate=cert,approx_error=float(np.linalg.norm(z-x)),sr_error=max(v['SR_error'] for v in hist),sort_keys=sum(v['sort_keys'] for v in hist),AS_active=hist[-1]['AS_active'],rank=hist[-1]['rank']),hist

def run():
 rows=[];histories=[];gdrows=[];cases=[]
 for shape in [(3,3),(3,3,3),(3,3,3,3),(3,3,3,3,3),(8,8),(12,12)]:
  for kind in ['open','tree','cyclic','cut','random']:
   n,es=old.grid(shape,kind,47);cases.append((shape,kind,n,es))
 for idx,(shape,kind,n,es) in enumerate(cases):
  t=n-1;s=0;mu=1/n**2;start=perf_counter();D=incidence(n,es);L=(D.T@D).tocsr();A=L+mu*sp.eye(n);b=np.eye(1,n,t).ravel();B,Q,lab,it,defect=quotient(L,t);q=Q+mu*sp.eye(Q.shape[0]);c=B.T@b;st=B.T@np.eye(1,n,s).ravel();base_ms=(perf_counter()-start)*1000;Dq=D@B;done=[]
  for mode in ['ONL','OMNL','OONL']:
   ts=perf_counter();lu=sla.splu(q.tocsc());dual=split=flux=0.
   if mode=='ONL':
    y=lu.solve(c);dy=-lu.solve(y);dual=float(np.linalg.norm(q@dy+y))
   elif mode=='OMNL':
    yp=lu.solve(c+st);ym=lu.solve(c-st);y=(yp+ym)/2;split=float(np.linalg.norm(q@((yp-ym)/2)-st))
   else:
    m=Dq.shape[0];block=sp.bmat([[mu*sp.eye(len(c)),Dq.T],[Dq,-sp.eye(m)]],format='csc');zz=sla.spsolve(block,np.r_[c,np.zeros(m)]);y=zz[:len(c)];flux=float(np.linalg.norm(zz[len(c):]-Dq@y))
   field,approx,met,hist=feedback(A,b,B,Q,y,mu,mode)
   # Approximate field is accepted for readout only when independently verified using exact source field.
   path,scans=readout(field,es,s,t);apath,_=readout(approx,es,s,t);ap_ok=(apath is None and path is None) or (apath is not None and old.valid(apath,es,s,t) and all(field[v]>field[u] for u,v in zip(apath,apath[1:])))
   if ap_ok:path=apath
   elapsed=(perf_counter()-ts)*1000+base_ms;done.append((mode,field,path,ap_ok,scans,elapsed,dual,split,flux,met));histories.extend(dict(case=idx,mode=mode,**r) for r in hist)
  # Reference only after source solutions.
  ts=perf_counter();full=sla.spsolve(A.tocsc(),b);fullms=(perf_counter()-ts)*1000;ts=perf_counter();bp,vis,bs=old.bfs(n,es,s,t);bfsms=(perf_counter()-ts)*1000
  adj=old.adjlist(n,es);seen={t};qq=deque([t])
  while qq:
   for v in adj[qq.popleft()]:
    if v not in seen:seen.add(v);qq.append(v)
  known=np.array([i in seen for i in range(n)])
  if len(seen)==n:
   perm=np.r_[t,np.arange(n-1)];_,_,Bo,Qo,df0,df1=original_gd(L.toarray()[np.ix_(perm,perm)]);gdrows.append(dict(case=idx,n=n,original_classes=Qo.shape[0],new_classes=Q.shape[0],original_defect=df1))
  for mode,field,path,ap_ok,scans,elapsed,dual,split,flux,met in done:
   valid=old.valid(path,es,s,t) if bp is not None else path is None
   rows.append(dict(case=idx,shape='x'.join(map(str,shape)),kind=kind,mode=mode,n=n,classes=Q.shape[0],iterations=it,defect=defect,valid=valid,all_vertex_correct=int(np.sum((field>0)==known)),reachable=bp is not None,route_length=len(path)-1 if path else -1,shortest_length=len(bp)-1 if bp else -1,field_error=float(np.linalg.norm(field-full)/max(1,np.linalg.norm(full))),residual=float(np.linalg.norm(A@field-b)),bfs_ms=bfsms,full_solve_ms=fullms,source_ms=elapsed,quotient_ms=base_ms,approx_readout_ok=ap_ok,dual_error=dual,split_error=split,flux_error=flux,**met))
  print(idx,shape,kind,n,Q.shape[0],flush=True)
 pd.DataFrame(rows).to_csv(P/'results.csv',index=False);pd.DataFrame(histories).to_csv(P/'feedback.csv',index=False);pd.DataFrame(gdrows).to_csv(P/'gd_original_checks.csv',index=False)
if __name__=='__main__':run()
