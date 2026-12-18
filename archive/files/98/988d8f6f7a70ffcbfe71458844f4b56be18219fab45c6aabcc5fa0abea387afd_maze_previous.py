import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla, pandas as pd
from collections import deque
from time import perf_counter
from pathlib import Path
import json
P=Path(__file__).resolve().parent

def grid(shape,kind,seed):
 n=int(np.prod(shape)); g=np.arange(n).reshape(shape); es=[]
 for a in range(len(shape)):
  l=[slice(None)]*len(shape);r=l.copy();l[a]=slice(None,-1);r[a]=slice(1,None);es.extend(zip(g[tuple(l)].ravel(),g[tuple(r)].ravel()))
 es=np.array(es);rng=np.random.default_rng(seed)
 if kind=='cut':
  step=int(np.prod(shape[1:]));return n,es[~((es[:,0]//step==shape[0]//2-1)&(es[:,1]//step==shape[0]//2))]
 if kind=='random':return n,es[rng.random(len(es))<.55]
 if kind in ('tree','cyclic'):
  par=list(range(n));chosen=[];rest=[]
  def root(i):
   while par[i]!=i:par[i]=par[par[i]];i=par[i]
   return i
  for i in rng.permutation(len(es)):
   a,b=map(root,es[i]);
   if a!=b:par[a]=b;chosen.append(i)
   else:rest.append(i)
  if kind=='cyclic':chosen.extend(i for i in rest if rng.random()<.22)
  return n,es[chosen]
 return n,es

def adjlist(n,es):
 a=[[] for _ in range(n)]
 for i,j in es:a[i].append(j);a[j].append(i)
 return a

def bfs(n,es,s,t):
 adj=adjlist(n,es);prev={s:-1};q=deque([s]);scans=0
 while q:
  a=q.popleft()
  if a==t:break
  for b in adj[a]:
   scans+=1
   if b not in prev:prev[b]=a;q.append(b)
 if t not in prev:return None,len(prev),scans
 r=[t]
 while r[-1]!=s:r.append(prev[r[-1]])
 return r[::-1],len(prev),scans

def source(n,es,s,t,method):
 started=perf_counter();m=len(es);B=sp.csr_matrix((np.tile([-1.,1.],m),(np.repeat(np.arange(m),2),es.ravel())),shape=(m,n));mu=1./n**2;e=np.zeros(n);e[t]=1
 A=(B.T@B+mu*sp.eye(n)).tocsc();info={}; adj=adjlist(n,es)
 if method=='ONL':
  lu=sla.splu(A);u=lu.solve(e)
 elif method=='OMNL':
  # eliminate independent interior vertices; upper structure solved first, then back-substitution
  blocked=np.zeros(n,bool);blocked[[s,t]]=True;I=[]
  for i in range(n):
   if not blocked[i]:I.append(i);blocked[i]=True;blocked[adj[i]]=True
  I=np.array(I,dtype=int);K=np.setdiff1d(np.arange(n),I);AI=A[I,:][:,K].tocsc();D=A.diagonal()[I];R=sp.diags(1/D)
  S=(A[K,:][:,K]-AI.T@R@AI).tocsc();lu=sla.splu(S);u=np.empty(n);u[K]=lu.solve(e[K]-AI.T@(e[I]/D));u[I]=(e[I]-AI@u[K])/D;info['coarse_n']=len(K)
 elif method=='OONL':
  # signed inner channel per incident edge; mixed global system
  M=sp.bmat([[mu*sp.eye(n),B.T],[B,-sp.eye(m)]],format='csc');lu=sla.splu(M);sol=lu.solve(np.r_[e,np.zeros(m)]);u=sol[:n];info['flux_residual']=float(np.max(abs(sol[n:]-B@u))) if m else 0.
 info['factor_nnz']=lu.L.nnz+lu.U.nnz;info['field_ms']=(perf_counter()-started)*1000
 v=u/u[t];res=float(np.max(abs(A@u-e)));scans=0
 if v[s]<=0:return None,v,res,info,scans,'zero_source'
 path=[s]
 while path[-1]!=t:
  a=path[-1];nb=adj[a];scans+=len(nb)
  if not nb:return None,v,res,info,scans,'isolated'
  b=max(nb,key=lambda x:v[x])
  if v[b]<=v[a]:return None,v,res,info,scans,'numerical_plateau'
  path.append(b)
  if len(path)>n:return None,v,res,info,scans,'loop'
 return path,v,res,info,scans,'route'

def valid(path,es,s,t):
 if path is None:return False
 edges={tuple(sorted(map(int,e))) for e in es};return path[0]==s and path[-1]==t and all(tuple(sorted((a,b))) in edges for a,b in zip(path,path[1:])) and len(set(path))==len(path)

def cases():
 for shape in [(8,8),(16,16),(32,32),(8,8,8),(5,5,5,5),(4,4,4,4,4),(3,3,3,3,3,3)]:
  for kind in ['open','tree','cyclic','cut','random']:
   for seed in ([11,47,97] if kind in ['tree','cyclic','random'] else [11]):
    n,es=grid(shape,kind,seed);yield 'x'.join(map(str,shape)),kind,seed,n,es,0,n-1
 for n in [64,256,1024,4096,16384]:yield str(n),'chain',0,n,np.column_stack((np.arange(n-1),np.arange(1,n))),0,n-1
 # 2D larger stress tests
 for shape in [(64,64),(128,128)]:
  n,es=grid(shape,'cyclic',47);yield 'x'.join(map(str,shape)),'cyclic',47,n,es,0,n-1

def main():
 results=[];checks=[];example=[]
 for idx,(shape,kind,seed,n,es,s,t) in enumerate(cases()):
  # All three source operations are completed before running reference BFS.
  solved=[];ref=None
  for method in ['ONL','OMNL','OONL']:
   st=perf_counter();path,v,res,info,scans,status=source(n,es,s,t,method);elapsed=(perf_counter()-st)*1000
   solved.append((method,path,v,res,info,scans,status,elapsed))
  st=perf_counter();bp,vis,bs=bfs(n,es,s,t);bt=perf_counter()-st
  # Reference connectivity for ALL starting vertices to the same target.
  adjacency=adjlist(n,es); seen={t}; queue=deque([t])
  while queue:
   for neighbor in adjacency[queue.popleft()]:
    if neighbor not in seen:seen.add(neighbor);queue.append(neighbor)
  known=np.array([i in seen for i in range(n)])
  row0=dict(case=idx,shape=shape,kind=kind,seed=seed,n=n,edges=len(es),reachable=bp is not None,bfs_length=len(bp)-1 if bp else -1,bfs_ms=bt*1000,bfs_visited=vis,bfs_edge_scans=bs)
  for method,path,v,res,info,scans,status,elapsed in solved:
   ok=valid(path,es,s,t) if bp is not None else path is None and status=='zero_source'
   if ref is None:ref=v
   results.append(dict(row0,method=method,ms=elapsed,path_length=len(path)-1 if path else -1,valid=ok,status=status,source_potential=v[s],residual=res,field_delta=float(np.max(abs(v-ref))),readout_edge_scans=scans,all_vertices_correct=int(np.sum((v>0)==known)),**info))
   if idx==1:example.append(dict(method=method,path=[int(i) for i in path] if path else None,potential=v.tolist(),edges=es.tolist()))
  if idx%20==0:print('case',idx,shape,kind,flush=True)
 n,es=grid((6,6,6),'cyclic',47);rng=np.random.default_rng(1980);p=rng.permutation(n);rev=p[es][:,::-1]
 for m in ['ONL','OMNL','OONL']:
  _,a,_,_,_,_=source(n,es,0,n-1,m);_,b,_,_,_,_=source(n,rev,p[0],p[-1],m);checks.append(dict(method=m,check='relabel_and_reverse_edges',max_error=float(np.max(abs(a-b[p])))))
 pd.DataFrame(results).to_csv(P/'results.csv',index=False);pd.DataFrame(checks).to_csv(P/'checks.csv',index=False);(P/'example.json').write_text(json.dumps(example));print('rows',len(results),'valid',sum(r['valid'] for r in results))
if __name__=='__main__':main()
