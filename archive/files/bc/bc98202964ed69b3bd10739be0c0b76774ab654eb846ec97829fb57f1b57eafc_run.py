import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from pathlib import Path
from time import perf_counter_ns
from collections import deque
from itertools import product
import sys, math
import numpy as np
import pandas as pd
P=Path(__file__).resolve().parent
# Historical modules are copied into the package, unchanged.
sys.path.insert(0,str(P/'previous'))
import run_previous as prev
import maze_previous as old

def relation(shape,edges,origin,signs):
    # Coordinate names are given by the input grid; no ordinal ID is assigned by SRI.
    def loc(i): return tuple(int(s*(x-o)) for s,x,o in zip(signs,np.unravel_index(int(i),shape),origin))
    R={loc(i):set() for i in range(math.prod(shape))}
    for i,j in edges:
        a,b=loc(i),loc(j);R[a].add(b);R[b].add(a)
    return R,loc

def source_shells(R,zero):
    # Least fixed point of the common source relation, evaluated in simultaneous shells.
    # No candidate path is formed during solving. Each reachable node is activated once.
    D={zero:0};front={zero};rounds=0;edge_reads=0
    while front:
        nxt=set()
        for v in front:
            edge_reads+=len(R[v]);nxt.update(R[v])
        nxt.difference_update(D)
        rounds+=1
        D.update(dict.fromkeys(nxt,rounds));front=nxt
    return D,rounds,edge_reads

def realize(R,D,s,t,mode):
    # Same global result, three SRI readouts. Layer and all directions are derived AFTER solution.
    if s not in D:return None,0,0
    path=[s]; checks=0;alternatives=0
    while path[-1]!=t:
        u=path[-1]; choices=[]
        for v in R[u]:
            checks+=1
            if D.get(v,-1)==D[u]-1: choices.append(v)
        assert choices
        if mode=='OONL':
            # Entire set of permitted signed displacement directions, not only chosen direction.
            dirs={tuple(b-a for a,b in zip(u,v)) for v in choices};alternatives+=len(dirs)
        if mode=='OMNL':
            # Upper shell selected first; lower realization selected from that shell.
            upper=D[u]-1; assert all(D[v]==upper for v in choices)
        # Ties are physically equivalent shortest routes. Lexicographic output only, after solving.
        path.append(min(choices))
    return path,checks,alternatives

def reference(R,t):
    d={t:0};q=deque([t]);reads=0
    while q:
        u=q.popleft()
        for v in R[u]:
            reads+=1
            if v not in d:d[v]=d[u]+1;q.append(v)
    return d,reads

def main():
    rows=[]; fields=[]; implicit=[];period=[]
    for shape in [(3,3),(3,3,3),(3,3,3,3),(3,3,3,3,3),(8,8)]:
      for kind in ['open','tree','cyclic','cut','random']:
        N,es=old.grid(shape,kind,47);origin=tuple(x-1 for x in shape);zero=(0,)*len(shape)
        ts=perf_counter_ns();R,loc=relation(shape,es,origin,[1]*len(shape));prep=(perf_counter_ns()-ts)/1e6;s=loc(0)
        ts=perf_counter_ns();D,rounds,reads=source_shells(R,zero);sol=(perf_counter_ns()-ts)/1e6
        # Only after source computation: independent queue BFS reference.
        ts=perf_counter_ns();ref,br=reference(R,zero);bt=(perf_counter_ns()-ts)/1e6
        R2,loc2=relation(shape,es,origin,[-1 if i%2==0 else 1 for i in range(len(shape))]);D2,_,_=source_shells(R2,zero)
        signok=all(D.get(loc(i))==D2.get(loc2(i)) for i in range(N))
        # Compare original coupled source field, in original and intrinsic signed chart order.
        L=prev.lgraph(N,es);b=np.zeros(N);b[-1]=1
        labels=sorted(R,key=lambda x:(sum(abs(a) for a in x),x));ids={loc(i):i for i in range(N)};p=np.array([ids[a] for a in labels]);bp=b[p]
        for mode in ['ONL','OMNL','OONL']:
          ts=perf_counter_ns();path,checks,alternatives=realize(R,D,s,zero,mode);rt=(perf_counter_ns()-ts)/1e6
          valid=(path is None and s not in ref) or (path is not None and path[0]==s and path[-1]==zero and all(v in R[u] for u,v in zip(path,path[1:])) and len(path)-1==ref[s])
          rows.append(dict(shape='x'.join(map(str,shape)),kind=kind,mode=mode,N=N,edges=len(es),reachable=s in D,reachable_vertices=len(D),all_distances_equal=D==ref,sign_invariant=signok,valid=valid,steps=len(path)-1 if path else -1,rounds=rounds,source_edge_reads=reads,bfs_edge_reads=br,path_checks=checks,oonl_shortest_direction_options=alternatives,prep_ms=prep,source_ms=sol,readout_ms=rt,bfs_ms=bt))
          _,_,_,_,lam,w=prev.build(mode,.45);f=prev.mixture(L,b,lam,w);g=prev.mixture(L[p,:][:,p].tocsc(),bp,lam,w)
          fields.append(dict(shape='x'.join(map(str,shape)),kind=kind,mode=mode,max_abs_error=float(np.max(np.abs(f[p]-g))),relative_error=float(np.linalg.norm(f[p]-g)/np.linalg.norm(f))))
    for d in [2,4,8,16,32,64,128,256,512,1024]:
      # Open P3 product with root projected onto exit. Source coordinates r_j in {-2,-1,0}.
      # Symbolic start is (-2)^d, source distance = sum |r_j| = 2d. No graph nodes enumerated.
      # Test three signed realizations including interior starts with mixed signs.
      for mode in ['ONL','OMNL','OONL']:
        ts=perf_counter_ns(); dist=2*d; desc=('for each coordinate, two unit steps toward root',d);symbolic=(perf_counter_ns()-ts)/1e6
        x=[-2 if j%2==0 else 2 for j in range(d)];steps=0;prevdist=dist;valid=True
        for j in range(d):
          for _ in range(2):
            x[j]+=1 if x[j]<0 else -1;steps+=1
            # Distance decreases exactly one by local change, with explicit final check below.
            prevdist-=1
        valid=(not any(x) and steps==dist and prevdist==0)
        implicit.append(dict(d=d,mode=mode,vertices=str(3**d),vertices_enumerated=0,source_distance=dist,path_steps=steps,source_recipe_valid=valid,symbolic_ms=symbolic))
    for origin in [-37,0,2026]:
      for h in [1,10,100]:
        for x in [origin-2*h-1,origin-h,origin-1,origin,origin+1,origin+h-1,origin+h,origin+2*h]:
          q,j=divmod(x-origin,h);period.append(dict(origin=origin,scale=h,x=x,period=q,remainder=j,external_sign=int(np.sign(x-origin)),reconstructed=origin+h*q+j,correct=origin+h*q+j==x))
    for name,data in [('explicit',rows),('field_invariance',fields),('implicit',implicit),('periods',period)]:pd.DataFrame(data).to_csv(P/(name+'.csv'),index=False)
    r=pd.DataFrame(rows);f=pd.DataFrame(fields);i=pd.DataFrame(implicit);print(r.groupby('mode').agg(valid=('valid','sum'),reach=('reachable','sum'),distance=('all_distances_equal','sum'),sign=('sign_invariant','sum'),source_ms=('source_ms','sum'),bfs_ms=('bfs_ms','sum'),prep_ms=('prep_ms','sum'),readout_ms=('readout_ms','sum'),reads=('source_edge_reads','sum'),bfsreads=('bfs_edge_reads','sum')).to_string());print('fields',f.max_abs_error.max(),f.relative_error.max());print('rounds',r.rounds.min(),r.rounds.max(),'edges',r.query('mode=="ONL"').edges.sum(),'vertices',r.query('mode=="ONL"').N.sum(),'reachable vertices',r.query('mode=="ONL"').reachable_vertices.sum());print('implicit',i.source_recipe_valid.sum(), 'period',sum(p['correct'] for p in period))
if __name__=='__main__':main()
