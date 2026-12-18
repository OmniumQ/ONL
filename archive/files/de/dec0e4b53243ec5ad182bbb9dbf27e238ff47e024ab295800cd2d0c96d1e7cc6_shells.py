from run import *
from scipy.sparse.csgraph import shortest_path
# Source line index = intrinsic distance from selected seed; all geometries have same abstract Omega label at n=0.
# No x,y,z. Refine equal-index fibers by incidence, preserving internal information.
def partition(L):
 A=np.diag(np.diag(L))-L;n=len(L);dist=shortest_path(A,directed=False,unweighted=True,indices=0).astype(int)
 def basis(lab):
  B=np.eye(int(lab.max())+1)[lab];return B/np.sqrt(B.sum(0))
 B=basis(dist);initial_defect=float(np.linalg.norm(L@B-B@(B.T@L@B)))
 lab=dist.copy()
 while True:
  signatures=[(lab[i],*map(int,np.bincount(lab,weights=A[i],minlength=lab.max()+1))) for i in range(n)];key={s:j for j,s in enumerate(sorted(set(signatures)))};new=np.array([key[s] for s in signatures]);
  if len(key)==len(set(lab)):lab=new;break
  lab=new
 B=basis(lab);Q=B.T@L@B;return dist,lab,B,Q,initial_defect,float(np.linalg.norm(L@B-B@Q))
def lift(L,d):
 for _ in range(d-3):L=np.kron(L,np.eye(2))+np.kron(np.eye(len(L)),np.array([[1.,-1.],[-1.,1.]]))
 return L
def eig(L,seed,mode,d):
 l,U=np.linalg.eigh(L);v=U.T@seed;y=init(mode,d,v*v)*np.sign(v)[:,None];return l,U,y
rows=[];results=[];labels=[]
for d in [3,4,5,6]:
 data={}
 for name,L0 in G.items():
  L=lift(L0,d);dist,lab,B,Q,def0,def1=partition(L);data[name]=(L,B,Q);rows.append(dict(d=d,shape=name,vertices=len(L),source_distance_classes=len(set(dist)),refined_source_classes=Q.shape[0],distance_only_defect=def0,refined_defect=def1));
  if d==3:
   for v in range(len(L)):labels.append(dict(shape=name,seed_vertex=0,vertex=v,source_index=int(dist[v]),negative_label='-0' if dist[v]==0 else '-'+str(dist[v]),positive_label='+0' if dist[v]==0 else '+'+str(dist[v]),fiber=int(lab[v]),source='Omega0'))
 for mode in ['ONL','OMNL','OONL']:
  out=[]
  for reduced in [False,True]:
   systems={};s=0.;dt=.01
   for name,(L,B,Q) in data.items():
    seed=np.eye(len(L))[:,0];l,U,y=eig(Q if reduced else L,B.T@seed if reduced else seed,mode,d);systems[name]=[l,U,y]
   start=time.perf_counter()
   for it in range(24):
    t=(it+.5)*dt
    for name,(l,U,y) in systems.items():systems[name][2]=step(mode,y,l,t,s,dt,d)
    obs=np.mean([observe(v[2],mode)[0] for v in systems.values()]);s=np.exp(-4*dt)*s+(1-np.exp(-4*dt))*np.tanh(obs)
   elapsed=time.perf_counter()-start
   physical={n:(data[n][1] if reduced else np.eye(len(data[n][0])))@U@y for n,(l,U,y) in systems.items()};out.append((physical,s,elapsed))
  a,sa,ta=out[0];b,sb,tb=out[1];results.append(dict(d=d,mode=mode,full_source_vertices=sum(len(x[0]) for x in data.values()),reduced_source_vertices=sum(len(x[2]) for x in data.values()),max_lifted_error=max(np.linalg.norm(a[n]-b[n]) for n in G),source_error=abs(sa-sb),full_evolution_s=ta,reduced_evolution_s=tb));
save('source_shells.csv',rows);save('source_line_labels.csv',labels);save('source_shell_evolution.csv',results)
print('max full-state',max(r['max_lifted_error'] for r in results));print('max defects',max(r['distance_only_defect'] for r in rows),max(r['refined_defect'] for r in rows)); print(open(P/'source_shell_evolution.csv').read())
