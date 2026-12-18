import sys,itertools,time,csv,math,json
from pathlib import Path
import numpy as np
from scipy.spatial import ConvexHull
P=Path(__file__).resolve().parent;sys.path.insert(0,str(P/'source'))
import integrate as old
R=old.R; rng=np.random.default_rng(20261211)
def write(name,rows):
 with (P/name).open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def norm(a):return float(np.linalg.norm(a))
def bits(n):return np.array(list(itertools.product([-1.,1.],repeat=n))).reshape(2**n,n)
def normalize(x):
 x=np.array(x,float);x=x-x.mean(0);return x/np.sqrt(np.mean(np.sum(x*x,axis=1)))
a=np.arange(16)*2*np.pi/16;b=np.arange(12)*2*np.pi/12;u,v=np.meshgrid(a,b);u=u.ravel();v=v.ravel();t=np.linspace(0,4*np.pi,96);z=np.linspace(-1,1,96);f=(1+np.sqrt(5))/2
ico=np.array([(0,s,t*f) for s,t in itertools.product([-1,1],repeat=2)]);ico=np.concatenate([np.roll(ico,k,axis=1) for k in range(3)]);dod=ico[ConvexHull(ico).simplices].mean(1)
def prism(n):return [(np.cos(x),np.sin(x),z) for x in np.arange(n)*2*np.pi/n for z in (-.6,.6)]
G={k:normalize(x) for k,x in {'cube':bits(3),'tetrahedron':bits(3)[np.prod(bits(3),axis=1)>0],'octahedron':np.r_[np.eye(3),-np.eye(3)],'icosahedron':ico,'dodecahedron':dod,'triangular_prism':prism(3),'hexagonal_prism':prism(6),'sphere_sample':np.c_[np.sqrt(1-z*z)*np.cos(np.arange(96)*np.pi*(3-np.sqrt(5))),np.sqrt(1-z*z)*np.sin(np.arange(96)*np.pi*(3-np.sqrt(5))),z],'torus_sample':np.c_[(2+.6*np.cos(v))*np.cos(u),(2+.6*np.cos(v))*np.sin(u),.6*np.sin(v)],'mobius_sample':[( (1+w*np.cos(x/2))*np.cos(x),(1+w*np.cos(x/2))*np.sin(x),w*np.sin(x/2)) for x in a for w in np.linspace(-.3,.3,9)],'helix_sample':np.c_[np.cos(t),np.sin(t),t/6],'cylinder_sample':[(np.cos(x),np.sin(x),z) for x in a for z in np.linspace(-1,1,8)]}.items()};N=len(G)
def rotate(d,angle):
 Q=np.eye(d)
 for k in range(d-1):
  c,s=np.cos(angle*(1+.17*k)),np.sin(angle*(1+.17*k));Q[:,[k,k+1]]=Q[:,[k,k+1]]@np.array([[c,-s],[s,c]])
 return Q
def fct(x,k,Q,a,scale,origin):
 w=scale*(k@Q);return np.exp(1j*(k@origin))*np.exp(1j*(w[...,:3]@x.T)).mean(-1)*np.cos(a*w[...,3:]).prod(-1)
def direct(x,k,Q,a,scale,origin):
 b=bits(Q.shape[0]-3)*a;y=np.c_[np.repeat(x,len(b),axis=0),np.tile(b,(len(x),1))];y=scale*(y@Q.T)+origin;return np.exp(1j*(k@y.T)).mean(-1)
def bench(fn,reps=3):
 v=fn();ts=[]
 for _ in range(reps):
  t=time.perf_counter();fn();ts.append(time.perf_counter()-t)
 return v,float(np.median(ts))
if __name__=='__main__':
 geo=[];gb=[];a=.5
 for d in [3,4,5,6]:
  for name,x in G.items():
   for sign in [-1,1]:
    for t in np.linspace(0,.2,5):
     o,h,scale,*_=old.chart(t,.2);Q=rotate(d,sign*(.2+4*t));k=rng.normal(size=(8,d));origin=np.zeros(d);origin[0]=o;y=direct(x,k,Q,a,scale,origin);z=fct(x,k,Q,a,scale,origin);geo.append(dict(d=d,shape=name,sign=sign,t=t,points=len(x)*2**(d-3),error=float(np.max(abs(y-z))),orthogonality=norm(Q.T@Q-np.eye(d))))
 for d in [3,4,5,6,8,10,12,14,16,20,64,256]:
  x=G['cube'];Q=rotate(d,.41);k=rng.normal(size=(32,d));origin=np.zeros(d);fa,tf=bench(lambda:fct(x,k,Q,a,1.,origin));count=len(x)*2**(d-3);tb=err=None
  if d<=16:
   da,tb=bench(lambda:direct(x,k,Q,a,1.,origin));err=float(np.max(abs(fa-da)))
  gb.append(dict(d=d,points=count,factor_count=len(x)+d-3,dense_s=tb,factor_s=tf,speedup=tb/tf if tb else None,error=err))
 write('geometry_checks.csv',geo);write('geometry_bench.csv',gb)
 print('geometry',len(geo),max(v['error'] for v in geo),flush=True)
