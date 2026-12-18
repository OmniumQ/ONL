import numpy as np, math, csv, time, itertools, json
from pathlib import Path
from scipy.linalg import expm
P=Path(__file__).resolve().parent
# No Cartesian embeddings. Graphs describe intrinsic incidence or discrete topology.
def graph(n,edges):
 A=np.zeros((n,n));
 for a,b in edges:
  if a!=b:A[a,b]=A[b,a]=1
 return np.diag(A.sum(1))-A
def cycle(n):return [(i,(i+1)%n) for i in range(n)]
def prism(n):return graph(2*n,cycle(n)+[(a+n,b+n) for a,b in cycle(n)]+[(i,i+n) for i in range(n)])
def grid(n,m,twist=False,closed=False):
 e=[]
 for i in range(n):
  for j in range(m):
   a=i*m+j
   if j+1<m:e.append((a,a+1))
   elif closed:e.append((a,i*m))
   e.append((a,((i+1)%n)*m+(m-1-j if twist and i==n-1 else j)))
 return graph(n*m,e)
def suspension(n):return graph(n+2,cycle(n)+[(i,c) for i in range(n) for c in (n,n+1)])
def ico():return graph(12,cycle(5)+[(a+5,b+5) for a,b in cycle(5)]+[(i,i+5) for i in range(5)]+[(i,5+(i-1)%5) for i in range(5)]+[(i,10) for i in range(5)]+[(i+5,11) for i in range(5)])
G={'cube':prism(4),'tetrahedron':graph(4,itertools.combinations(range(4),2)),'octahedron':suspension(4),'icosahedron':ico(),'dodecahedron':graph(20,cycle(10)+[(i,i+10) for i in range(10)]+[(10+i,10+(i+2)%10) for i in range(10)]),'triangular_prism':prism(3),'hexagonal_prism':prism(6),'sphere_discrete':suspension(12),'torus_grid':grid(6,5,closed=True),'mobius_grid':grid(6,5,twist=True),'helix_path':graph(24,[(i,i+1) for i in range(23)]),'cylinder_grid':grid(6,5)}
# Root spectral measure: root is a chosen incidence seed, not a new Omega.
S={}
for name,L in G.items():
 l,U=np.linalg.eigh(L); S[name]=(l,U[0,:]**2)
Z=np.diag([1.,-1.]); X=np.array([[0.,1.],[1.,0.]])
I=np.eye(2); D=np.array([[0.,0.],[1.,0.]])
def chart(t,s):
 o=.04+.015*s+.008*np.sin(9*t);h=.04*(1+.2*s+.1*np.cos(7*t));u=(t-o)/h;n=math.floor(u);return o,h,u,n,u-n
# each extra graph factor is an intrinsic two-state source link (L eigenvalues 0,2)
def spectrum(name,d,compressed):
 l,w=S[name];k=d-3
 if compressed:
  j=np.arange(k+1);p=np.array([math.comb(k,int(x))/2**k for x in j]);
 else:
  j=np.array([i.bit_count() for i in range(2**k)]);p=np.full(len(j),2.**(-k))
 return (l[:,None]+2*j).ravel(),(w[:,None]*p).ravel()
def init(mode,d,w):
 if mode=='ONL':v=np.array([1.,.25j],complex)
 elif mode=='OMNL':v=np.array([1.,.25j],complex)/np.sqrt(1.0625)
 else:
  # Archive OONL direct-sum blocks, here dimension d; odd scalar remainder.
  v=np.zeros(d,complex);b=d//2;ww=2.**(-np.arange(1,b+1));last=2.**(-b) if d%2 else 0.;total=ww.sum()+last;ww=ww/total;last=last/total
  for j in range(b):v[2*j:2*j+2]=np.sqrt(ww[j]/2)*np.array([1,1j])
  if d%2:v[-1]=np.sqrt(last)
 return np.sqrt(w[:,None])*v[None,:]
def step(mode,y,l,t,s,dt,d,dense=False):
 o,h,u,n,theta=chart(t,s); a=(.15+.1*h/.04)*l; c=.3*np.sin(u)+.12*s+.025*l; ph=np.exp(-1j*dt*a);out=y.copy()
 if mode=='ONL':
  # E^2=0. A nonunitary algebraic flow, not quantum evolution.
  if dense:
   for j in range(len(l)):out[j]=(np.eye(2)-1j*dt*c[j]*D)@y[j]
  else:out[:,1]=y[:,1]-1j*dt*c*y[:,0]
 elif mode=='OMNL':
  # Upper layer eigenbranches first, reconstruct lower scalar and internal state.
  if dense:
   for j in range(len(l)):out[j]=(np.cos(dt*c[j])*I-1j*np.sin(dt*c[j])*X)@y[j]
  else:
   p=np.exp(-1j*dt*c)*(y[:,0]+y[:,1]);m=np.exp(1j*dt*c)*(y[:,0]-y[:,1]);out[:,0]=(p+m)/2;out[:,1]=(p-m)/2
 else:
  # Different internal orientations on each number-line block. Noncommuting in time.
  for j in range(d//2):
   ang=2*np.arctan(1/(j+1))+u*.19+s*.3; cz=c*np.cos(ang);cx=c*np.sin(ang)+.14*np.cos(3*t+j*.31);r=np.hypot(cz,cx);v=y[:,2*j:2*j+2];co=np.cos(dt*r);si=dt*np.sinc(dt*r/np.pi)
   if dense:
    for k in range(len(l)):out[k,2*j:2*j+2]=(co[k]*I-1j*si[k]*(cz[k]*Z+cx[k]*X))@v[k]
   else:out[:,2*j]=co*v[:,0]-1j*si*(cz*v[:,0]+cx*v[:,1]);out[:,2*j+1]=co*v[:,1]-1j*si*(cx*v[:,0]-cz*v[:,1])
 return ph[:,None]*out

def observe(y,mode):
 mass=float(np.vdot(y,y).real);p=float(np.sum(abs(y[:,1::2])**2));return (2*p/mass-1),mass

def density(y):return y.T@y.conj()
def entropy(y):
 rho=density(y);p=np.linalg.eigvalsh(rho);p=p[p>1e-15];return float(-np.sum(p*np.log2(p)))
def state(mode,d,compressed=True,steps=24,dense=False):
 specs={n:spectrum(n,d,compressed) for n in G}; Y={n:init(mode,d,w) for n,(l,w) in specs.items()};s=0.;dt=.24/steps;hs=[];start=time.perf_counter()
 for it in range(steps):
  t=(it+.5)*dt
  # one shared source state; all 12 shapes evolve on the same schedule, then feed back.
  for name,(l,w) in specs.items():Y[name]=step(mode,Y[name],l,t,s,dt,d,dense)
  obs=[observe(v,mode)[0] for v in Y.values()];sn=np.exp(-4*dt)*s+(1-np.exp(-4*dt))*np.tanh(np.mean(obs));hs.append((it+1,t,s,sn,float(np.mean(obs))));s=sn
 return Y,s,time.perf_counter()-start,hs

def save(name,rows):
 with (P/name).open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
if __name__=='__main__':
 rows=[];hist=[];details=[]
 for mode in ['ONL','OMNL','OONL']:
  for d in [3,4,5,6,8,12,16,32,64]:
   y,s,t,h=state(mode,d);referr=serr=tb=stateerr=None
   if d<=12:
    ref,sb,tb,_=state(mode,d,False,dense=False);referr=max(np.linalg.norm(density(y[n])-density(ref[n])) for n in G);serr=abs(s-sb)
    k=d-3;counts=np.array([math.comb(k,j) for j in range(k+1)]);ix=np.array([i.bit_count() for i in range(2**k)]);stateerr=max(np.linalg.norm((y[n].reshape(len(G[n]),k+1,-1)[:,ix,:]/np.sqrt(counts[ix])[None,:,None]).reshape(ref[n].shape)-ref[n]) for n in G)
   num=sum(len(L) for L in G.values());internal=2 if mode!='OONL' else d
   rows.append(dict(mode=mode,d=d,geometry_count=len(G),full_coefficients=num*2**(d-3)*internal,grouped_coefficients=num*(d-2)*internal,seconds=t,baseline_seconds=tb,density_error=referr,reconstructed_state_error=stateerr,source_error=serr,source_final=s,max_norm_deviation=max(abs(observe(v,mode)[1]-(1.0625 if mode=='ONL' else 1)) for v in y.values()),mean_entropy=np.mean([entropy(v) for v in y.values()]) if mode!='ONL' else None))
   for n,v in y.items():details.append(dict(mode=mode,d=d,shape=n,source_observation=observe(v,mode)[0],norm=observe(v,mode)[1],entropy=entropy(v) if mode!='ONL' else None))
   hist.extend(dict(mode=mode,d=d,step=a,t=b,s=c,s_next=e,observation=f) for a,b,c,e,f in h)
   print(mode,d,referr,t,tb,flush=True)
 save('results.csv',rows);save('shape_results.csv',details);save('history.csv',hist)
 # Check each algebra update against generic matrix exponential, including OONL odd scalar.
 checks=[]
 for mode in ['ONL','OMNL','OONL']:
  for d in [3,4,5,6]:
   for t in [.02,.1,.19]:
    l=np.array([0.,2.,5.]);w=np.array([.2,.3,.5]);v=init(mode,d,w);s=.21;dt=.017;o,h,u,n,th=chart(t,s);c=.3*np.sin(u)+.12*s+.025*l;a=(.15+.1*h/.04)*l;v1=step(mode,v,l,t,s,dt,d);v2=[]
    for k in range(3):
     H=a[k]*np.eye(v.shape[1]);
     if mode=='ONL':H=H+c[k]*D
     elif mode=='OMNL':H=H+c[k]*X
     else:
      for j in range(d//2):
       ang=2*np.arctan(1/(j+1))+u*.19+s*.3;H[2*j:2*j+2,2*j:2*j+2]+=c[k]*np.cos(ang)*Z+(c[k]*np.sin(ang)+.14*np.cos(3*t+j*.31))*X
     v2.append(expm(-1j*dt*H)@v[k])
    checks.append(dict(mode=mode,d=d,t=t,error=np.linalg.norm(v1-np.array(v2))))
 save('algebra_checks.csv',checks)
