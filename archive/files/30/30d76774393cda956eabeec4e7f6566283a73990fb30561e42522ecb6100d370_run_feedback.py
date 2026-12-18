import csv,math
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp,simpson
import core as c,wfa_graded as w,tt_tools as tt
P=Path(__file__).parent;T=.2;R=.65;O=2*math.pi/T;Z=np.diag([-1.,1.]);G=c.G;KAP=.12

def save(name,rows):
 with (P/name).open('w',newline='') as f:
  a=csv.DictWriter(f,list(rows[0]));a.writeheader();a.writerows(rows)
def geom(K,q):
 r=R+.1*q
 return {1:math.cos(r),0:1.,-1:math.cosh(r)}[K]
def geo(K,q):return O*(1-geom(K,q))/2
GEO_L=O*.1*math.sinh(.75)
GEO_MAX=O*(math.cosh(.75)-1)/2
FB=c.FB+GEO_L; L=c.L+GEO_L
def D(t):return np.diag(np.exp(np.array([1.,-1.])*.2*np.sin(O*t)))
def Dlog(t):return np.diag(np.array([1.,-1.])*.2*O*np.cos(O*t))
def grav(u):
 v=np.zeros_like(u);v[:,0]=-KAP*Z@u[:,0];return v
def H(M,t,x,om,K,u=None):
 if u is None:u=x
 return M.H(t,x,om,u)+geo(K,c.coeff(t,x)[0])*Z@u+grav(u)
def field(M,t,x,om,K):return -1j*(H(M,t,x,om,K)+c.sat(x))
def ref(M,om,K,case,frame=False,linear=False):
 def fun(t,z):
  x=z.reshape(2,-1);y=D(t)@x if frame else x
  v=-1j*(H(M,t,y,om,K)+(0 if linear else c.sat(y)))
  return (np.linalg.solve(D(t),v)-Dlog(t)@x if frame else v).ravel()
 s=solve_ivp(fun,(0,T),M.init(case).ravel(),method='DOP853',rtol=2e-10,atol=2e-12,dense_output=True,max_step=min(.01,.5/om));assert s.success;return s

def wrhs(t,x,om,K,k):
 H,e=w.rhs(t,x,om,k);A=[geo(K,x.q())*Z@a for a in x.A];A[0]=A[0]-KAP*Z@x.A[0]
 return w.add([(1,H),(1,w.W(A,x.M))],k,cut=0.),e
def wstep(t,x,om,K,k,h):
 a,_=wrhs(t,x,om,K,k);mid=w.add([(1,x),(-.5j*h,a)],k);b,_=wrhs(t+h/2,mid,om,K,k);return w.add([(1,x),(-1j*h,b)],k)
def wcert(t,x,z,om,K,h):
 mid=w.add([(.5,x),(.5,z)],cut=0.);v=w.add([(-1/h,x),(1/h,z)],cut=0.)
 a,e=wrhs(t+h/2,mid,om,K,mid.k+3);r=w.add([(1j,v),(-1,a)],cut=0.).norm()
 Cmax=1.2*c.AB+c.TH+c.m.cb(c.m.bf)+c.m.cb(c.m.cf)+GEO_MAX+KAP
 nv=v.norm();nm=mid.norm();Mt=7*c.TH+abs(om)*(c.m.cb(c.m.bf)+c.m.cb(c.m.cf));B=v.energy_norm()+(Cmax+1.5*G)*nv+(Mt+FB*nv)*(nm+h*nv/2)
 return h*(r+e)+h*h*B/4

def adapt(M,om,K,case,h=.0025,delta=2e-5):
 x=M.init(case);old=np.zeros(M.n,bool);old[0]=1;bd=0.;tr=[];cap=M.deg<=3
 masks=[(N,k,np.array([len(s)<=k and all(i<N for i in s) for s in M.w])) for N in (1,2,3) for k in (1,2,3)]
 for j in range(round(T/h)):
  t=j*h;v=field(M,t,x,om,K);v[:,~cap]=0;mid=x+h*v/2;b=field(M,t+h/2,mid,om,K);b[:,~cap]=0;z=x+h*b
  opts=[]
  for N,k,mask in masks:
   J=c.nn(z[:,~mask]);
   if J<=delta:opts.append((mask.sum()+.25*np.count_nonzero(mask!=old),J,N,k,mask))
  _,J,N,k,mask=min(opts,key=lambda v:v[:4]);mid=(x+z)/2;v=(z-x)/h;tm=t+h/2;nv=c.nn(v);nm=c.nn(mid)
  r=c.nn(1j*v-H(M,tm,mid,om,K)-c.sat(mid));B=c.nn(H(M,tm,mid,om,K,v))+1.5*G*nv+(7*c.TH+om*(c.m.cb(c.m.bf)+c.m.cb(c.m.cf))+FB*nv)*(nm+h*nv/2)
  bd+=h*r+h*h*B/4+J;x=z.copy();x[:,~mask]=0;old=mask
  tr.append(dict(step=j+1,N=N,k=k,active=2*int(mask.sum()),q=c.coeff(t+h,x)[0],radius=R+.1*c.coeff(t+h,x)[0],jump=J,bound=math.exp(L*T)*bd))
 return x,math.exp(L*T)*bd,tr

rows=[];traces=[];integrals=[];frames=[];wrows=[];ttrows=[]
for kind in ('full','sym'):
 M=c.Model(6,kind);C=c.Model(5,kind)
 for K in (-1,0,1):
  for case in (0,1):
   om=(20,80)[case];sol=ref(M,om,K,case);x=sol.y[:,-1].reshape(2,-1);co=ref(C,om,K,case).y[:,-1].reshape(2,-1);fr=ref(M,om,K,case,True);lin=ref(M,om,K,case,False,True).y[:,-1].reshape(2,-1)
   y=D(T)@fr.y[:,-1].reshape(2,-1);z,bd,tr=adapt(M,om,K,case);e=c.nn(x-z);assert e<=bd+1e-9 and c.nn(x-y)<1e-8
   rows.append(dict(kind=kind,K=K,case=case,omega=om,dimension=2*M.n,norm=c.nn(x),coordinate_error=c.nn(x-y),nonlinear_difference=c.nn(x-lin),refinement=c.nn(x-c.pad(co,M.n)),error=e,bound=bd,peak_active=max(v['active'] for v in tr),min_N=min(v['N'] for v in tr),max_N=max(v['N'] for v in tr),min_k=min(v['k'] for v in tr),max_k=max(v['k'] for v in tr)))
   traces.extend(dict(kind=kind,K=K,case=case,**v) for v in tr)
   def integ(n):
    ts=np.linspace(0,T,n);ys=sol.sol(ts).T.reshape(-1,2,M.n);val=[]
    for t,v in zip(ts,ys):val.append(float(np.vdot(v,M.H(t,v,om)+c.sat(v)+grav(v)).real)*c.coeff(t,v)[0]*O)
    return float(simpson(val,x=ts))
   a,b=integ(201),integ(401);integrals.append(dict(kind=kind,K=K,case=case,integral=b,quadrature_difference=abs(a-b)))
   for t in (.03,.077,.141):
    v=fr.sol(t).reshape(2,-1);frames.append(dict(kind=kind,K=K,case=case,t=t,metric_norm_error=abs(float(np.vdot(v,D(t).T@D(t)@v).real)-1)))
   if kind=='full' and case==0:
    W=w.initial(3,case);total=0.;peak=0;h=.005;ks=[]
    for j in range(round(T/h)):
     t=j*h;zz=wstep(t,W,om,K,3,h);total+=wcert(t,W,zz,om,K,h);W,J,k,r,_=w.policy(zz,2e-5,W);total+=J;peak=max(peak,W.stored());ks.append(k)
    ew=c.nn(W.dense(M.w)-x);bw=math.exp(L*T)*total;assert ew<=bw+1e-8
    wrows.append(dict(K=K,case=case,omega=om,steps=round(T/h),peak_storage=peak,min_k=min(ks),max_k=max(ks),error=ew,bound=bw))
    zz=W.dense(c.Model(3).w);ts=[c.tt_from(v,3) for v in zz];nt=math.sqrt(sum(tt.norm(a)**2 for a in ts));et=math.sqrt(sum(sum(tt.nt(tt.energy(a))**2 for p,a in b.items() if p) for b in ts));assert abs(nt-W.norm())<1e-10 and abs(et-W.energy_norm())<1e-9
    ttrows.append(dict(K=K,norm_difference=abs(nt-W.norm()),energy_difference=abs(et-W.energy_norm()),storage=sum(tt.storage(a) for a in ts)))
   for n,r in [('feedback_dynamic.csv',rows),('feedback_trace.csv',traces),('feedback_integral.csv',integrals),('feedback_metric.csv',frames),('feedback_wfa.csv',wrows),('feedback_tt.csv',ttrows)]:
    if r:save(n,r)
   print(kind,K,case,e,bd,b,flush=True)
print('DONE',len(rows),len(wrows),'L',L,flush=True)
