import csv,json,math,time,importlib.util
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize_scalar
P=Path(__file__).parent
def load(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
u=load('ucm',P/'ONL_UCM_BIRLESIK_R01/run.py');root=load('root_family',P/'ONL_ROOT_ABCD_R03/run.py');oo=load('oonl_family',P/'OONL_SUREKLI_R03/run.py')
labels=['ONL','OMNL','OONL','ROOT-A','ROOT-B','ROOT-C','ROOT-D'];T=u.T;eta=.12;D=oo.grid(16);e=oo.rot(D[(np.arange(len(D))*37)%len(D)],np.array([1,1,1])/np.sqrt(3),.39);rk=np.array([1,2,3])/np.sqrt(14);rl=np.array([-2,1,1])/np.sqrt(6)
def readings(t,q):
 out=[]
 for j,Q in enumerate(q):
  if j<3:
   v=oo.rot(D,rk,2*np.pi*23*t+.3*Q)*(1+.2*np.sin(2*np.pi*11*t+D[:,0]+Q))[:,None];w=oo.rot(e,rl,2*np.pi*31*t+.4*Q)*(1+.15*np.cos(2*np.pi*13*t+e[:,1]-Q))[:,None]
   al=.27*np.tanh(2*np.sin(2*np.pi*17*t+2*D[:,0]+Q));be=.26*np.tanh(2*np.cos(2*np.pi*19*t+2*e[:,1]-Q));ga=.29*np.sin(2*np.pi*7*t+D[:,2]-e[:,2]+Q)
   a=2+.15*D[:,2]+.1*np.cos(2*np.pi*2*t)+.05*Q;b=3+.2*e[:,0]+.1*np.sin(2*np.pi*2*t)+.03*Q
   wt=1+.2*D[:,0]+.15*e[:,2];wt/=wt.sum();chi=.2*np.sin(2*np.pi*7*t)+.1*D[:,2]+.04*Q;o=10+.4*np.sin(2*np.pi*3*t)+.1*Q;h=2+.3*np.cos(2*np.pi*5*t)+.05*Q
   a=(o+h*a-o)/h;b=(o+h*b-o)/h;data=np.column_stack((a,b,v,w,al,be,ga,wt,chi,np.full(len(D),o),np.full(len(D),h)))
   R=oo.closed(data,0 if j==0 else 1,j==2);M=np.einsum('n,nij->ij',wt,R);s=M[:,0].real;inner=np.linalg.norm(M[:,1:],axis=1);qd=(M[3,0]+M[3,1:]@np.array([.2,.3,.4])).real;target=np.tanh(qd-.6)
  else:
   a,b,v,w,c,err=root.fields(D,t,Q,23);R,X,Y,inv=root.compute('ABCD'[j-3],a,b,v,w,c,Q);s,inner=root.summary(R);target=np.tanh(.15*(s[0]-5)+.10*(s[1]+1)+.10*(s[2]-6)+.6*(s[3]-2/3)+.10*inner[2]);qd=s[3]
  out.append((float(target),*map(float,s),*map(float,inner),float(qd)))
 return np.array(out)
class Extended(u.System):
 def __init__(self,p,K,k,overlay):super().__init__(p,K,k,.12,.2);self.overlay=overlay
 def loc(self,t,x):
  y=super().loc(t,x)
  if self.overlay:y-=1j*eta*readings(t,u.qval(x))[:,0,None,None]*u.Z[None,:,None]*x
  return y
 def order(self,t,x):
  order,calls=super().order(t,x)
  if self.overlay:
   layer=lambda v:0 if v==0 else 1 if v<=3 else 2
   order=sorted(order,key=lambda i:tuple(sorted((layer(self.edges[i][0]),layer(self.edges[i][1])),reverse=True)),reverse=True)
  return order,calls

def write(name,rows):
 with (P/name).open('w') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def pad(x,n):
 y=np.zeros((*x.shape[:-1],n),complex);y[...,:x.shape[-1]]=x;return y

def theory():
 m=u.core.m;C={d:0. for d in (1,2,3)}
 for scale,arr in [(1.2,m.a0),(1,m.ac),(1,m.as_),(1,m.bf),(1,m.cf)]:
  for w,c in arr:C[len(w)]+=scale*abs(c)
 C[2]+=2*1.2*m.gamma*.20*.17
 Ab=2*sum(abs(c) for _,c in m.a0)+2*m.gamma*(2*.20)*(2*.17);Th=2*sum(abs(c) for _,c in m.ac+m.as_)+.18;Gd=np.pi/T*.1*np.sinh(.75)
 L0=2*(Gd+.2+1.2*.65)+2*(.2*Ab+.65*Th+Gd)+.5
 rows=[]
 for k in [1,10]:
  L=L0+8*k*1.12
  for p in [2,3,4,5,6,7,8,10,12,15,20,25,30,40,50]:
   def logb(s):
    b=sum(c*2*np.sinh(s*d) for d,c in C.items());pref=sum(c*np.exp(-s*(p+1-d)) for d,c in C.items());return L*T+np.log(T*pref)+T*b
   opt=minimize_scalar(logb,bounds=(.00001,3),method='bounded');rows.append(dict(k=k,p=p,dimension=28*(3**(p+1)-1),L=L,s=float(opt.x),upper_bound=float(np.exp(opt.fun))))
 write('infinite_bounds.csv',rows);(P/'constants.json').write_text(json.dumps(dict(C=C,L0=L0,Gd=Gd,Ab=Ab,Th=Th),indent=2))

def leakage(p,t,x):
 m=u.core.m;q0=np.sum(u.Z[None,:]*abs(x[:,:,0])**2,axis=1)/np.maximum(1,np.sum(abs(x)**2,axis=(1,2)));out={}
 for node in range(7):
  a=1+.2*q0[node];th=7*t+.65*q0[node];terms=[(w,c*sc) for sc,arr in [(a,m.a0),(np.cos(th),m.ac),(np.sin(th),m.as_),(np.cos(20*t),m.bf),(np.sin(20*t),m.cf)] for w,c in arr]+[((0,1),1j*a*m.gamma*.2*.17),((1,0),-1j*a*m.gamma*.2*.17)]
  for w,c in terms:
   d=len(w);prefix=sum(v*3**(d-1-i) for i,v in enumerate(w))
   for l in range(max(0,p+1-d),p+1):
    target=l+d
    if target not in out:out[target]=np.zeros((7,8,3**target),complex)
    start=(3**l-1)//2;off=prefix*3**l;out[target][node,:,off:off+3**l]+=c*x[node,:,start:start+3**l]
 return math.sqrt(sum(u.norm(v)**2 for v in out.values()))

def main():
 import sys
 theory();rows=[];sectors=[];families=[];hist=[];ends={}
 cases=[(True,0,range(2,6)),(False,0,range(2,6)),(False,-1,range(2,5)),(False,1,range(2,5))]
 for overlay,K,ps in cases:
  k=10 if K==0 else 1;last=None
  for p in ps:
   st=time.perf_counter();S=Extended(p,K,k,overlay);x=S.init(.05,True);ts=np.linspace(0,T,21)
   sol=solve_ivp(lambda t,y:S.rhs(t,y.reshape(x.shape)).ravel(),(0,T),x.ravel(),method='DOP853',rtol=2e-10,atol=2e-12,max_step=.01,t_eval=ts);assert sol.success;z=sol.y.T.reshape(-1,*x.shape);end=z[-1];diff=None if last is None else u.norm(end-pad(last,S.n));last=end;ends[(overlay,K,p)]=end
   leaks=[leakage(p,t,x) for t,x in zip(ts,z)];mass=[u.norm(end[:,:,(3**d-1)//2:(3**(d+1)-1)//2])**2 for d in range(p+1)]
   row=dict(overlay=int(overlay),K=K,k=k,p=p,dimension=end.size,nfev=sol.nfev,norm_drift=float(np.max(abs(np.sum(abs(z)**2,axis=(1,2,3))-1))),adjacent_difference=diff,leak_integral_sampled=float(np.trapz(leaks,dx=T/20)),leak_max_sampled=max(leaks),tail_last=math.sqrt(mass[-1]),seconds=time.perf_counter()-st);rows.append(row);write('convergence.csv',rows)
   for d,v in enumerate(mass):sectors.append(dict(overlay=int(overlay),K=K,p=p,degree=d,mass=v))
   rr=readings(T,u.qval(end));
   for j,name in enumerate(labels):families.append(dict(overlay=int(overlay),K=K,p=p,node=j,model=name,mass=u.norm(end[j])**2,q=float(u.qval(end)[j]),feedback_target=rr[j,0],add=rr[j,1],sub=rr[j,2],mul=rr[j,3],div=rr[j,4],inner_add=rr[j,5],inner_sub=rr[j,6],inner_mul=rr[j,7],inner_div=rr[j,8],QD=rr[j,9]))
   print(row,flush=True);write('sectors.csv',sectors);write('family.csv',families);np.savez_compressed(P/'end_states.npz',**{f'o{o}_K{K}_p{p}':v for (o,K,p),v in ends.items()})
  if overlay:
   p=4;S=Extended(p,K,k,overlay);x=S.init(.05,True)
   for N in [80,160]:
    end,diag,hh=u.solve(S,x,N,.001);ref=ends[(overlay,K,p)];r=dict(overlay=int(overlay),K=K,p=p,N=N,error=u.norm(end-ref),**diag);hist.append(r);write('adaptive.csv',hist);print('adaptive',r,flush=True)
if __name__=='__main__':main()
