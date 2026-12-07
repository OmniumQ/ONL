from core import *
# dynamic choice of alphabet size and degree; common target and error budget.
small=Model(3);guard=Model(6);rr=[];tr=[];angular=[];cand=[(N,k,np.array([len(w)<=k and all(i<N for i in w) for w in small.w])) for N in (1,2,3) for k in (0,1,2,3)]
for om in (20,80,320):
 for c in (0,1):
  ref=guard.ref(om,c);x=small.init(c);old=np.zeros(small.n,bool);old[0]=True;cum=0.;cost=0;changes=0;states=set();delta=1e-4
  for j in range(round(T/h)):
   t=j*h;p=x+h/2*small.f(t,x,om);z=x+h*small.f(t+h/2,p,om);valid=[]
   for N,k,mask in cand:
    loss=nn(z[:,~mask]);v=2*int(mask.sum())+.5*int(np.count_nonzero(mask!=old))
    if loss<=delta+1e-12:valid.append((v,N,k,mask,loss))
   v,N,k,mask,loss=min(valid,key=lambda a:(a[0],a[1],a[2]));cum+=residual(guard,t,x,z,om,h)+loss;cost+=2*int(mask.sum());changes+=int(np.count_nonzero(mask!=old));states.add((N,k));x=z.copy();x[:,~mask]=0;old=mask;tr.append(dict(omega=om,case=c,step=j+1,N=N,k=k,active=2*int(mask.sum()),loss=loss,q=coeff(t+h,x)[0],theta=coeff(t+h,x)[2]))
  err=nn(pad(x,guard.n)-ref);bound=math.exp(L*T)*cum;rr.append(dict(omega=om,case=c,distinct_Nk=len(states),active_steps=cost,switches=changes,error=err,bound=bound,passed=err<=bound+1e-9))
  # static chart transformation: compare covariantly transformed operator and nonlinear map, not change dynamics.
  q,a,theta=coeff(T,x)
  for angle in (0.,math.pi/2,math.pi,.731,37.,300.):
   ph=np.exp(-1j*angle*(small.en[None,:]+np.array([[-1],[1]])));y=ph*x;back=ph.conj()*y;out=ph*small.H(T,x,om,back);errn=abs(nn(y)-nn(x));errnl=nn(sat(y)-ph*sat(x));errq=abs(coeff(T,y)[0]-q);angular.append(dict(omega=om,case=c,angle=angle,norm_error=errn,roundtrip=nn(back-x),nonlinear_covariance=errnl,q_error=errq,operator_norm_difference=abs(nn(out)-nn(small.H(T,x,om))),passed=max(errn,errnl,errq,nn(back-x))<1e-12))
save('source_Nk.csv',rr);save('source_Nk_trace.csv',tr);save('angular.csv',angular)
print('source selection',rr,'angles',len(angular),sum(a['passed'] for a in angular))
# Re-evaluate R5 bound with mathematically bounded remainder after coefficient 159.
import pandas as pd
x=pd.read_csv(D/'degree.csv');cbdeg=lambda a,d:m.cb([(w,c) for w,c in a if len(w)==d]);cds=[1.2*cbdeg(m.a0,d)+cbdeg(m.ac,d)+cbdeg(m.as_,d)+cbdeg(m.bf,d)+cbdeg(m.cf,d)+(1.2*2*m.gamma*m.cb(m.xcoef)*m.cb(m.ycoef) if d==2 else 0) for d in (1,2,3)]
x['bound']=[degree_bound([v*T for v in cds],int(k)) for k in x.k];x['passed']=x['tail']<=x['bound']+1e-10;x.to_csv(D/'degree.csv',index=False)
