from run import *
from core import residual
# Previous successful source choice is reused unless invalid, or periodic reselection.
def fastpolicy(z,tol,old,previous,step):
 if previous is not None and step%8!=0:
  k,cap=previous;k=min(k,z.k);b=canonical(*combine([(1,z)],k),cut=1e-13,cap=cap);j=diff(z,b)
  if j<=tol:return b,j,k,cap,1
  a,j,k,cap,n=policy(z,tol,old);return a,j,k,cap,n+1
 return policy(z,tol,old)

def run_warm(om,c,k,h,tol,warm):
 x=initial(k,c);prev=None;cost=0;peak=0;b=0.;trace=[];ts=time.perf_counter()
 for j in range(round(T/h)):
  t=j*h;z=rk(t,x,h,om,k);loc,r,nl=cert(t,x,z,h,om)
  if warm:z,jump,pk,cap,n=fastpolicy(z,tol,x,prev,j)
  else:z,jump,pk,cap,n=policy(z,tol,x)
  prev=(pk,cap);b+=loc+jump;peak=max(peak,z.stored());cost+=n;x=z
  trace.append(dict(step=j+1,degree=pk,rank_cap=cap,states=x.dim(),q=x.q(),jump=jump,bound=math.exp(L*T)*b,candidates=n))
 return x,math.exp(L*T)*b,time.perf_counter()-ts,peak,cost,trace

if __name__=='__main__':
 rows=[];tr=[];refmod=Model(6);guard=Model(7)
 for c in (0,1):
  om=80;k=3;h=.0025;tol=2e-5;ref=refmod.ref(om,c)
  for warm in (False,True):
   a,b,sec,peak,work,trace=run_warm(om,c,k,h,tol,warm);err=nn(a.dense(refmod.w)-ref);rows.append(dict(omega=om,case=c,method='warm' if warm else 'exhaustive',k=k,h=h,tol=tol,error=err,bound=b,seconds=sec,peak_coeff=peak,candidates=work,passed=bool(err<=b+1e-10),target_001=bool(b<=.01)))
   tr.extend(dict(case=c,method='warm' if warm else 'exhaustive',**r) for r in trace)
  print('warm',c,rows[-2:],flush=True)
 save('warm.csv',rows);save('warm_trace.csv',tr)
