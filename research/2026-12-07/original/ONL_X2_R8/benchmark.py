from run import *
from core import residual

def classic(om,c,k,h,guard):
 ts=time.perf_counter();mod=Model(k);x=mod.init(c);b=0.
 for j in range(round(T/h)):
  t=j*h;p=x+h/2*mod.f(t,x,om);z=x+h*mod.f(t+h/2,p,om);b+=residual(guard,t,x,z,om,h);x=z
 return x,math.exp(L*T)*b,time.perf_counter()-ts

rows=[]
for k in (2,3,4):
 mod=Model(k+3)
 for c in (0,1):
  x=initial(k,c)
  for j in range(3):x=rk(j*.015,x,.015,20,k)
  v=x.dense(mod.w);H,e=rhs(.045,x,20,k+3,cut=0.);true=mod.H(.045,v,20)+sat(v);err=nn(H.dense(mod.w)-true);nerr=abs(nn(v)-x.norm());eng=canonical(*combine([(1,energy(x))]),prune=False).dense(mod.w);ee=nn(eng-v*mod.en)
  z=canonical(*combine([(1,x)]),cut=1e-13,cap=1);jerr=diff(x,z);jref=nn(v-z.dense(mod.w));rows.append(dict(k=k,case=c,rhs_error=err,nl_bound=e,norm_error=nerr,energy_error=ee,rank_jump=jerr,jump_reference=jref,jump_difference=abs(jerr-jref),passed=bool(err<=e+1e-12 and max(nerr,ee,abs(jerr-jref))<1e-11)))
save('operator_checks.csv',rows);print('operator checks',len(rows),sum(r['passed'] for r in rows),flush=True);assert all(r['passed'] for r in rows)
rows=[];tr=[];guard=Model(7);refmod=Model(6);refsmall=Model(5)
for om,c in itertools.product((20,80),(0,1)):
 ref=refmod.ref(om,c);ref5=refsmall.ref(om,c);referr=nn(ref[:,:refsmall.n]-ref5)
 for k,h in [(2,.01),(3,.01),(3,.005),(4,.005)]:
  a,b,sec=classic(om,c,k,h,guard);err=nn(np.pad(a,((0,0),(0,refmod.n-a.shape[1])))-ref);rows.append(dict(omega=om,case=c,method='classic',k=k,h=h,tol=0.,error=err,bound=b,seconds=sec,peak_coeff=a.size,final_states='',candidates=0,ref5_6_overlap_error=referr,passed=bool(err<=b+1e-10)))
 for k,h,tol in [(3,.01,2e-5),(3,.005,2e-5),(4,.005,1e-4)]:
  a,b,sec,peak,work,trace=simulate(om,c,k,h,True,tol);err=nn(a.dense(refmod.w)-ref);rows.append(dict(omega=om,case=c,method='WFA_adaptive',k=k,h=h,tol=tol,error=err,bound=b,seconds=sec,peak_coeff=peak,final_states=a.dim(),candidates=work,ref5_6_overlap_error=referr,passed=bool(err<=b+1e-10)))
  tr.extend(dict(omega=om,case=c,k=k,h=h,tol=tol,**z) for z in trace)
 print('finished',om,c,'all pass',all(r['passed'] for r in rows),flush=True);save('results.csv',rows);save('trace.csv',tr)
for om,c in ((20,0),(80,1)):
 a,b,sec,peak,work,trace=simulate(om,c,4,.005,False,0.);ref=refmod.ref(om,c);err=nn(a.dense(refmod.w)-ref);rows.append(dict(omega=om,case=c,method='WFA_fixed',k=4,h=.005,tol=0.,error=err,bound=b,seconds=sec,peak_coeff=peak,final_states=a.dim(),candidates=work,ref5_6_overlap_error='',passed=bool(err<=b+1e-10)))
save('results.csv',rows);save('trace.csv',tr)
matched=[]
for om,c in itertools.product((20,80),(0,1)):
 for target in (.01,.02):
  for method in ('classic','WFA_adaptive'):
   cand=[r for r in rows if r['omega']==om and r['case']==c and r['method']==method];feas=[r for r in cand if r['bound']<=target];best=min(feas,key=lambda r:r['seconds']) if feas else None
   matched.append(dict(omega=om,case=c,target=target,method=method,feasible=len(feas),error=best['error'] if best else '',bound=best['bound'] if best else '',seconds=best['seconds'] if best else '',peak_coeff=best['peak_coeff'] if best else '',candidate_grid_seconds=sum(r['seconds'] for r in cand)))
save('matched.csv',matched);print('ALL',len(rows),sum(r['passed'] for r in rows),flush=True)
