from run_r02 import *
import pandas as pd
from scipy.integrate import solve_ivp
# conservative analytic bound for added family feedback: derivative <=20 on [-1,1].
r=pd.read_csv(P/'infinite_bounds.csv');r['family_L']=r.L+2*eta*20;r['family_upper_bound']=r.upper_bound*np.exp(2*eta*20*T);r.to_csv(P/'infinite_bounds.csv',index=False)
rows=pd.read_csv(P/'convergence.csv');sectors=pd.read_csv(P/'sectors.csv');families=pd.read_csv(P/'family.csv');ends=dict(np.load(P/'end_states.npz'));last=ends['oTrue_K0_p5']
for p in (6,7):
 st=time.perf_counter();S=Extended(p,0,10,True);x=S.init(.05,True);ts=np.linspace(0,T,21)
 sol=solve_ivp(lambda t,y:S.rhs(t,y.reshape(x.shape)).ravel(),(0,T),x.ravel(),method='DOP853',rtol=2e-10,atol=2e-12,max_step=.01,t_eval=ts);assert sol.success
 z=sol.y.T.reshape(-1,*x.shape);end=z[-1];diff=u.norm(end-pad(last,S.n));last=end;ends[f'oTrue_K0_p{p}']=end
 leaks=[leakage(p,t,x) for t,x in zip(ts,z)];mass=[u.norm(end[:,:,(3**d-1)//2:(3**(d+1)-1)//2])**2 for d in range(p+1)]
 row=dict(overlay=1,K=0,k=10,p=p,dimension=end.size,nfev=sol.nfev,norm_drift=float(np.max(abs(np.sum(abs(z)**2,axis=(1,2,3))-1))),adjacent_difference=diff,leak_integral_sampled=float(np.trapezoid(leaks,dx=T/20)),leak_max_sampled=max(leaks),tail_last=math.sqrt(mass[-1]),seconds=time.perf_counter()-st)
 rows=pd.concat([rows,pd.DataFrame([row])],ignore_index=True);rows.to_csv(P/'convergence.csv',index=False)
 sectors=pd.concat([sectors,pd.DataFrame([dict(overlay=1,K=0,p=p,degree=d,mass=v) for d,v in enumerate(mass)])],ignore_index=True);sectors.to_csv(P/'sectors.csv',index=False)
 rr=readings(T,u.qval(end));fr=[]
 for j,name in enumerate(labels):fr.append(dict(overlay=1,K=0,p=p,node=j,model=name,mass=u.norm(end[j])**2,q=float(u.qval(end)[j]),feedback_target=rr[j,0],add=rr[j,1],sub=rr[j,2],mul=rr[j,3],div=rr[j,4],inner_add=rr[j,5],inner_sub=rr[j,6],inner_mul=rr[j,7],inner_div=rr[j,8],QD=rr[j,9]))
 families=pd.concat([families,pd.DataFrame(fr)],ignore_index=True);families.to_csv(P/'family.csv',index=False);np.savez_compressed(P/'end_states.npz',**ends)
 print(row,flush=True)
