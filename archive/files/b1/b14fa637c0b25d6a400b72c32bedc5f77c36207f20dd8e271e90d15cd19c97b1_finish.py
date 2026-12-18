from integrate import *
import pandas as pd
rows=pd.read_csv(P/'results.csv').to_dict('records');history=pd.read_csv(P/'history.csv').to_dict('records');N=80;tol=.001
K,p,eps,g,hol,af,k=1,2,.05,.12,.2,1.,1;args=(p,K,k,g,hol);base=R.System(*args,af=af);x=base.init(eps,extended=True);old,_,_=R.solve(base,x,N,tol);oldref=R.ref(base,x);cache={}
for mode,lam,moving,fb in [('R02_reference',0.,True,True),('R02_coupled',.35,True,True),('R02_coupled_fixed_chart',.35,False,True),('R02_coupled_no_adapt_feedback',.35,True,False)]:
    S=System(*args,af=af,lam=lam,moving=moving);label=f'K{K}_p{p}_eps{eps}_{mode}';y,h,metrics=solve(S,x,N,tol,fb,save=f'SR_{label}.npz' if mode=='R02_coupled' else None);cache[mode]=y;ref=oldref if mode=='R02_reference' else ref_schedule(S,x,h)
    row=dict(K=K,p=p,eps=eps,k=k,dimension=x.size,mode=mode,error_vs_reference=norm(y-ref),difference_vs_R01=norm(y-old),difference_vs_coupled=norm(y-cache['R02_coupled']) if 'R02_coupled' in cache else 0.,source_final=h[-1]['s_next'],**metrics);rows.append(row);history.extend([dict(K=K,p=p,eps=eps,mode=mode,**v) for v in h]);print(label,row['error_vs_reference'],row['difference_vs_R01'],row['difference_vs_coupled'],flush=True)
write('results.csv',rows);write('history.csv',history)
checks=[]
for s in (-.9,0.,.9):
    for t in np.linspace(-.2,.2,101):
        u,n,theta,q,j=coord(t,s);o,h,a,od,hd=chart(t,s);du=(1-od-u*hd)/h;fd=(coord(t+1e-7,s)[0]-coord(t-1e-7,s)[0])/2e-7;checks.append(dict(t=t,s=s,u=u,n=n,q=q,j=j,reconstruction=abs(t-(o+h*(n+theta))),derivative_error=abs(fd-du),index_ok=int(0<=theta<1 and 0<=j<4 and n==4*q+j)))
write('chart_checks.csv',checks)
