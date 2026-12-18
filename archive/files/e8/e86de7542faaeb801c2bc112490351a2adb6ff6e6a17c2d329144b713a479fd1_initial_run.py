import numpy as np, pandas as pd, math, json, time
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import erfcx, comb, gamma
from scipy.linalg import expm
from scipy.stats import qmc, binom
from functools import lru_cache
from pathlib import Path
D=Path(__file__).parent
A=[.15,.3,.5,.7,1.]; TS=[.01,.1,.5,1,2,5,10,50,100]
def rate(a,u):
    if a==1: return np.ones_like(u,dtype=float)
    return np.exp((np.log(np.sin(np.pi*a*u))-np.log(np.sin(np.pi*a*(1-u))))/a)
@lru_cache(None)
def ml(a,x):
    # x = t/tau, not the Mittag-Leffler argument. Positive rate mixture.
    if x==0: return 1.
    if a==1: return np.exp(-x)
    return quad(lambda u: np.exp(-x*rate(a,u)),0,1,epsabs=2e-12,epsrel=2e-12,limit=300)[0]
def dml(a,x):
    if a==1:return -np.exp(-x)
    return -quad(lambda u: rate(a,u)*np.exp(-x*rate(a,u)),0,1,epsabs=2e-11,limit=300)[0]
def save(name,rows):pd.DataFrame(rows).to_csv(D/(name+'.csv'),index=False)
rows=[]; err=[]
for a in A:
    for x in TS:
        c=ml(a,x); dc=dml(a,x); h=x*1e-4; fd=(ml(a,x+h)-ml(a,x-h))/(2*h)
        rows.append(dict(alpha=a,t_tau=x,coherence=c,derivative=dc,dual_fd_error=abs(dc-fd),p_Z=(1-c)/2,choi_min=(1-c)/2))
        if a==.5:err.append(abs(c-erfcx(np.sqrt(x))))
save('coherence',rows)
rows=[]
for a in A:
    for f in [.99,.9,.7,.5,.1,.001]:
        # root in log time, including very long asymptotic targets; use t bounded here
        fun=lambda logx:ml(a,np.exp(logx))-f
        if fun(30)>0 or fun(-40)<0: x=np.nan
        else:x=np.exp(brentq(fun,-40,30,xtol=1e-10))
        rows.append(dict(alpha=a,target_C=f,t_tau=x,t_seconds_T2_1ms=x*.001,ratio_to_markov=x/(-np.log(f))))
save('memory',rows)
# Appendix A exact reproduction; product is a phenomenological normalized Werner visibility
rows=[]
for a in A:
    def vis(t):return ml(a,t)*ml(a,t/10)*ml(a,.05*t/100)
    qa=brentq(lambda t:vis(t)-1/3,1e-8,1e4)
    for t in [.5,1,2,5,10,20,100]:rows.append(dict(alpha=a,t=t,F=(1+vis(t))/2,t_QA=qa))
save('teleport',rows)
# Source threshold is empirical, not simulation. Verify arithmetic + Landau-Zener appendix.
rows=[]
for a in A:
    pth=.01*(1+.5*6*np.tanh((gamma(2-a)/a-1)/6))
    for v in [1.,.1,.01,.001]:rows.append(dict(alpha=a,v=v,p_diabatic=np.exp(-2*np.pi*.1**2/v**a),empirical_threshold=pth))
save('source_formula_checks',rows)
# CPTP dephasing and independent amplitude damping on Bell state
rows=[]; bell=np.array([1,0,0,1])/np.sqrt(2); rho=np.outer(bell,bell)
for a in A:
    for t in TS:
        c=ml(a,t); p=1-c; K=[np.diag([1,np.sqrt(c)]),np.array([[0,np.sqrt(p)],[0,0]])]
        completeness=sum(k.T@k for k in K); out=sum(np.kron(k,l)@rho@np.kron(k,l).T for k in K for l in K)
        ref=np.array([(1+p*p)/2,c*c/2,c/2]); val=np.array([out[0,0],out[3,3],out[0,3]])
        rows.append(dict(alpha=a,t=t,completeness_error=np.max(np.abs(completeness-np.eye(2))),trace_error=abs(np.trace(out)-1),min_eig=np.linalg.eigvalsh(out)[0],formula_error=np.max(np.abs(ref-val)),bell_fidelity=bell@out@bell))
save('kraus',rows)
# QEC exact majority correction of phase flips; same marginal, shared vs independent latent rate.
rows=[]
for a in A:
    for t in [.01,.1,1,10]:
        p=(1-ml(a,t))/2
        for n in [3,5,7,9]:
            indep=binom.sf(n//2,n,p)
            def calc(u):return binom.sf(n//2,n,-np.expm1(-t*rate(a,u))/2)
            shared=quad(calc,0,1,epsabs=1e-11,limit=300)[0] if a<1 else indep
            # 10 ideal correction rounds; shared rate retained across all rounds vs independent draws
            iid10=(1-(1-2*indep)**10)/2
            shared10=quad(lambda u:(1-(1-2*calc(u))**10)/2,0,1,epsabs=1e-11,limit=300)[0] if a<1 else iid10
            rows.append(dict(alpha=a,t=t,n=n,p_physical=p,p_log_ind=indep,p_log_shared=shared,ratio_shared_ind=shared/indep,ten_rounds_ind=iid10,ten_rounds_shared=shared10))
save('qec',rows)
# Coupled classical layer register + phase qubit. Positive exchange edges, conditional Z dephasing.
# Q is column generator. Incoherent layer initial states; symmetric exchange selected for demonstrator.
# dimensionless t, local Markov decoherence constants 1, 0.1, .0005 from appendix.
q=np.array([1.,.1,.0005]); e0=np.array([1.,0.,0.]); rows=[]; rankrows=[]
for g in [0.,.1,1.]:
    G=g*np.array([[-1.,1.,0.],[1.,-2.,1.],[0.,1.,-1.]])
    B=G-np.diag(q)
    for a in [.3,.5,.7,1.]:
        def spec(M,t):
            l,V=np.linalg.eigh(M); l=np.minimum(l,0); f=np.array([ml(a,t*(-x)**(1/a)) if x< -1e-13 else 1. for x in l]); return V@(f*(V.T@e0)),l,V,f
        for t in [.1,1,10,100]:
            pop,_,_,_=spec(G,t); c,l,V,f=spec(B,t)
            # +/- sector p_{layer,phase} = (pop +/- c)/2. Independent Markov reference expm.
            full=np.concatenate([(pop+c)/2,(pop-c)/2]); ref=expm(B*t)@e0 if a==1 else c
            coeff=V.T@e0; terms=f*coeff; order=np.argsort(-np.abs(terms));
            for tol in [1e-2,1e-3]:
                r=next(k for k in range(1,4) if np.linalg.norm(terms[order[k:]])<=tol)
                ix=order[:r]; y=V[:,ix]@terms[ix]; bound=np.linalg.norm(terms[order[r:]])
                rankrows.append(dict(g=g,alpha=a,t=t,tol=tol,rank=r,tail_bound=bound,actual_error=np.linalg.norm(c-y)))
            rows.append(dict(g=g,alpha=a,t=t,p_NV=pop[0],p_Weyl=pop[1],p_Maj=pop[2],coherence_total=c.sum(),conditional_F_Maj=(1+c[2]/pop[2])/2 if pop[2]>1e-12 else np.nan,prob_min=full.min(),trace_error=abs(full.sum()-1),markov_error=np.max(np.abs(ref-c))))
save('coupled',rows);save('rank',rankrows)
# Heterogeneous layer alpha: static latent dephasing rate distribution, coupled via fixed exchange.
# This is a different CPTP memory model, not a variable-order Caputo equation.
rows=[]
for power in [11,13]:
    for seed in [13,37,73]:
        u=qmc.Sobol(3,scramble=True,seed=seed).random_base2(power)
        for label,aa in [('markov',[1,1,1]),('all_fractional',[.3,.3,.3]),('layer_specific',[.3,.5,1])]:
            rs=np.stack([q[i]*rate(a,u[:,i]) for i,a in enumerate(aa)],axis=1)
            # stiffness: scale each matrix before eigen decomposition; extreme rates can erase small eigs
            # cap 1e10 and track sensitivity to cap; separate numerical approximation from exact model
            for cap in [1e6,1e8]:
                G=.1*np.array([[-1.,1.,0.],[1.,-2.,1.],[0.,1.,-1.]])
                B=np.broadcast_to(G,(len(u),3,3)).copy(); B[:,range(3),range(3)]-=np.minimum(rs,cap)
                l,V=np.linalg.eigh(B); l=np.minimum(l,0)
                for t in [.1,1,10,100]:
                    c=np.einsum('nki,ni,ni->nk',V,np.exp(t*l),V[:,0,:]).mean(axis=0); pop=expm(G*t)@e0
                    rows.append(dict(power=power,seed=seed,model=label,cap=cap,t=t,coherence_total=c.sum(),p_Maj=pop[2],conditional_F_Maj=(1+c[2]/pop[2])/2,cap_fraction=(rs>cap).mean(),min_probability=np.min(np.concatenate([(pop+c)/2,(pop-c)/2]))))
save('heterogeneous',rows)
summary={'half_order_max_error':max(err),'coherence_rows':len(pd.read_csv(D/'coherence.csv')),'kraus_max_formula_error':float(pd.read_csv(D/'kraus.csv').formula_error.max()),'kraus_max_trace_error':float(pd.read_csv(D/'kraus.csv').trace_error.max()),'coupled_min_probability':float(pd.read_csv(D/'coupled.csv').prob_min.min()),'coupled_max_trace_error':float(pd.read_csv(D/'coupled.csv').trace_error.max()),'coupled_max_markov_error':float(pd.read_csv(D/'coupled.csv').markov_error.max()),'rank_max_bound_violation':float((pd.read_csv(D/'rank.csv').actual_error-pd.read_csv(D/'rank.csv').tail_bound).max())}
(D/'summary.json').write_text(json.dumps(summary,indent=2)); print(summary)
