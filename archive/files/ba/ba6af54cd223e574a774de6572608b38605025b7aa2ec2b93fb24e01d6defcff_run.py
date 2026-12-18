import numpy as np, pandas as pd, math, time, itertools, json
from pathlib import Path
D=Path(__file__).parent

def tail(order, v):
    w=np.array([abs(v.get(i,0))**2 for i in order],float)
    return np.r_[np.cumsum(w[::-1])[::-1],0.]
def order_ids(ids,v): return sorted(ids,key=lambda i:(-abs(v.get(i,0)),i))
def select(v,old,delta,w,mode):
    ids=set(v)|set(old); limit=delta**2
    if mode=='prefix':
        # Only nonzero coordinates matter for the tail; retained prefix includes zero entries.
        order=sorted(ids); ts=tail(order,v)
        j=int(np.flatnonzero(ts<=limit)[0]); m=0 if j==0 else order[j-1]+1
        return set(range(m))
    if mode=='magnitude':
        a=order_ids(ids,v); t=tail(a,v); j=int(np.flatnonzero(t<=limit)[0]); return set(a[:j])
    a=order_ids(old,v); b=order_ids(ids-old,v); ta,tb=tail(a,v),tail(b,v)
    best=None
    # scan old counts; minimal new count feasible, found via binary search on decreasing tail.
    for i in range(len(a)+1):
        rem=limit-ta[i]
        if rem<0: continue
        j=int(np.searchsorted(-tb,-rem,side='left'))
        if j>len(b): continue
        # safeguard near rounding boundary
        while j<len(b) and ta[i]+tb[j]>limit: j+=1
        if ta[i]+tb[j]>limit: continue
        key=(i+j+w*(len(a)-i+j), i+j, -i)
        if best is None or key<best[0]: best=(key,i,j)
    assert best is not None
    return set(a[:best[1]])|set(b[:best[2]])

def exhaustive():
    rng=np.random.default_rng(771); rows=[]
    for test in range(160):
        n=int(rng.integers(3,11)); x=rng.normal(size=n)+1j*rng.normal(size=n); x=x/np.linalg.norm(x)
        v={i:x[i] for i in range(n) if rng.random()>.12}; old={i for i in range(n) if rng.random()<.55}; delta=float(rng.uniform(.03,.95)); w=float(rng.choice([0,.3,1.,2.,5.]))
        s=select(v,old,delta,w,'onl'); cost=lambda s:len(s)+w*len(s^old)
        loss=lambda s:math.fsum(abs(z)**2 for i,z in v.items() if i not in s)
        best=min(cost(t) for mask in range(1<<n) if loss(t:={i for i in range(n) if mask>>i&1})<=delta**2)
        rows.append(dict(test=test,n=n,delta=delta,switch_weight=w,cost=cost(s),optimum=best,loss=math.sqrt(loss(s)),passed=abs(cost(s)-best)<1e-10 and loss(s)<=delta**2+1e-15))
    return pd.DataFrame(rows)

def schedule(n,steps,scenario,seed):
    rng=np.random.default_rng(seed); perm=rng.permutation(n) if scenario=='scrambled' else np.arange(n)
    # pair matching: disjoint local edges in a chain, or fully reshuffled matching for dense case
    data=[]
    for k in range(steps):
        if scenario=='mixed': p=rng.permutation(n); a,b=p[::2],p[1::2]; angle=rng.uniform(-1.5,1.5,len(a))
        else:
            offset=k%2; a,b=perm[offset:n-1:2],perm[offset+1:n:2]
            angle=rng.uniform(-.15,.15,len(a)); angle[:min(8,len(a))]*=3
            if k%11==0: angle[::13]=rng.uniform(-math.pi,math.pi,len(angle[::13]))
        partner=np.full(n,-1,int); ca=np.ones(n); sa=np.zeros(n)
        partner[a]=b; partner[b]=a; ca[a]=ca[b]=np.cos(angle); sa[a]=np.sin(angle); sa[b]=-np.sin(angle)
        # convention y_i=c*x_i-s_i*x_partner. Arbitrary phases, including stochastic increments.
        phases=np.exp(-1j*(.02*np.sin(np.arange(n)*.21+k*.5)+.03*rng.normal(size=n)))
        data.append((a,b,np.cos(angle),np.sin(angle),partner,ca,sa,phases))
    return int(perm[0]),data

def reference(n,initial,data,lam,dt):
    x=np.zeros(n,complex); x[initial]=1
    t=time.perf_counter()
    for a,b,c,s,_,_,_,phase in data:
        xa,xb=x[a].copy(),x[b].copy(); x[a]=c*xa-s*xb; x[b]=s*xa+c*xb
        x*=phase*np.exp(-1j*lam*dt*abs(x)**2)
    return x,time.perf_counter()-t

def solve(n,initial,data,lam,dt,tol,w,mode,ref):
    x={initial:1.+0j}; old={initial}; E=0.; loss2=0.; work=0; switches=0; sumrank=0; maxrank=0; history=[]; L=1+2*abs(lam)*dt
    # conservative global bound for the discrete nonlinear reference
    weights=math.fsum(L**j for j in range(len(data))); delta=tol/weights
    start=time.perf_counter()
    for k,(_,_,_,_,partner,ca,sa,phase) in enumerate(data):
        y={}; visited=set(); gate_count=0
        for i in old:
            if i in visited: continue
            j=int(partner[i]); visited.add(i)
            if j<0: y[i]=x.get(i,0); continue
            visited.add(j); gate_count+=1; xi=x.get(i,0); xj=x.get(j,0)
            y[i]=ca[i]*xi-sa[i]*xj; y[j]=sa[i]*xi+ca[i]*xj
        for i in y: y[i]*=phase[i]*np.exp(-1j*lam*dt*abs(y[i])**2)
        new=select(y,old,delta,w,mode)
        loss=math.sqrt(math.fsum(abs(z)**2 for i,z in y.items() if i not in new)); E=L*E+loss; loss2+=loss**2
        switch=len(old^new); switches+=switch; sumrank+=len(new); maxrank=max(maxrank,len(new)); work+=gate_count
        x={i:y.get(i,0) for i in new}; old=new
        history.append(dict(step=k+1,rank=len(new),switches=switch,local_loss=loss,certificate=E,gate_pairs=gate_count))
    runtime=time.perf_counter()-start
    vec=np.zeros(n,complex)
    for i,z in x.items(): vec[i]=z
    err=np.linalg.norm(vec-ref); normdef=abs(1-np.vdot(vec,vec).real-loss2)
    return dict(method=mode,rank_avg=sumrank/len(data),rank_max=maxrank,switches=switches,cost=sumrank+w*switches,gate_pairs=work,runtime_s=runtime,error=err,bound=E,norm_balance_error=normdef,delta=delta,passed=err<=E+1e-10 and E<=tol+1e-10 and normdef<1e-10),history

if __name__=='__main__':
    ex=exhaustive(); ex.to_csv(D/'exhaustive.csv',index=False)
    results=[]; hist=[]; n=256; steps=96; dt=.01
    for scenario in ['local','scrambled','mixed']:
      for lam in [0.,.5]:
       for seed in [19,41]:
        initial,data=schedule(n,steps,scenario,seed); ref,rt=reference(n,initial,data,lam,dt)
        for tol in [.01,.001]:
         w=2.; meta=dict(scenario=scenario,n=n,steps=steps,seed=seed,nonlinear=lam,tolerance=tol,switch_weight=w,full_runtime_s=rt,full_gate_pairs=sum(len(d[0]) for d in data))
         for mode in ['prefix','magnitude','onl']:
          res,h=solve(n,initial,data,lam,dt,tol,w,mode,ref); results.append(meta|res); hist.extend([meta|dict(method=mode)|v for v in h])
    r=pd.DataFrame(results); r.to_csv(D/'benchmark.csv',index=False); pd.DataFrame(hist).to_csv(D/'history.csv',index=False)
    print('exhaustive',ex.passed.sum(),len(ex),'benchmark',r.passed.sum(),len(r)); print(r.groupby(['scenario','method'])[['rank_avg','switches','cost','gate_pairs','runtime_s','error','bound']].mean().to_string()); print('max ratio',max(r.error/r.bound.replace(0,np.nan)), 'max norm err',r.norm_balance_error.max())
