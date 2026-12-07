"""R3: reproduce R2 model, state residual with analytic quadrature envelope.
No physical experiment. Run OPENBLAS_NUM_THREADS=1 python run.py.
R2 definitions copied into r2_model.py (no previous simulations executed)."""
import numpy as np, math, csv, time, json
from pathlib import Path
from scipy import sparse as sp
from r2_model import *
D=Path(__file__).parent
T=.4; steps=80; dt=T/steps; tol_list=[.008,.02,.05]; specs=[(N,k,r) for N in (1,2,3) for k in (1,2,3,4) for r in (1,3)]
# compressed coefficients for one matricization, first tensor index versus remaining
srows=[]; allrows=[]; traces=[]; tailrows=[]; costs=[]; forced=[]
def compress(c,N,k,r):
    out=[]; errs=[]; par=0; dense=0
    for p in range(1,k+1):
        if not any(len(w)==p for w,v in c):continue
        a=np.zeros((N, N**(p-1)),complex)
        for w,v in c:
            if len(w)==p and max(w)<N:
                j=0
                for x in w[1:]:j=j*N+x
                a[w[0],j]+=v
        u,s,vh=np.linalg.svd(a,full_matrices=False); rr=min(r,len(s)); b=(u[:,:rr]*s[:rr])@vh[:rr]
        if r>=N: b=a.copy()
        er=np.linalg.norm(a-b); expected=np.linalg.norm(s[rr:]); assert abs(er-expected)<1e-12
        errs.append((p,er,expected)); dense+=a.size; par+=min(a.size,rr*(a.shape[0]+a.shape[1]))
        for w in itertools.product(range(N),repeat=p):
            j=0
            for x in w[1:]:j=j*N+x
            v=b[w[0],j]
            if v!=0:out.append((w,v))
    return out,errs,par,dense

def Nfun(z):return g*np.abs(z)**2/(1+np.abs(z)**2)*z

def dump(name,rows):
    with (D/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

for kind in ('full','sym'):
    setup=time.perf_counter()
    # Guard contains all outputs of finite-support slow coupling on candidate support.
    words=basis(kind,3,7); d=len(words); en=np.array([sum(i+1 for i in w) for w in words]); deg=np.array([len(w) for w in words]); fullops=ops(kind,words); A,Ac,As=fullops[:3]; Hbase=sp.diags(en)+A
    deriv=omega*(cb(ac)+cb(as_)) # uniform derivative bound of H(t)
    def H(t):return Hbase+np.cos(omega*t)*Ac+np.sin(omega*t)*As
    cand={}
    for N,k,r in specs:
        I=ids(words,N,k); co=[]; param=0; dense=0
        for label,c in [('a0',a0),('ac',ac),('as',as_)]:
            a,errs,par,de=compress(c,N,k,r);co.append(a);param+=par;dense+=de
            for p,err,expected in errs:srows.append(dict(kind=kind,N=N,k=k,r=r,coefficient=label,degree=p,error=err,svd_tail=expected))
        # commutator is computed before projection on the same guard.
        A1=h(kind,words,filtered(xcoef,N,k));B1=h(kind,words,filtered(ycoef,N,k))
        m0=sp.diags(en[I])+sub(h(kind,words,co[0])+1j*gamma*(A1@B1-B1@A1),I);mc=sub(h(kind,words,co[1]),I);ms=sub(h(kind,words,co[2]),I)
        cand[N,k,r]=(I,m0,mc,ms,param,dense)
    ts=np.arange(steps)*dt; Hmid=[H(t+dt/2) for t in ts]
    setup_sec=time.perf_counter()-setup
    # Independent averaged reference and full rapid dynamics references on nested sections.
    ref0,_=ref(kind,6,0); refcoarse,_=ref(kind,5,0); rf={f:ref(kind,6,f)[0] for f in (80,320)}
    refvec=np.array([ref0.get(w,0) for w in words]); refine=dist(ref0,refcoarse)
    order=sorted(specs,key=lambda s:(len(cand[s][0]),cand[s][4],s))
    # Local residual for piecewise linear reconstruction. Nonlinear Lipschitz L=1.5g.
    def trial(z,spc,j):
        I,m0,mc,ms,param,dense=cand[spc]; t=ts[j]; y0=z[I]; m=lambda s:m0+np.cos(omega*s)*mc+np.sin(omega*s)*ms
        f0=-1j*(m(t)@y0+Nfun(y0)); fmid=-1j*(m(t+dt/2)@(y0+dt/2*f0)+Nfun(y0+dt/2*f0)); y1=y0+dt*fmid
        y=np.zeros(d,complex); v=np.zeros(d,complex); y[I]=(y0+y1)/2; v[I]=fmid
        HM=Hmid[j]; center=np.linalg.norm(1j*v-HM@y-Nfun(y))
        # R(t)-R(mid) ≤ |t-mid| [||H(mid)v||+ L||v|| + deriv*(||ym||+h/2||v||)]
        vmax=np.linalg.norm(v); slope=np.linalg.norm(HM@v)+L*vmax+deriv*(np.linalg.norm(y)+dt/2*vmax)
        integral=dt*center+dt*dt/4*slope
        jump=math.sqrt(max(0.,float(np.vdot(z,z).real-np.vdot(y0,y0).real)))
        # direct subtraction, not cancellation
        mask=np.ones(d,bool);mask[I]=False;jump=np.linalg.norm(z[mask])
        out=np.zeros(d,complex);out[I]=y1
        return out,integral,jump,center,slope
    def run(mode,tol=None,fixed=None,record=False):
        begin=time.perf_counter(); z=np.zeros(d,complex);z[0]=1; budget=tol*math.exp(-L*T) if tol else None; cumulative=0.; work=0; testwork=0; trials=0; switches=0; last=None; peak=0; jump_total=0; rank_one=0; parameter_work=0; rejects=0
        for j in range(steps):
            if fixed is not None:
                choices=[fixed]
            else:
                # include switching penalty measured in changed active basis coordinates, unitless proxy.
                def score(s):
                    I=cand[s][0]; change=len(np.setxor1d(I,cand[last][0],assume_unique=True)) if last else 0
                    return len(I)+.25*change, cand[s][4], s
                choices=sorted(order,key=score)
                if mode=='warm' and last is not None and j%8!=0:
                    choices=[last]+[s for s in choices if s!=last]
            chosen=None; best=None
            for s in choices:
                result=trial(z,s,j); cost=result[1]+result[2]; trials+=1;testwork+=len(cand[s][0])
                if best is None or cost<best[0]:best=(cost,s,result)
                if fixed is not None or cost<=(budget-cumulative)/(steps-j)+1e-15:
                    chosen=(cost,s,result);break
            if chosen is None:chosen=best;rejects+=1
            cost,s,(out,integral,jump,center,slope)=chosen; cumulative+=cost; jump_total+=jump; z=out; dim=len(cand[s][0]);peak=max(peak,dim);work+=dim;parameter_work+=cand[s][4];rank_one+=s[2]==1; switches+=last is not None and s!=last;last=s
            if record:traces.append(dict(kind=kind,method=mode,tolerance=tol,step=j+1,time=(j+1)*dt,N=s[0],k=s[1],rank=s[2],dimension=dim,integral=integral,jump=jump,mid_residual=center,slope_bound=slope,cumulative_bound=math.exp(L*T)*cumulative,trials=trials))
        elapsed=time.perf_counter()-begin
        cert=math.exp(L*T)*cumulative;error=np.linalg.norm(z-refvec)
        assert error<=cert+refine+1e-9,(kind,mode,error,cert)
        return dict(kind=kind,method=mode,tolerance=tol,N=fixed[0] if fixed else None,k=fixed[1] if fixed else None,rank=fixed[2] if fixed else None,certificate=cert,slow_error=error,reference_refinement=refine,feasible=(cert<=tol+1e-12) if tol else None,peak=peak,accepted_dim_steps=work,trial_dim_steps=testwork,trials=trials,switches=switches,rank_one_steps=rank_one,parameter_steps=parameter_work,jump_total=jump_total,local_budget_failures=rejects,elapsed_s=elapsed,setup_s=setup_sec),z
    fixeds=[]
    for s in order:
        row,_=run('fixed',fixed=s);fixeds.append(row);costs.append(row)
    for tol in tol_list:
        row,z=run('adaptive',tol,record=True);allrows.append(row)
        warm,zw=run('warm',tol,record=True);allrows.append(warm)
        viable=[r for r in fixeds if r['certificate']<=tol]
        if viable:
            best=min(viable,key=lambda r:(r['accepted_dim_steps'],r['parameter_steps'],r['certificate']));b=best.copy();b['method']='best_fixed';b['tolerance']=tol;b['feasible']=True;allrows.append(b)
        for method,rr,zz in [('adaptive',row,z),('warm',warm,zw)]:
          for f,x in rf.items():
            fastbound=math.exp(L*T)*(M0+T*Mcomm)/f*(1+T*(2*C0+M1+g)); actual=np.linalg.norm(zz-np.array([x.get(w,0) for w in words]));bound=rr['certificate']+fastbound
            assert actual<=bound+1e-9
            tailrows.append(dict(kind=kind,method=method,tolerance=tol,frequency=f,fast_bound=fastbound,total_bound=bound,actual=actual))
    # Force a nonzero rank decrease: adaptive schedules above did not discard nonzero mass.
    z=np.zeros(d,complex);z[0]=1; csum=0.; jtotal=0.; jmax=0.
    for j in range(steps):
        spec=(3,4,3) if j<40 else (2,2,1)
        z,integ,jump,_,_=trial(z,spec,j);csum+=integ+jump;jtotal+=jump;jmax=max(jmax,jump)
    cert=math.exp(L*T)*csum;error=np.linalg.norm(z-refvec)
    assert jtotal>0 and error<=cert+1e-9
    forced.append(dict(kind=kind,jump_total=jtotal,max_jump=jmax,certificate=cert,slow_error=error))
    # weighted tail check on independent slow reference; weights (1+energy)*(1+degree)
    W=(1+en)*(1+deg); moment=np.linalg.norm(W*refvec)
    for N,k in [(1,1),(2,2),(3,3),(3,4)]:
        I=ids(words,N,k);mask=np.ones(d,bool);mask[I]=False; actual=np.linalg.norm(refvec[mask]); bound=moment/min(2*(N+2),(k+2)**2)
        assert actual<=bound+1e-12
        # separate data file below
        s= dict(kind=kind,N=N,k=k,weighted_moment=moment,actual_tail=actual,tail_bound=bound)
        if 'weights' not in globals():weights=[]
        weights.append(s)
    print(kind,'guard',d,'setup',setup_sec,'refinement',refine,flush=True)
    for row in allrows:
        if row['kind']==kind: print({k:row[k] for k in ['method','tolerance','certificate','slow_error','peak','accepted_dim_steps','trial_dim_steps','trials','rank_one_steps','local_budget_failures','elapsed_s']},flush=True)
for name,rows in [('results.csv',allrows),('fixed_candidates.csv',costs),('adaptive_trace.csv',traces),('svd.csv',srows),('fast_comparison.csv',tailrows),('weighted_tail.csv',weights),('forced_shrink.csv',forced)]:dump(name,rows)
print('SVD',len(srows),'fixed',len(costs),'adaptive',sum(r['method']=='adaptive' for r in allrows),'fast',len(tailrows),'weighted',len(weights),flush=True)
