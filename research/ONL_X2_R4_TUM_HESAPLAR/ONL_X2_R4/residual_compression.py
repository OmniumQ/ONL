"""Sequential rank compression of operator sums; each discarded SVD tail added to residual certificate."""
from run import *

def parts(t,x,k=None):
    res={p:[(1,energy(a))] for p,a in x.items() if p and (k is None or p<=k)}
    for c,u,v in terms(t):
        for p,a in x.items():
            q=p+len(u)-len(v)
            if p<len(v) or (k is not None and q>k):continue
            res.setdefault(q,[]).append((c,shift(a,p,u,v)))
    return res

def hb(t,x,cap=12,eps=1e-10,k=None):
    out={}; errs=[];peak=0;rounds=0
    for p,ts in parts(t,x,k).items():
        b=None;err=0.
        for j in range(0,len(ts),3):
            batch=ts[j:j+3]+([(1,b)] if b is not None else []);a=add(batch);peak=max(peak,storage({p:a}));b,e=rounded(a,cap,eps);err+=e;rounds+=1
        out[p]=b;errs.append(err)
    return out,math.sqrt(sum(e*e for e in errs)),peak,rounds

rows=[];traces=[]
for k in (7,10):
    cap=8;eps=2e-6;h=.01;steps=40;x={0:1.+0j};cum=0.;exact_cum=0.;peak=0;oldpeak=0;statepeak=0;max_ratio=0.;max_norm_diff=0.;tailtotal=0.;calls=0;rounds=0;start=time.perf_counter()
    for j in range(steps):
        t=j*h;mid=t+h/2
        # identical step method as R4 baseline, not replacing solver H.
        pred,_=rnd(sadd((1,x),(h/2,f(t,x,k))),cap,eps);y,_=rnd(sadd((1,x),(h,f(mid,pred,k))),cap,eps)
        v=sadd((1/h,y),(-1/h,x));ym=sadd((.5,x),(.5,y));hy,ey,py,ry=hb(mid,ym);hv,ev,pv,rr=hb(mid,v);rounds+=ry+rr
        r=sadd((1j,v),(-1,hy),(-1,nv(ym)));nr=norm(r);vn=norm(v);hh=norm(hv);omitted=g*norm({p:a for p,a in ym.items() if p})**3
        slope=hh+ev+L*vn+deriv*(norm(ym)+h/2*vn);loc=h*(nr+ey+omitted)+h*h/4*slope;cum+=loc;tailtotal+=h*ey+h*h/4*ev
        # Baseline exact TT, same trajectory, only independent audit, excluded from compressed residual timing comparison (no timing claim).
        hy0=H(mid,ym);hv0=H(mid,v);r0=sadd((1j,v),(-1,hy0),(-1,nv(ym)));nr0=norm(r0);hh0=norm(hv0)
        assert nr0<=nr+ey+1e-10 and hh0<=hh+ev+1e-10
        max_norm_diff=max(max_norm_diff,abs(nr0-nr),abs(hh0-hh));exact_cum+=h*(nr0+omitted)+h*h/4*(hh0+L*vn+deriv*(norm(ym)+h/2*vn));oldpeak=max(oldpeak,storage(r0),storage(hv0));peak=max(peak,py,pv,storage(r),storage(hy),storage(hv));statepeak=max(statepeak,storage(y));x=y;calls+=2
        traces.append(dict(k=k,step=j+1,compressed_residual=nr,exact_tt_residual=nr0,operator_y_tail=ey,compressed_Hv=hh,exact_Hv=hh0,operator_v_tail=ev,local_bound=loc,compressed_max_array_proxy=max(py,pv,storage(r),storage(hy),storage(hv))))
    rows.append(dict(k=k,steps=steps,state_storage=statepeak,baseline_residual_storage=oldpeak,compressed_residual_storage_proxy=peak,exact_certificate=math.exp(L*T)*exact_cum,compressed_certificate=math.exp(L*T)*cum,integrated_operator_tail=tailtotal,max_norm_difference=max_norm_diff,operator_calls=calls,rounding_sweeps=rounds,elapsed_with_audit=time.perf_counter()-start));print(rows[-1],flush=True)
dump('compressed_residual.csv',rows);dump('compressed_trace.csv',traces)
