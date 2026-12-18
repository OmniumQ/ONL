import sys,csv,time,json
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
P=Path(__file__).resolve().parent
sys.path.insert(0,str(P/'original/ONL_UCM_BIRLESIK_R01'))
import run as R
from onl_as import select
norm=R.norm
# All coefficients are illustrative, not new foundational laws.
def chart(t,s,moving=True):
    if not moving:return 0.,1.,1.,0.,0.
    return .04+.015*s+.008*np.sin(9*t),.04*(1+.2*s+.1*np.cos(7*t)),1+.15*s+.12*np.sin(5*t),.072*np.cos(9*t),-.028*np.sin(7*t)
def coord(t,s,moving=True):
    o,h,*_=chart(t,s,moving);u=(t-o)/h;n=int(np.floor(u));q,j=divmod(n,4);return u,n,u-n,q,j
class System(R.System):
    def __init__(self,*args,lam=0.,moving=True,**kw):super().__init__(*args,**kw);self.s=0.;self.lam=lam;self.moving=moving
    def time(self,t):
        o,h,*_=chart(t,self.s,self.moving);u,*_=coord(t,self.s,self.moving);return o+h*u
    def loc(self,t,x):return super().loc(self.time(t),x)-1j*self.lam*self.s*np.einsum('ab,vbn->van',R.E,x)
    def edge(self,x,j,h,D):
        # original R01 edge law; source-dependent MT chart, with exact return to common fibre
        u,v=self.edges[j];W=self.W[j];a=x[u].copy();b=W@x[v];d=a-b;mid=(a+b)/2;c=self.k*(1+.25*norm(d)**2);chi=.1*float(R.qval(x)[u])+.05*self.s;unit=R.I[0].astype(complex)
        z=np.exp(-1j*h*c)*(np.cos(h*c*self.g)*unit-1j*np.sin(h*c*self.g)*R.I[2]);z=R.source_identity((("Omega0",u,j),z),(("Omega0",u,j),z));den=z.conj();qq=R.mul((z-chi*unit)+chi*unit,(z-chi*unit)+chi*unit)
        D['division']=max(D['division'],norm(R.mul(den,z)-unit));D['null_max']=max(D['null_max'],norm(qq-qq[0]*unit))
        if norm(d)>1e-14:D['qd_imag']=max(D['qd_imag'],abs((np.vdot(d,R.left(qq)@d)/norm(d)**2).imag))
        dd=R.left(qq)@d/2;x[u]=mid+dd;x[v]=W.T@(mid-dd);return x

def solve(S,x0,N,tol,feedback=True,save=None):
    dt=R.T/N;x=x0.copy();S.s=0.;U=S.frames(0,x);y=U.transpose(0,2,1)@x/chart(0,0,S.moving)[2];prev=set(range(S.nodes*S.n));sumcut=loss=0.;last=None;hist=[];ledger=[];D=dict(division=0.,qd_imag=0.,null_max=0.,sort_keys=0);start=time.perf_counter()
    for j in range(N):
        t=j*dt;s=S.s;scale0=chart(t,s,S.moving)[2];x=scale0*(U@y)
        # The original physical split flow is pulled back exactly between moving fibres.
        # Source coordinate enters each RK4/SORT RHS evaluation through System.loc.
        z,order=S.step(t,x.copy(),dt,D)
        scale=chart(t+dt,s,S.moving)[2];zc=z/scale;basis=R.Q if S.nodes==7 else np.eye(1);w=np.einsum('uv,vbw->ubw',basis.T,zc);mag=np.linalg.norm(w,axis=1).ravel();budget=max(0.,tol-sumcut)/(2*(N-j));bc=budget/scale
        sel=select(dict(enumerate(mag)),prev,bc,.25,'onl') if tol else set(range(len(mag)));switch=len(sel^prev);prev=sel;w*=np.array([i in sel for i in range(len(mag))]).reshape(S.nodes,S.n)[:,None,:];ac=np.einsum('uv,vbw->ubw',basis,w);a=scale*ac
        bchart=np.zeros_like(ac);cnt=0;rank=1
        for d in range(S.p+1):
            i=(3**d-1)//2;k=(3**(d+1)-1)//2;v=ac[:,:,i:k]
            if norm(v)==0:continue
            if tol:out,st,rr,_=R.tt_sector(v,d,bc/np.sqrt(S.p+1));bchart[:,:,i:k]=out;cnt+=st;rank=max(rank,rr)
            else:bchart[:,:,i:k]=v;cnt+=v.size
        b=scale*bchart;cut1=norm(z-a);cut2=norm(a-b);sumcut+=cut1+cut2;loss+=norm(z)**2-norm(b)**2
        sc=0 if last is None else sum(i!=k for i,k in zip(order,last));last=order
        qval=float(np.mean(R.qval(b)));afrac=len(sel)/(S.nodes*S.n);rf=rank/(1+rank);rem=max(0.,tol-sumcut)/tol if tol else 1.
        drive=np.tanh(qval+.25*(1-afrac)+.15*rf+.1*sc/max(1,len(order))+.1*(1-rem)) if feedback else np.tanh(qval)
        sn=float(np.exp(-4*dt)*s+(1-np.exp(-4*dt))*drive)
        u,n,theta,q,k=coord(t+dt,s,S.moving);o,h,_,od,hd=chart(t+dt,s,S.moving);ud=(1-od-u*hd)/h
        U=S.frames(t+dt,b);y=(U.transpose(0,2,1)@b)/chart(t+dt,sn,S.moving)[2];frameerr=norm(chart(t+dt,sn,S.moving)[2]*(U@y)-b)
        sr=norm(b+(a-b)+(z-a)-z);ledger.append(np.stack((b,z-a,a-b)))
        hist.append(dict(step=j+1,t=t+dt,s=s,s_next=sn,u=u,n=n,theta=theta,q=q,j=k,u_dot=ud,origin=o,spacing=h,state_scale=scale,active=len(sel),rank=rank,storage=cnt,AS_switch=switch,SORT_change=sc,cut_as=cut1,cut_rad=cut2,remaining=max(0.,tol-sumcut),frame_error=frameerr,SR_error=sr,sort_order=';'.join(map(str,order))))
        S.s=sn
    x=chart(R.T,S.s,S.moving)[2]*(U@y)
    if save:np.savez_compressed(P/save,ledger=np.array(ledger),source_schedule=np.array([r['s'] for r in hist]))
    return x,hist,dict(seconds=time.perf_counter()-start,sum_cut=sumcut,norm_balance=abs(norm(x)**2+loss-norm(x0)**2),peak_rank=max(a['rank'] for a in hist),peak_storage=max(a['storage'] for a in hist),frame_error=max(a['frame_error'] for a in hist),SR_error=max(a['SR_error'] for a in hist),AS_switches=sum(a['AS_switch'] for a in hist),SORT_changes=sum(a['SORT_change'] for a in hist),**D)

def ref_schedule(S,x,hist):
    t=0.;x=x.copy()
    for row in hist:
        S.s=row['s'];end=row['t'];r=solve_ivp(lambda tt,y:S.rhs(tt,y.reshape(x.shape)).ravel(),(t,end),x.ravel(),method='DOP853',rtol=1e-11,atol=1e-13);assert r.success;x=r.y[:,-1].reshape(x.shape);t=end
    return x

def write(name,rows):
    with (P/name).open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
if __name__=='__main__':
    rows=[];history=[];checks=[];N=80;tol=.001
    for K in (-1,0,1):
        for p,eps,g,hol,af in [(0,0.,0.,0.,0.),(0,.05,0.,0.,0.),(2,.05,.12,.2,1.)]:
            k=10 if K==0 else 1;args=(p,K,k,g,hol);base=R.System(*args,af=af);x=base.init(eps,extended=g!=0);old,_,_=R.solve(base,x,N,tol);oldref=R.ref(base,x);cache={}
            for mode,lam,moving,fb in [('R02_reference',0.,True,True),('R02_coupled',.35,True,True),('R02_coupled_fixed_chart',.35,False,True),('R02_coupled_no_adapt_feedback',.35,True,False)]:
                S=System(*args,af=af,lam=lam,moving=moving);label=f'K{K}_p{p}_eps{eps}_{mode}';y,h,metrics=solve(S,x,N,tol,fb,save=f'SR_{label}.npz' if mode=='R02_coupled' else None);cache[mode]=y;ref=oldref if mode=='R02_reference' else ref_schedule(S,x,h)
                row=dict(K=K,p=p,eps=eps,k=k,dimension=x.size,mode=mode,error_vs_reference=norm(y-ref),difference_vs_R01=norm(y-old),difference_vs_coupled=norm(y-cache['R02_coupled']) if 'R02_coupled' in cache else 0.,source_final=h[-1]['s_next'],**metrics);rows.append(row);history.extend([dict(K=K,p=p,eps=eps,mode=mode,**v) for v in h]);print(label,row['error_vs_reference'],row['difference_vs_R01'],row['difference_vs_coupled'],flush=True)
            write('results.csv',rows);write('history.csv',history)
    for s in (-.9,0.,.9):
        for t in np.linspace(-.2,.2,101):
            u,n,theta,q,j=coord(t,s);o,h,a,od,hd=chart(t,s);du=(1-od-u*hd)/h;fd=(coord(t+1e-7,s)[0]-coord(t-1e-7,s)[0])/2e-7;checks.append(dict(t=t,s=s,u=u,n=n,q=q,j=j,reconstruction=abs(t-(o+h*(n+theta))),derivative_error=abs(fd-du),index_ok=int(0<=theta<1 and 0<=j<4 and n==4*q+j)))
    write('chart_checks.csv',checks)
