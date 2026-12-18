from experiment import *
import numpy as np
import ast
from scipy.integrate import solve_ivp
from collections import defaultdict

def grid(n,L):
    k=np.fft.fftfreq(n)*n
    kv=np.stack(np.meshgrid(*([k]*3),indexing='ij'))
    q=kv/np.array(list(map(float,L)))[:,None,None,None]
    q2=(q*q).sum(axis=0); qsafe=np.where(q2==0,1,q2)
    mask=(np.abs(kv)<=n//3-1).all(axis=0)
    return q,q2,qsafe,mask

def arr(d,n):
    x=np.zeros((3,n,n,n),complex)
    for k,v in d.items(): x[(slice(None),)+tuple(i%n for i in k)]=1j*np.array(list(map(float,v)))
    return x

def solve(a,L,nu,T,n):
    q,q2,qsafe,mask=grid(n,L); u=arr(a,n); dt=T/40; states=[u.copy()]
    def rhs(v):
        up=np.fft.ifftn(v,axes=(1,2,3),norm='forward').real
        conv=np.zeros_like(up)
        for j in range(3):
            du=np.fft.ifftn(1j*q[j]*v,axes=(1,2,3),norm='forward').real
            conv+=up[j]*du
        w=-np.fft.fftn(conv,axes=(1,2,3),norm='forward')*mask
        w-=q*((q*w).sum(axis=0)/qsafe)
        return w-float(nu)*q2*v
    for i in range(40):
        k1=rhs(u);k2=rhs(u+dt*k1/2);k3=rhs(u+dt*k2/2);k4=rhs(u+dt*k3);u=u+dt*(k1+2*k2+2*k3+k4)/6;states.append(u.copy())
    return states

def pad_extract(u,n):
    m=u.shape[-1]; idx=np.r_[np.arange(n//2), np.arange(m-n//2,m)];return u[:,idx,:,:][:,:,idx,:][:,:,:,idx]

def run():
    rows=list(csv.DictReader((OUT/'results.csv').open())); sels=list(csv.DictReader((OUT/'selection.csv').open())); groups=defaultdict(list)
    for r,s in zip(rows,sels): groups[(s['geometry'],s['amplitude'],s['nu'],s['T'])].append((r,s))
    results=[]
    # independent direct pseudo-spectral RK4, 16 and 24 grids, same 40 steps; 24 cases, 48 masks
    for (geo,A,nu,T),rr in groups.items():
        A,nu,T=map(F,(A,nu,T));L=(F(1),)*3 if geo=='cubic' else (F(1),F(2),F(3,2))
        a=init(A,L); b=plus(visc(a,nu,L),B(a,a,L)); u16=solve(a,L,nu,float(T),16);u24=solve(a,L,nu,float(T),24)
        dif=max(np.linalg.norm(pad_extract(y,16)-x) for x,y in zip(u16,u24))
        for r,s in rr:
            selected=ast.literal_eval(s['selected']); S=set(a)|set(selected)|{neg(k) for k in selected};bs={k:v for k,v in b.items() if k in S};a24=arr(a,24);b24=arr(bs,24)
            errors=[np.linalg.norm(u-a24-(float(T)*i/40)*b24) for i,u in enumerate(u24)];cert=float(r['onl_sharper_certificate']);assert max(errors)<=cert+1e-12
            results.append(dict(geometry=geo,amplitude=float(A),nu=float(nu),T=float(T),fraction=float(F(s['fraction'])),max_sampled_error=max(errors),cert=cert,grid_difference_common_modes=dif))
    with (OUT/'numerical_reference.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=results[0]);w.writeheader();w.writerows(results)
    print('reference cases',len(results),'max sampled error',max(r['max_sampled_error'] for r in results),'max error/cert',max(r['max_sampled_error']/r['cert'] for r in results),'max grid diff common modes',max(r['grid_difference_common_modes'] for r in results)); print(results[0])
if __name__=='__main__':run()
