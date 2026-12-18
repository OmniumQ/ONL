import numpy as np, json, time
from pathlib import Path
P=Path(__file__).parent
rng=np.random.default_rng(20261209)
N=65536
j=np.arange(128); z=1-2*(j+.5)/128; phi=np.pi*(3-np.sqrt(5))*j; d=np.stack((np.sqrt(1-z*z)*np.cos(phi),np.sqrt(1-z*z)*np.sin(phi),z),axis=1)
# All sampled independent direction pairs at one selected time, then four sign combinations.
# 128x128 direction pairs repeated at four conditions; 65,536 nodes total.
v=np.tile(np.repeat(d,128,axis=0),(4,1)); w=np.tile(np.tile(d,(128,1)),(4,1)); v*=rng.uniform(.9,1.1,(N,1));w*=rng.uniform(.9,1.1,(N,1))
a=rng.uniform(1.7,2.3,(N,1));b=rng.uniform(2.7,3.3,(N,1)); S=np.array([1,1,-1,-1]); R=np.array([1,-1,1,-1])
p=rng.dirichlet([2,1,1,2],N); mu=(p@S)[:,None]; nu=(p@R)[:,None]; kappa=(p@(S*R))[:,None]; nodew=rng.uniform(.5,1.5,(N,1));nodew/=nodew.sum()
A=np.concatenate((np.broadcast_to(a[:,None,:],(N,4,1)),v[:,None,:]*S[None,:,None]),axis=2).astype(complex)
B=np.concatenate((np.broadcast_to(b[:,None,:],(N,4,1)),w[:,None,:]*R[None,:,None]),axis=2).astype(complex)
den=b*b-np.sum(w*w,axis=1,keepdims=True)

def mul(A,B):
 a,v=A[...,:1],A[...,1:];b,w=B[...,:1],B[...,1:];return np.concatenate((a*b+np.sum(v*w,axis=-1,keepdims=True),a*w+b*v+1j*np.cross(v,w)),axis=-1)

def enumeration():
 BI=B.copy(); BI[...,1:]*=-1; BI/=den[:,None,:]
 return np.stack([np.sum(p[...,None]*C,axis=1) for C in (A+B,A-B,mul(A,B),mul(A,BI))],axis=1)

def reduction(kappa):
 dot=np.sum(v*w,axis=1,keepdims=True); cross=np.cross(v,w)
 add=np.concatenate((a+b,mu*v+nu*w),axis=1); sub=np.concatenate((a-b,mu*v-nu*w),axis=1)
 m=np.concatenate((a*b+kappa*dot,b*mu*v+a*nu*w+1j*kappa*cross),axis=1)
 q=np.concatenate((a*b-kappa*dot,b*mu*v-a*nu*w-1j*kappa*cross),axis=1)/den
 return np.stack((add,sub,m,q),axis=1)

def avg(C): return np.sum(nodew[:,None,:]*C,axis=0)
def full():return avg(enumeration())
def reduced():return avg(reduction(kappa))
def bench(f):
 f(); times=[]
 for _ in range(9):
  t=time.perf_counter(); f();times.append(time.perf_counter()-t)
 return float(np.median(times)*1000)
E=enumeration(); D=reduction(kappa); wrong=reduction(mu*nu); t0=bench(full); t1=bench(reduced)
res=dict(direction_pairs=128**2,conditions=4,nodes=N,micro_examples=N*4,arithmetic_evaluations=N*4*4,maximum_local_error=float(np.max(abs(E-D))),maximum_macro_error=float(np.max(abs(avg(E)-avg(D)))),incorrect_independence_max_local_error_by_op=np.max(abs(E-wrong),axis=(0,2)).tolist(),incorrect_independence_macro_error_by_op=np.max(abs(avg(E)-avg(wrong)),axis=1).tolist(),max_correlation=float(np.max(abs(kappa-mu*nu))),enumeration_median_ms=t0,moment_reduction_median_ms=t1,speedup=t0/t1)
(P/'correlated_results.json').write_text(json.dumps(res,indent=2));print(json.dumps(res,indent=2))
