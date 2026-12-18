import numpy as np
from scipy.special import ndtr, xlogy
from scipy.optimize import minimize_scalar
from itertools import product
# d=3, 3 rounds, data bit flips before syndrome readouts, final perfect syndrome
D=3; N=2**D; p=.04; sigmas=[.55,1.25,.85]
states=np.arange(N); bits=(states[:,None]>>np.arange(D))&1
S=bits[:,:-1]^bits[:,1:]; dist=(bits[:,None,:]!=bits[None,:,:]).sum(2); M=p**dist*(1-p)**(D-dist)
# P(outcome|syndrome) for thresholds on raw y; conditional means -1,+1
# precompute adaptive MI optimal thresholds per sigma & discretized prior
pg=np.linspace(0,1,1001); grid=np.linspace(-3.5,3.5,141); i,j=np.triu_indices(len(grid),1); pairs=np.stack([grid[i],grid[j]],axis=1)
lookup={}
for sigma in sigmas:
    a=ndtr((pairs+1)/sigma); b=ndtr((pairs-1)/sigma)
    a=np.c_[a[:,0],a[:,1]-a[:,0],1-a[:,1]]; b=np.c_[b[:,0],b[:,1]-b[:,0],1-b[:,1]]
    ha=-xlogy(a,a).sum(1); hb=-xlogy(b,b).sum(1); ids=[]
    for pr in np.array_split(pg,51):
        mix=(1-pr[:,None,None])*a[None,:,:]+pr[:,None,None]*b[None,:,:]
        mi=-xlogy(mix,mix).sum(2)-(1-pr[:,None])*ha-pr[:,None]*hb
        ids.extend(np.argmax(mi,axis=1))
    lookup[sigma]=pairs[np.array(ids)]

def risk(method,param=1.):
    w=np.zeros((1,N));w[0,0]=1
    for sigma in sigmas:
        w=w@M
        for k in range(D-1):
            if method=='hard': th=np.zeros((len(w),1))
            elif method=='raw': th=np.broadcast_to([-param,param],(len(w),2))
            elif method=='llr': th=np.broadcast_to(np.array([-param,param])*sigma**2/2,(len(w),2))
            elif method=='four': th=np.broadcast_to(np.array([-param,0,param])*sigma**2/2,(len(w),3))
            elif method=='adaptive':
                prior=w[:,S[:,k]==1].sum(1)/w.sum(1); th=lookup[sigma][np.rint(prior*1000).astype(int)]
            elif method=='equalprior': th=np.broadcast_to(lookup[sigma][500],(len(w),2))
            a=ndtr((th+1)/sigma); b=ndtr((th-1)/sigma)
            a=np.diff(np.c_[np.zeros(len(w)),a,np.ones(len(w))],axis=1);b=np.diff(np.c_[np.zeros(len(w)),b,np.ones(len(w))],axis=1)
            w=(w[:,None,:]*np.where(S[None,None,:,k]==1,b[:,:,None],a[:,:,None])).reshape(-1,N)
    w=w@M # final data error interval before perfect syndrome
    return np.minimum(w[:,:N//2],w[:,::-1][:,:N//2]).sum(),w.sum()
for method in ['hard','raw','llr','four','equalprior','adaptive']:
    if method in ['raw','llr','four']:
        xs=np.linspace(.05,5,100); ys=np.array([risk(method,x)[0] for x in xs]); idx=ys.argmin(); res=minimize_scalar(lambda x:risk(method,x)[0],bounds=(xs[max(0,idx-1)],xs[min(len(xs)-1,idx+1)]),method='bounded'); print(method,res.x,res.fun,risk(method,res.x)[1],flush=True)
    else: print(method,risk(method),flush=True)
# compare exact entropy for ternary adaptive in one measurement at prior 0.2
for sigma in sigmas:
  print('threshold',sigma,lookup[sigma][200],lookup[sigma][500],flush=True)
# Terminal risk-optimal three-level thresholds; first five observations fixed calibrated LLR
w=np.zeros((1,N));w[0,0]=1
for t,sigma in enumerate(sigmas):
    w=w@M
    for k in range(D-1):
        if t==len(sigmas)-1 and k==D-2: break
        th=np.array([-2.9453854574256,2.9453854574256])*sigma**2/2
        a=np.diff(np.r_[0,ndtr((th+1)/sigma),1]); b=np.diff(np.r_[0,ndtr((th-1)/sigma),1]);w=(w[:,None,:]*np.where(S[None,None,:,k]==1,b[None,:,None],a[None,:,None])).reshape(-1,N)
a=ndtr((pairs+1)/sigma);b=ndtr((pairs-1)/sigma);a=np.c_[a[:,0],a[:,1]-a[:,0],1-a[:,1]];b=np.c_[b[:,0],b[:,1]-b[:,0],1-b[:,1]]
like=np.where(S[None,None,:,k]==1,b[:,:,None],a[:,:,None]); total=0
for row in w:
    f=(row[None,None,:]*like)@M
    risks=np.minimum(f[:,:,:N//2],f[:,:,::-1][:,:,:N//2]).sum((1,2));total+=risks.min()
print('terminal risk-adaptive',total,flush=True)
# Analog Bayes error Monte Carlo (Rao-Blackwellized conditional risk)
rng=np.random.default_rng(20261202); sums=0.;sumsq=0.; n=300000
for batch in range(30):
    B=n//30; e=np.zeros((B,D),dtype=np.int8); w=np.zeros((B,N));w[:,0]=1
    for sigma in sigmas:
        e^=(rng.random((B,D))<p); w=w@M
        y=2*(e[:,:-1]^e[:,1:])-1+rng.normal(0,sigma,(B,D-1))
        # stable relative likelihood by normalize max per observation
        ll=-(y[:,None,:]-(2*S[None,:,:]-1))**2/(2*sigma**2); loglike=ll.sum(2);w*=np.exp(loglike-loglike.max(1,keepdims=True));w/=w.sum(1,keepdims=True)
    e^=(rng.random((B,D))<p);w=w@M
    ei=e@(1<<np.arange(D)); z=w[np.arange(B),ei];zc=w[np.arange(B),N-1-ei]; rr=np.minimum(z,zc)/(z+zc);sums+=rr.sum();sumsq+=(rr*rr).sum()
mean=sums/n;se=np.sqrt((sumsq/n-mean*mean)/n);print('analog MC',mean,se,'CI',mean-1.96*se,mean+1.96*se)
