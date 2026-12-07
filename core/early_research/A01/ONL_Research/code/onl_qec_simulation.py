"""Independent paired 450,000-trial synthetic repetition-code benchmark.
No hardware data. Final ideal syndrome, no extra data flips after last noisy round.
Distances 3,5,7; respectively 3,4,5 noisy rounds. All decoders use the same samples.
"""
import numpy as np
from scipy.special import ndtr, ndtri
from scipy.stats import norm
rng=np.random.default_rng(20261202)
p=.03; sigma=1/ndtri(.9); trials=150000; batch=2500
methods={'binary':[0.], 'ternary':[-.5,.5], 'four':[-.5,0.,.5], 'analog':None}
for d in (3,5,7):
    n=2**d; states=np.arange(n); bits=(states[:,None]>>np.arange(d))&1; synd=bits[:,:-1]^bits[:,1:]; rounds=(d+3)//2
    perm=[states^(1<<k) for k in range(d)]
    stats={m:np.zeros(2) for m in methods}; delta={m:np.zeros(2) for m in methods}
    for start in range(0,trials,batch):
        B=min(batch,trials-start); e=np.zeros((B,d),dtype=np.int8); weights={m:np.zeros((B,n)) for m in methods}
        for w in weights.values(): w[:,0]=1
        for t in range(rounds):
            e^=(rng.random((B,d))<p); y=2*(e[:,:-1]^e[:,1:])-1+rng.normal(0,sigma,(B,d-1))
            for m,edges in methods.items():
                w=weights[m]
                for ix in perm:w=(1-p)*w+p*w[:,ix]
                if edges is None:
                    logl=-(y[:,None,:]-(2*synd[None,:,:]-1))**2/(2*sigma*sigma); logl=logl.sum(2); w*=np.exp(logl-logl.max(1,keepdims=True))
                else:
                    a=np.diff(np.r_[0,ndtr((np.array(edges)+1)/sigma),1]); b=np.diff(np.r_[0,ndtr((np.array(edges)-1)/sigma),1]); cat=np.searchsorted(edges,y)
                    for k in range(d-1):w*=np.where(synd[None,:,k]==1,b[cat[:,k],None],a[cat[:,k],None])
                w/=w.sum(1,keepdims=True); weights[m]=w
        ei=e@(1<<np.arange(d)); errs={}
        for m,w in weights.items():
            u=w[np.arange(B),ei]; v=w[np.arange(B),n-1-ei]; err=(v>u)|((v==u)&(ei>n-1-ei)); errs[m]=err.astype(float); stats[m]+=[err.sum(),B]
        for m in methods:
            dif=errs['binary']-errs[m]; delta[m]+=[dif.sum(),(dif*dif).sum()]
    print(f'd={d} rounds={rounds} sigma={sigma:.12f} trials={trials}')
    for m,(bad,N) in stats.items():
        e=bad/N; diff,sq=delta[m]/N; se=np.sqrt(max(0,sq-diff*diff)/N)
        print(f'{m:8s} failures={int(bad):5d} rate={e:.9f} paired_diff={diff:.9f} ci95=[{diff-1.96*se:.9f},{diff+1.96*se:.9f}]')
