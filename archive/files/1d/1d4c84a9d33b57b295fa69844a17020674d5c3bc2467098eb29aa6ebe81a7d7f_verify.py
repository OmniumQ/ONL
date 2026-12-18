import numpy as np, json, itertools as it
from pathlib import Path
# R04 event data, preserved as a local snapshot; labels are source identifiers.
E=[(0,-1,-1,.5,0),(2,-1,1,1,.3),(2,1,-1,2,1.2),(4,-1,1,.5,2),(4,1,-1,1,3),(6,1,1,2,4),(2,1,1,.5,.6),(4,-1,-1,2,2.6)]
L,U,S,R,T=np.array(E).T; L=L.astype(int); n=len(E)
scalar=np.array([-2,-1,0,0,0,1,2])[L]; side=np.where(L==2,-1,np.where(L==4,1,np.sign(scalar)))
A=((np.arange(256)[:,None]>>np.arange(n))&1).astype(bool)
# K[x,y] = directed edge from x to y. No implicit transpose convention.
def lift(a,k):return (a.astype(np.int16)@k.astype(np.int16))>0
def right(b,k):return ~lift(~b,k.T)
def features(theta,r):
    d=theta[:,None]-theta[None,:]
    return np.cos(d),np.abs(r[:,None]-r[None,:])/np.maximum(r[:,None],r[None,:])
# Condition supplied by a problem: angle <= alpha; relative radial difference <= eps.
# No claim that alpha or eps is ontologically determined.
def relations(theta,r,alpha,eps):
    c,d=features(theta,r); angular=c>=np.cos(alpha)-1e-12; radial=d<=eps+1e-12
    return [scalar[:,None]==scalar[None,:],side[:,None]==side[None,:],U[:,None]==U[None,:],angular,angular&radial]
models=['Klasik','ONL','OMNL','OONL','ONNL+']; stats={m:{'adjunction':0,'union':0,'meet_fail':0,'invariance':0} for m in models}; dif=np.zeros((5,5),int)
# These are externally supplied example problems, not universal thresholds.
contexts=list(it.product(np.deg2rad([30,60,90,120]),[.1,.4,.7]))
# directional sign acts on orientation in this explicit candidate, not on truth polarity.
theta=T+np.pi*(S<0)
for alpha,eps in contexts:
    ks=relations(theta,R,alpha,eps)
    for i,k in enumerate(ks):
        x=lift(A,k); g=right(A,k); lhs=np.all(~x[:,None,:]|A[None,:,:],axis=-1);rhs=np.all(~A[:,None,:]|g[None,:,:],axis=-1); assert np.array_equal(lhs,rhs)
        z=stats[models[i]];z['adjunction']+=lhs.size
        assert np.array_equal(lift(A[:,None,:]|A[None,:,:],k),x[:,None,:]|x[None,:,:]);z['union']+=len(A)**2
        z['meet_fail']+=int(np.any(lift(A[:,None,:]&A[None,:,:],k)!=(x[:,None,:]&x[None,:,:]),axis=-1).sum())
        for j,l in enumerate(ks):dif[i,j]+=int(np.any(x!=lift(A,l),axis=-1).sum())
        for rot,scale in it.product([0,.37,2.1,6.2],[.01,.5,2,100]):
            kk=relations(theta+rot,R*scale,alpha,eps)[i];assert np.array_equal(k,kk);z['invariance']+=n*n
# Parameter underdetermination: finite edge matrices differ under equally admissible problem thresholds.
ang,rad=features(theta,R)
ang_mats={np.packbits(ang>=np.cos(a)-1e-12).tobytes() for a in np.linspace(0,np.pi,361)}
rad_mats={np.packbits(rad<=e+1e-12).tobytes() for e in np.linspace(0,1,361)}
# Derive feasible threshold intervals from problem-supplied positive and negative examples.
# Use distance increasing: angular distance = arccos(dot); radial distance as above.
D=np.arccos(np.clip(ang,-1,1)); np.fill_diagonal(D,0)
pairs=np.triu_indices(n,1); rng=np.random.default_rng(20261215); cal={}
for name,mat,thresholds in [('angular',D,[.5,1,1.5,2]),('radial',rad,[.1,.3,.5,.7])]:
    v=mat[pairs]; result=dict(tasks=0,heldout=0,forced=0,forced_correct=0,ambiguous=0,midpoint_correct=0,feasible=0)
    for t in thresholds:
        for _ in range(64):
            ids=rng.permutation(len(v)); train,test=ids[:14],ids[14:]; p=v[train][v[train]<=t]; neg=v[train][v[train]>t]
            lo=max(p,default=0.); hi=min(neg,default=float('inf')); assert lo<=t<hi
            result['tasks']+=1;result['feasible']+=1
            cap=np.pi if name=='angular' else 1.; mid=(lo+min(hi,cap))/2
            for w in v[test]:
                truth=w<=t;result['heldout']+=1;result['midpoint_correct']+=int((w<=mid)==truth)
                if w<=lo or w>=hi:
                    result['forced']+=1;result['forced_correct']+=int((w<=lo)==truth)
                else:result['ambiguous']+=1
    cal[name]=result
# Source-center policy: r=0 does not determine direction. Relative radial distance 0 for both zero; 1 for exactly one zero.
def radial0(a,b):return 0 if max(a,b)==0 else abs(a-b)/max(a,b)
assert radial0(0,0)==0 and radial0(0,2)==1
# Non-symmetric relation check, to audit adjoint orientation and the two-evidence lift.
B=((np.arange(4)[:,None]>>np.arange(2))&1).astype(bool); states=list(it.product(B,repeat=2)); adj=0
for bits in it.product([0,1],repeat=4):
 k=np.array(bits,bool).reshape(2,2)
 for (p,m),(q,nm) in it.product(states,repeat=2):
  left=np.all(~lift(p,k)|q) and np.all(~nm|right(m,k)); rightv=np.all(~p|right(q,k)) and np.all(~lift(nm,k)|m);assert left==rightv;adj+=1
out={'contexts':len(contexts),'models':stats,'differences':dif.tolist(),'angular_distinct_relations':len(ang_mats),'radial_distinct_relations':len(rad_mats),'calibration':cal,'two_evidence_adjoint':adj,'seed':20261215}
Path(__file__).with_name('results.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2))
