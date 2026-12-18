import numpy as np, itertools as it, json
from pathlib import Path
E=np.array([(0,-1,-1,.5,0),(2,-1,1,1,.3),(2,1,-1,2,1.2),(4,-1,1,.5,2),(4,1,-1,1,3),(6,1,1,2,4),(2,1,1,.5,.6),(4,-1,-1,2,2.6)])
L,U,S,R,T=E.T; L=L.astype(int); scalar=np.array([-2,-1,0,0,0,1,2])[L]; side=np.where(L==2,-1,np.where(L==4,1,np.sign(scalar))); theta=T+np.pi*(S<0); n=8
A=((np.arange(256)[:,None]>>np.arange(n))&1).astype(bool)
def lift(a,k):return a.astype(int)@k.astype(int)>0
models=['classical','ONL','OMNL','OONL','ONNL+']; rng=np.random.default_rng(20261215)
counts=dict(scenarios=0,output_labels=0,separate_not_common=0,scenarios_with_gap=0,partition_checks=0,unitary_checks=0,quantum_states=0,coarse_fidelity_advantage=0,phase_checks=0,adjoint_checks=0)
by_pair={}; maxerr=0.; gains=[]; example=None
for alpha,eps in it.product(np.deg2rad([30,60,90,120]),[.1,.4,.7]):
 ang=np.cos(theta[:,None]-theta[None,:])>=np.cos(alpha)-1e-12; rad=np.abs(R[:,None]-R[None,:])/np.maximum(R[:,None],R[None,:])<=eps+1e-12
 ks=[scalar[:,None]==scalar[None,:],side[:,None]==side[None,:],U[:,None]==U[None,:],ang,ang&rad]
 for i,j in it.combinations(range(5),2):
  k,l=ks[i],ks[j]; a,b,c=lift(A,k),lift(A,l),lift(A,k&l); gap=a&b&~c; assert not np.any(c&~(a&b)); counts['scenarios']+=len(A); counts['output_labels']+=a.size; counts['separate_not_common']+=int(gap.sum()); counts['scenarios_with_gap']+=int(gap.any(axis=1).sum()); key=models[i]+' / '+models[j]; by_pair[key]=by_pair.get(key,0)+int(gap.sum())
  if example is None and gap.any():
   x,y=np.argwhere(gap)[0]; example={'models':key,'alpha_deg':float(np.rad2deg(alpha)),'epsilon':eps,'input_events':np.flatnonzero(A[x]).tolist(),'output':int(y),'K_witnesses':np.flatnonzero(A[x]&k[:,y]).tolist(),'J_witnesses':np.flatnonzero(A[x]&l[:,y]).tolist()}
  # Five mutually exclusive outcomes: neither, K only, J only, both separate, shared.
  tags=a.astype(int)+2*b.astype(int)+c.astype(int)
  assert np.all((tags>=0)&(tags<=4)); assert np.array_equal(tags==4,c); assert np.array_equal(tags==3,gap)
  for tag in tags:
   masks=np.array([tag==z for z in range(5)]); assert np.all(masks.sum(0)==1);counts['partition_checks']+=1
  # Quantum test on 4 random input subsets per model/context, three random pure states each.
  for x in rng.choice(256,4,replace=False):
   tag=tags[x]; masks=np.array([tag==z for z in range(5)]); I=np.eye(n); P=[np.diag(m.astype(float)) for m in masks]; assert np.allclose(sum(P),I)
   # Reversible 3-bit flag XOR, 3 bits enough for five outcomes.
   perm=np.array([e*8+(f^int(tag[e])) for e in range(n) for f in range(8)]); assert len(set(perm))==64 and np.array_equal(perm[perm],np.arange(64));counts['unitary_checks']+=1
   for _ in range(3):
    psi=rng.normal(size=n)+1j*rng.normal(size=n);psi/=np.linalg.norm(psi);rho=np.outer(psi,psi.conj()); probs=np.array([np.trace(p@rho).real for p in P]); out=sum(p@rho@p for p in P); fine=np.diag(np.diag(rho)); f=float(np.vdot(psi,out@psi).real); ff=float(np.vdot(psi,fine@psi).real); assert f+1e-12>=ff; gains.append(f-ff);counts['coarse_fidelity_advantage']+=int(f>ff+1e-12); counts['quantum_states']+=1
    v=np.zeros(64,complex);v[::8]=psi; w=v[perm]; measured=np.sum(abs(w.reshape(n,8))**2,axis=0); err=max(abs(measured[:5]-probs).max(),abs(np.trace(out)-1),abs(np.trace(rho)-1));maxerr=max(maxerr,float(err));assert err<1e-12
    phase=np.where(tag==4,-1,1);w2=w*np.tile(np.where(np.arange(8)==4,-1,1),n); assert np.allclose(w2[perm][::8],psi*phase);counts['phase_checks']+=1
    # Heisenberg dual of coarse measurement for arbitrary Hermitian observable
    h=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n));h=(h+h.conj().T)/2;dual=sum(p@h@p for p in P);assert abs(np.trace(h@out)-np.trace(dual@rho))<1e-12;counts['adjoint_checks']+=1
out={'counts':counts,'by_pair':by_pair,'counterexample':example,'max_numerical_error':maxerr,'fidelity_gain_mean':float(np.mean(gains)),'fidelity_gain_min':float(np.min(gains)),'fidelity_gain_max':float(np.max(gains)),'seed':20261215,'limitations':'Synthetic eight-event geometry inherited from R04; no hardware execution; coarse vs full event dephasing only, not a competitive optimized circuit baseline.'}
Path(__file__).with_name('results.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2))
