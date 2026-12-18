from experiment import *
from scipy.linalg import expm
from scipy.special import gammaln
# normalized geometric amplitudes in l2. M retained n=0..M-1, exact infinite tail norm r^M.
inf=[];prod=[]
for r in [.5,.8,.95,.99,.999]:
 for eps in [1e-3,1e-6,1e-9]:
  n=max(1,math.ceil(math.log(eps)/math.log(r)));tail=r**n;v=np.sqrt(1-r*r)*r**np.arange(n);inf.append(dict(r=r,tol=eps,retained=n,tail=tail,previous_tail=r**(n-1),norm_balance=abs(np.dot(v,v)+tail**2-1)))
  # independent +/- a*r^j, j>=0; |k_j|<=1; tail product error <= a^2*r^(2M)/(2*(1-r^2)).
  a=.5;M=max(0,math.ceil(math.log(2*eps*(1-r*r)/a**2)/(2*math.log(r)))); bound=a*a*r**(2*M)/(2*(1-r*r)); extra=max(M+1,math.ceil(math.log(1e-15*(1-r*r)*2/a**2)/(2*math.log(r)))); j=np.arange(extra);q=np.cos(a*r**j*np.cos(j*.31));f=np.prod(q[:M]);ref=np.prod(q);ref_tail=a*a*r**(2*extra)/(2*(1-r*r));prod.append(dict(r=r,tol=eps,retained=M,certified_tail=bound,finite_reference_modes=extra,measured_difference=abs(f-ref),reference_tail_bound=ref_tail))
write('infinite_tail.csv',inf);write('infinite_geometry.csv',prod)
# native dimensional examples: hypercube graph eigenvalues 2k and binomial multiplicity; simplex/crosspolytope counts and sphere unit-ball volumes.
rows=[]
for d in [3,4,5,6,8,12,16,32,64,256]:
 err=None
 if d<=6:
  x=bits(d);adj=(np.sum(x[:,None,:]!=x[None,:,:],axis=2)==1);ev=np.linalg.eigvalsh(d*np.eye(2**d)-adj);theory=np.repeat(np.arange(d+1)*2,[math.comb(d,j) for j in range(d+1)]);err=float(np.max(abs(ev-theory)))
 rows.append(dict(d=d,cube_vertices=2**d,cube_edges=d*2**(d-1),cube_facets=2*d,simplex_vertices=d+1,simplex_edges=d*(d+1)//2,cross_vertices=2*d,cross_facets=2**d,sphere_surface=math.exp(math.log(2)+d/2*math.log(math.pi)-gammaln(d/2)),unit_ball_volume=math.exp(d/2*math.log(math.pi)-gammaln(1+d/2)),laplacian_distinct=d+1,laplacian_error=err))
write('native_dimensions.csv',rows)
# Counterexample noncommuting X field: commuting-phase shortcut not valid.
Z=np.diag([-1.,1.]);X=np.array([[0,1],[1,0.]]);I=np.eye(2);psi=np.ones(4)/2;J=.6;T=.8;H=J*np.kron(Z,Z);out=[]
for g in [0,.1,.5,1.]:
 H1=H+g*(np.kron(X,I)+np.kron(I,X));q=expm(-1j*T*H1)@psi;q0=expm(-1j*T*H)@psi;rho=q.reshape(2,2)@q.reshape(2,2).conj().T;rho0=q0.reshape(2,2)@q0.reshape(2,2).conj().T;out.append(dict(transverse=g,state_error=norm(q-q0),reduced_error=norm(rho-rho0),entropy_bits=float(-np.sum(np.linalg.eigvalsh(rho)*np.log2(np.maximum(np.linalg.eigvalsh(rho),1e-300))))))
write('noncommuting_negative.csv',out)
# Nonseparable geometry counterexample correlation of two +/-1 coordinates: E exp(i(kx+ly)) vs independent product.
rows2=[]
for k in [.1,.5,1.,1.5]:
 exact=np.cos(2*k);wrong=np.cos(k)**2;rows2.append(dict(k=k,exact=exact,independence_assumed=wrong,error=abs(exact-wrong)))
write('nonseparable_negative.csv',rows2)
print('infinite max norm error',max(r['norm_balance'] for r in inf),'native max eigen error',max(r['laplacian_error'] for r in rows if r['laplacian_error'] is not None));print('negative',out)
