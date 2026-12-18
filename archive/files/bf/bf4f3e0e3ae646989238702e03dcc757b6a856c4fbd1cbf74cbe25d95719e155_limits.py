from run import *
# Infinite OONL block extension with fixed recorded source trajectory and one graph spectral value.
# True l2 direct sum, not a claimed infinite geometry simulation. Weight 2^-j, bounded generators.
y,s,t,h=state('OONL',6,steps=24)
lam=2.; dt=.01
rows=[]
for M in [5,10,20,40,60]:
 def calc(m):
  v=np.array([np.sqrt(2.**(-j-1)/2)*np.array([1.,1j]) for j in range(m)])
  for _,t,ss,_,_ in h:
   o,hh,u,n,th=chart(t,ss);c=.3*np.sin(u)+.12*ss+.025*lam;a=(.15+.1*hh/.04)*lam
   for j in range(m):
    ang=2*np.arctan(1/(j+1))+u*.19+ss*.3;H=c*np.cos(ang)*Z+(c*np.sin(ang)+.14*np.cos(3*t+j*.31))*X;r=np.linalg.norm(H,2);v[j]=np.exp(-1j*dt*a)*(np.cos(dt*r)*I-1j*dt*np.sinc(dt*r/np.pi)*H)@v[j]
  return v
 v=calc(M);ref=calc(100);rows.append(dict(blocks=M,hilbert_dimension=2*M,exact_tail=2.**(-M/2),measured_100_block_tail=np.linalg.norm(ref[M:]),retained_difference=np.linalg.norm(v-ref[:M]),norm_balance=abs(np.vdot(v,v).real+2.**(-M)-1)))
save('infinite_oonl.csv',rows)
# Infinite extension of geometric source links: coefficients eta_j=2^-j, ||L_j||=2.
# fixed reference source, H = a(s)L I + c(s,L)E; bound unitary OMNL/OONL, for OONL vector orientation independent of L.
rows=[]
Amax=max(.15+.1*chart(t,ss)[1]/.04+.025 for _,t,ss,_,_ in h)
for M in [4,8,12,16,20,30,40]:
 rows.append(dict(extra_links=M,omitted_laplacian_norm_bound=2.**(1-M),fixed_schedule_unitary_error_bound=.24*Amax*2.**(1-M)))
save('infinite_geometry_bound.csv',rows)
# Negative control: asymmetry within the same source weight invalidates grouping.
rows=[]
for k in [2,3,6,9,12]:
 j=np.array([i.bit_count() for i in range(2**k)]);bits=np.array([[(i>>a)&1 for a in range(k)] for i in range(2**k)]);phase=.24*2*(bits@np.linspace(.6,1.4,k));v=np.exp(-1j*phase)/np.sqrt(2**k);vg=np.exp(-1j*.24*2*j)/np.sqrt(2**k);rows.append(dict(k=k,symmetric_group_error=np.linalg.norm(vg-v),grouping_valid=False))
save('negative_asymmetry.csv',rows)
# Genuine inter-shape direction entanglement: 12 qubits, shared source and graph observations drive ZZ+X; mutual feedback into intrinsic OONL evolution.
def entangled(d,steps=24,coupling=True):
 specs={n:spectrum(n,d,True) for n in G};Y={n:init('OONL',d,w) for n,(l,w) in specs.items()};N=len(G);ids=np.arange(2**N);z=1-2*((ids[:,None]>>np.arange(N))&1);q=np.ones(2**N,complex)/np.sqrt(2**N);s=0.;dt=.24/steps;hist=[]
 for it in range(steps):
  t=(it+.5)*dt
  for n,(l,w) in specs.items():Y[n]=step('OONL',Y[n],l,t,s,dt,d)
  obs=np.array([observe(v,'OONL')[0] for v in Y.values()]);J=(.65+.1*s)*(1+.2*obs*np.roll(obs,-1)) if coupling else np.zeros(N)
  q*=np.exp(-1j*dt*np.sum(J*z*np.roll(z,-1,axis=1),axis=1));
  for j in range(N):
   angle=dt*(.23+.1*obs[j]);q=np.cos(angle)*q-1j*np.sin(angle)*q[ids^(1<<j)]
  p=abs(q)**2;zobs=p@z;ent=[]
  for j in range(N):
   a=q[(ids&(1<<j))==0];b=q[(ids&(1<<j))!=0];rho=np.array([[np.vdot(a,a),np.vdot(b,a)],[np.vdot(a,b),np.vdot(b,b)]]);e=np.linalg.eigvalsh(rho);e=e[e>1e-14];ent.append(-sum(e*np.log2(e)))
  s=np.exp(-4*dt)*s+(1-np.exp(-4*dt))*np.tanh(np.mean(obs)+.2*np.mean(ent)+.1*np.mean(zobs));hist.append(dict(d=d,coupling=coupling,step=it+1,source=s,mean_single_qubit_entropy=float(np.mean(ent)),norm_error=abs(np.linalg.norm(q)-1)))
 return hist
r=[]
for d in [3,4,5,6]:
 for c in [False,True]:r+=entangled(d,coupling=c)
save('intergeometry_entanglement.csv',r)
print('infinite',open(P/'infinite_oonl.csv').read()); print('final entanglement',[a for a in r if a['step']==24]); print('max algebra',max(float(x['error']) for x in csv.DictReader(open(P/'algebra_checks.csv'))))
