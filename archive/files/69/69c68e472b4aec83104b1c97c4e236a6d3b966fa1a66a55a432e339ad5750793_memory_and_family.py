from pathlib import Path
exec((Path(__file__).parent/'run.py').read_text().split('# ideal null and logical algebra')[0])
from scipy.linalg import expm_frechet
from scipy.special import roots_legendre
# Persistent latent collective rate across entire eight-step gate trajectory, not independently redrawn.
# Quantile cap gives a deterministic upper bound on the model change for probability-valued outputs.
angles=np.deg2rad([0,30,60,90,120,150,180,210]); g=.8;tr=.015;loc=.03;amp=.01
rows=[]
for a in [.5,1.]:
 for cap in [100.,1000.]:
  th=np.pi*a; cutoff=1. if a==1 else np.arctan2(cap**a*np.sin(th),1+cap**a*np.cos(th))/th
  for nn in [12,24]:
   x,w=roots_legendre(nn); u=(x+1)*cutoff/2; w=w*cutoff/2
   rates=np.ones_like(u) if a==1 else np.exp((np.log(np.sin(th*u))-np.log(np.sin(th*(1-u))))/a)
   if cutoff<1:rates=np.r_[rates,cap];w=np.r_[w,1-cutoff]
   for meth in ['bare','fixed','guard']:
    arr=np.array([[r['F_e'],r['leakage'],r['trace_error']] for scale in rates for r in [simulate(angles,g,tr,loc,amp,meth,'gate',seed=5,scale=scale)]])
    rows.append(dict(alpha=a,cap=cap,nodes=nn,method=meth,F_e=w@arr[:,0],leakage=w@arr[:,1],max_trace_error=arr[:,2].max(),cap_tail_bound=1-cutoff))
pd.DataFrame(rows).to_csv(D/'persistent_memory_gate.csv',index=False)
# Existing core algebra used as coordinate / first derivative checks, not proof of different physical prediction.
checks={}; B=noise(2,Cmat(.4,.8,.015),.03,.01); dB=noise(2,Cmat(.4,1,0),0,0); h=V@X@V.conj().T*np.pi/4; L=B+hgen(h); dt=.5
A0,A1=expm_frechet(dt*L,dt*dB); eps=1e-5;fd=(expm(dt*(L+eps*dB))-expm(dt*(L-eps*dB)))/(2*eps)
checks['ONL_AR_dual_Frechet_fd_max']=float(np.max(np.abs(A1-fd)))
# OMNL E^2=1 : channel pair reconstructed by plus and minus sectors.
Pplus=expm(dt*(L+eps*dB));Pminus=expm(dt*(L-eps*dB));aa=(Pplus+Pminus)/2;bb=(Pplus-Pminus)/2
checks['OMNL_sector_recovery_max']=float(max(np.max(np.abs(aa+bb-Pplus)),np.max(np.abs(aa-bb-Pminus))))
# ONL-MT, shift and translated multiplication, independent positive scalar rates.
chi=.13;rate1=.8;rate2=.03;aa=rate1-chi;bb=rate2-chi
checks['ONL_MT_translated_product_error']=float(abs(((aa+chi)*(bb+chi)-chi)+chi-rate1*rate2))
# ONL-SIM moving origin/scale: reconstruct dt/du, compare exact channel for constant physical generator.
o=lambda t:.02*t; hh=lambda t:1+.1*t; u=lambda t:(t-o(t))/hh(t); inv=lambda u:u/(.98-.1*u)
T=4.; tgrid=inv(np.linspace(0,u(T),65));M=np.eye(16,dtype=complex)
for v in np.diff(tgrid):M=expm(v*L)@M
checks['ONL_SIM_reparam_channel_error']=float(np.max(np.abs(M-expm(T*L))))
# ONL-QD conditional right quotient, X and Z gates invertible; compare noncommuting orders.
A0=expm(-1j*.3*X); B0=expm(-1j*.4*Z); rho=(I+Y)/2
qR=np.trace(rho@A0@np.linalg.inv(B0));qL=np.trace(rho@np.linalg.inv(B0)@A0)
checks['ONL_QD_order_difference_abs']=float(abs(qR-qL))
# SR isometric completion for no-leakage block of one unitary (not accessible bath recovery).
U=expm(-1j*.4*(np.kron(X,I)+np.kron(Z,X)));F=V.conj().T@U@V
l,W=np.linalg.eigh(I-F.conj().T@F);J=np.vstack([F,(W*np.sqrt(np.maximum(l,0)))@W.conj().T]);checks['ONL_SR_isometry_error']=float(np.max(np.abs(J.conj().T@J-I)))
# OONL coordinate transform, Pauli basis with all three internal directions, not a restriction on OONL definition.
Bpauli=np.stack([vec(a)/np.sqrt(2) for a in [I]+ps],axis=1);q=np.array([.2,.3,.4]);rho=(I+sum(q[i]*ps[i] for i in range(3)))/2;checks['OONL_Pauli_recovery_error']=float(np.linalg.norm(Bpauli@(Bpauli.conj().T@vec(rho))-vec(rho)))
(D/'family_checks.json').write_text(json.dumps(checks,indent=2));print(checks)
