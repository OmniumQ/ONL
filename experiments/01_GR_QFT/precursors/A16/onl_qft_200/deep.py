import numpy as np, mpmath as mp, csv, json, math
from scipy.integrate import quad, solve_ivp
from scipy.linalg import eigh
from pathlib import Path
P=Path(__file__).parent; mp.mp.dps=90; pi=np.pi
alpha=mp.mpf(1)/mp.mpf('137.035999177'); me=mp.mpf('0.51099895')
def save(name,rows):
 with open(P/name,'w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
# Fine structure electron-only spacelike momentum, positive Pi convention
r=[]
for x in ['1e-30','1e-15','1e-6','.01','1','10','100','1000','178450']:
 q=mp.mpf(x); pol=2*alpha/mp.pi*mp.quad(lambda z:z*(1-z)*mp.log1p(q*q*z*(1-z)),[0,1]); stable=2*float(alpha)/pi*quad(lambda z:z*(1-z)*np.log1p(float(q)**2*z*(1-z)),0,1,epsabs=1e-100,epsrel=1e-10)[0]; direct=2*float(alpha)/pi*quad(lambda z:z*(1-z)*np.log(1+float(q)**2*z*(1-z)),0,1)[0]; r.append(dict(Q_over_me=x,Pi=mp.nstr(pol,22),inverse_alpha_eff=mp.nstr((1-pol)/alpha,20),stable_relative_error=float(abs((stable-pol)/pol)),direct_Pi=direct,low_Q_ratio=float(pol/(alpha*q*q/(15*mp.pi)))))
save('alpha_running.csv',r)
# exact Lorentz family, rapidity/energy/cancellation
r=[]
for k in [3,12,17,50,100,200,300]:
 eps=mp.mpf(10)**(-k); g=1/mp.sqrt(eps*(2-eps)); ef=10.**(-k); beta=1-ef; direct=1/np.sqrt(1-beta*beta) if beta<1 else np.inf
 r.append(dict(k=k,gamma=mp.nstr(g,25),direct_binary64=direct,stable_binary64=1/np.sqrt(ef*(2-ef)),stable_relative_error=float(abs((1/np.sqrt(ef*(2-ef))-g)/g)),mass_family_E_over_M=mp.nstr(g*mp.sqrt(eps),25),E_minus_pc_over_mc2=mp.nstr(1/(g*(2-eps)),22)))
save('relativity.csv',r)
# common source, periodic profiles, same RMS over integer cycles, same endpoints, no equal work claim
r=[]
for w in [1.,2.,4.,8.,16.]:
 T=4*2*pi/w
 for k in [0.,.5,1.,2.]:
  om=np.sqrt(k*k+1)
  for typ in ['harmonic','mixed','second_harmonic']:
   def F(t):
    z=w*t
    if typ=='harmonic':return np.sin(z)
    if typ=='mixed':return (np.sin(z)+.5*np.sin(2*z))/np.sqrt(1.25)
    return np.sin(2*z)
   def fun(t,y):return [y[1],-(om*om+.3*F(t))*y[0]]
   y0=np.array([1/np.sqrt(2*om),-1j*np.sqrt(om/2)])
   sol=solve_ivp(fun,(0,T),y0,method='DOP853',rtol=2e-11,atol=2e-13,max_step=2*pi/w/45)
   f,d=sol.y[:,-1]; beta=np.sqrt(om/2)*f-1j*d/np.sqrt(2*om); num=abs(beta)**2
   r.append(dict(omega=w,k=k,profile=typ,T=T,rms_source=.3/np.sqrt(2),N=num,energy_injected=om*num,wronskian_error=abs((f*d.conjugate()-f.conjugate()*d)-1j)))
save('driven_modes.csv',r)
# smooth quench exact particle number; integrate k^2 omega N / 2pi². rationalized omega diff; stable log sinh
r=[]
def logsinh(x):
 if x<1e-3:return np.log(np.sinh(x))
 return x-np.log(2)+np.log(-np.expm1(-2*x))
def nk(k,tau):
 wi=np.hypot(k,1); wf=np.hypot(k,2); d=3/(wi+wf)
 if tau==0:return d*d/(4*wi*wf)
 return np.exp(2*logsinh(pi*tau*d/2)-logsinh(pi*tau*wi)-logsinh(pi*tau*wf))
for tau in [0.,.01,.1,1.]:
 for L in [10.,100.,1000.,10000.]:
  e=quad(lambda z: np.exp(z)**3*np.hypot(np.exp(z),2)*nk(np.exp(z),tau)/(2*pi*pi),-25,np.log(L),epsabs=1e-11,limit=300)[0]
  r.append(dict(tau=tau,cutoff=L,excitation_energy_density=e))
save('quench_uv.csv',r)
# nonlinearity in true finite quantized two-site lattice phi4, convergence of ground energy gap and covariance. common fixed bare masses and hopping, not equal energies.
r=[]
for N in [8,12,16,20]:
 a=np.diag(np.sqrt(np.arange(1,N)),1); q=(a+a.T)/np.sqrt(2); h=np.diag(np.arange(N)+.5); I=np.eye(N); Q1=np.kron(q,I);Q2=np.kron(I,q); Q1s=np.kron(q@q,I);Q2s=np.kron(I,q@q); q4=np.linalg.matrix_power(q,4)
 H0=np.kron(h,I)+np.kron(I,h)+.25*(Q1-Q2)@(Q1-Q2)
 for lam in [0.,.1,1.,4.]:
  H=H0+lam/4*(np.kron(q4,I)+np.kron(I,q4)); es,vs=eigh(H,subset_by_index=[0,2]); v=vs[:,0]
  r.append(dict(N=N,lam=lam,E0=es[0],gap=es[1]-es[0],var1=v@Q1s@v,corr12=v@Q1@Q2@v,residual=np.linalg.norm(H@v-es[0]*v)))
save('nonlinear_lattice.csv',r)
# heavy threshold representative scalar toy V_int=g phi² H²/4, matching scale M, delta m²=-g M²/(32 pi²)
r=[]
for M in [1e3,1e6,1e10,1e16]:
 m2=mp.mpf('125.25')**2; d=mp.mpf('.1')*mp.mpf(str(M))**2/(32*mp.pi**2); bare=m2+d; r.append(dict(M_GeV=M,abs_threshold_GeV2=mp.nstr(d,20),ratio_to_target_m2=mp.nstr(d/m2,16),fractional_target_to_bare=mp.nstr(m2/bare,16),direct_float_reconstruction=float(bare)-float(d),source_difference=mp.nstr(bare-d,20)))
save('fine_tuning.csv',r)
# Common map: relate all 100 topics to actual test or mark indirect; explicit mapping by number
mapping={1:[1,118],2:[9,181],3:[111,114],4:[31,121,181],5:[38,112],6:[],7:[29,113,188],8:[],9:[87,113],10:[],11:[],12:[],13:[111,112,117],14:[],15:[],16:[],17:[],18:[9],19:[141],20:[1],21:[86,116],22:[141,144],23:[41,45,189],24:[],25:[189],26:[],27:[171,172],28:[171,172],29:[],30:[3,11,172],31:[161,163],32:[],33:[161,162],34:[],35:[],36:[],37:[86,141],38:[7,13,22,101,193],39:[56,196,197],40:[54,58,94],41:[41,50,179],42:[171,172],43:[172],44:[81,82,83,85],45:[4,38,84,144],46:[77,154],47:[51,91,92,154],48:[1,97,196],49:[],50:[161],51:[11,25,183],52:[21,82,171],53:[51,53],54:[171,172],55:[22,166],56:[181,182,190],57:[],58:[],59:[],60:[],61:[192,194],62:[],63:[],64:[],65:[],66:[],67:[],68:[],69:[],70:[],71:[189],72:[],73:[],74:[62,63],75:[62,63],76:[],77:[112],78:[172],79:[],80:[],81:[],82:[12,16,19,49],83:[176,177],84:[45,46],85:[],86:[],87:[1,97,108,171,173,174],88:[179],89:[],90:[],91:[188,189,190],92:[],93:[],94:[17,18],95:[175,178,179],96:[],97:list(range(1,11)),98:[],99:[],100:[]}
with open(P/'math100_input.csv',encoding='utf-8-sig') as f: old=list(csv.DictReader(f))
rr=[]
for a in old:
 n=int(a['no']); ids=mapping.get(n,[]);rr.append(dict(no=n,alan=a['alan'],related_QFT_records=';'.join(map(str,ids)),status='related only; not an independent full field test' if ids else 'not separately applied'))
save('math100_QFT_map.csv',rr)
print('alpha',[(v['Q_over_me'],v['inverse_alpha_eff'],v['direct_Pi']) for v in list(csv.DictReader(open(P/'alpha_running.csv',encoding='utf-8-sig')))])
for name in ['driven_modes.csv','quench_uv.csv','nonlinear_lattice.csv','fine_tuning.csv']:
 print(name); data=list(csv.DictReader(open(P/name,encoding='utf-8-sig')))
 if name=='driven_modes.csv':data=[d for d in data if float(d['k'])==0]
 if name=='nonlinear_lattice.csv':data=[d for d in data if d['N'] in ('16','20')]
 if name=='quench_uv.csv':data=[d for d in data if d['cutoff'] in ('100.0','10000.0')]
 for d in data:print(d)
print('mapped',sum(bool(x['related_QFT_records']) for x in rr))
