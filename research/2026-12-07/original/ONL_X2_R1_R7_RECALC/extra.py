from core import *
import sympy as sy
from scipy.linalg import svd
rng=np.random.default_rng(20261207)
# R2 symmetric Fock with actual direction feedback, same dynamic solver and guard.
ss=Model(3,'sym');gg=Model(6,'sym');rr=[]
for om in (20,320):
 for c in (0,1):
  ref=gg.ref(om,c)
  for met,p in [('fixed',2),('B',2e-5)]:
   row,x,tr=run(ss,gg,om,c,met,p,ref);rr.append(row)
save('symmetric_dynamic.csv',rr);print('sym',len(rr),sum(r['passed'] for r in rr),flush=True)
# R4 direct TT time integration, nonlinear outside vacuum charged in full residual.
# TT operators and feedback applied on cores; dense reconstruction used solely for diagnostic/error certificate.
def sadd2(*pairs):return [tt.sadd(*[(c,x[j]) for c,x in pairs]) for j in (0,1)]
def truncate(x,cap,eps):
 y=[tt.rnd(v,cap,eps/math.sqrt(2)) for v in x];return [v for v,e in y],math.sqrt(sum(e*e for v,e in y))
def tt_f(t,x,om,k):
 H=tt_H(t,x,om,k);N=[{0:G*abs(x[j][0])**2/(1+abs(x[j][0])**2)*x[j][0]} for j in (0,1)];return sadd2((-1j,H),(-1j,N))
rr=[]
for om,c in [(20,0),(80,1)]:
 k=4;mod=Model(k);guard=Model(k+3);ref=guard.ref(om,c);x=[{0:complex(v[0])} for v in mod.init(c)];hh=.01;cum=0.;rounderr=0.;peak=0;start=time.perf_counter()
 for j in range(round(T/hh)):
  t=j*hh;z0=np.array([tt.dense(v,k) for v in x]);p,e0=truncate(sadd2((1,x),(hh/2,tt_f(t,x,om,k))),3,1e-8);y,e1=truncate(sadd2((1,x),(hh,tt_f(t+hh/2,p,om,k))),3,1e-8);z1=np.array([tt.dense(v,k) for v in y]);cum+=residual(guard,t,z0,z1,om,hh);rounderr+=e0+e1;x=y;peak=max(peak,sum(tt.storage(v) for v in x))
 err=nn(pad(z1,guard.n)-ref);bound=math.exp(L*T)*cum;rr.append(dict(omega=om,case=c,k=k,rank_cap=3,dense=2*mod.n,peak_tt=peak,error=err,bound=bound,rounding_sum=rounderr,elapsed_s=time.perf_counter()-start,passed=err<=bound+1e-9))
save('tt_dynamic.csv',rr);print('TT dynamic',rr,flush=True)
# R6 infinite WFA residual with nonlinear approximation m=1 (P=1/9+4x/9).
# Approximate trajectory is exact free phase, all omitted interactions charged to residual.
def nonlin_parts(f):return [f.scale(G/9),f.had(f.conj()).had(f).scale(4*G/9)]
rr=[]
for om in (20,80):
 d=2;M=rng.normal(size=(3,d,d))+1j*rng.normal(size=(3,d,d));M*=math.sqrt(.25/sum(np.linalg.norm(a,2)**2 for a in M));f=[WA(rng.normal(size=d)+1j*rng.normal(size=d),M,rng.normal(size=d)+1j*rng.normal(size=d)) for _ in (0,1)];sc=math.sqrt(sum(norm_infty(a)[0] for a in f));f=[a.scale(1/sc) for a in f];en=math.sqrt(sum(norm_infty(a.energy())[0] for a in f));mod=Model(5);ini=np.array([a.vector(mod.w) for a in f]);ref=solve_ivp(lambda t,z:mod.f(t,z.reshape(2,-1),om).ravel(),(0,T),ini.ravel(),rtol=2e-11,atol=2e-13,method='DOP853',max_step=.005).y[:,-1].reshape(2,-1)
 # C(t,y) and N(y) uniform residual derivative; q invariant under free phase.
 cb=1.2*AB+TH+m.cb(m.bf)+m.cb(m.cf);K=7*TH+om*(m.cb(m.bf)+m.cb(m.cf))+(cb+1.5*G)*en;hh=T/4;total=0.;maxcheck=0.
 for j in range(4):
  t=(j+.5)*hh;y=[a.phase(t) for a in f];vac=np.array([[a.val(())] for a in y]);q,a,th=coeff(t,vac);v0=lambda c: WA([c],np.zeros((3,1,1)),[1]);parts=[]
  for s in (0,1):parts.append([v0(MU*np.exp((-1j if s==0 else 1j)*th)*vac[1-s,0])]+[y[s].T(u,v).scale(c) for c,u,v in terms(t,om,a,th)]+nonlin_parts(y[s]))
  v2=sum(sum(cross(a,b) for a in p for b in p).real for p in parts);r=math.sqrt(max(0,v2));finite=nn(np.array([sum(a.vector(mod.w) for a in p) for p in parts]));maxcheck=max(maxcheck,max(0,finite-r));total+=hh*(r+G/9)+hh*hh*K/4
 end=np.array([a.phase(T).vector(mod.w) for a in f]);err=nn(ref-end);bound=math.exp(L*T)*total;rr.append(dict(omega=om,automaton_d=d,midpoints=4,reference_error=err,bound=bound,finite_norm_violation=maxcheck,energy_norm=en,passed=err<=bound+1e-9 and maxcheck<1e-10))
save('wfa_residual.csv',rr);print('WFA residual',rr,flush=True)
# R7 exact minimalisation: rational directional centre mixing plus redundant automata.
def reach(a,Ms):
 rows=[];queue=[a]
 while queue:
  v=queue.pop(0)
  if sy.Matrix.vstack(*(rows+[v])).rank()>len(rows):rows.append(v);queue.extend(v@M for M in Ms)
 return sy.Matrix.vstack(*rows) if rows else sy.zeros(0,a.cols)
def exact_min(a,M,b):
 R=reach(a,M);O=reach(b.T,[A.T for A in M]).T;H=R*O;_,J=H.rref();_,I=H.T.rref();r=len(J);X=R[list(I),:];Y=O[:,list(J)];Ki=(X*Y).inv();return a*Y,[Ki*X*A*Y for A in M],Ki*X*b,r
rr=[]
for i in range(6):
 d=2+i%2;Ms=[sy.Matrix(rng.integers(-2,3,(d,d)).tolist())/10 for _ in range(3)];a=sy.Matrix([rng.integers(1,4,d).tolist()]);b=sy.Matrix(rng.integers(1,4,d).tolist());vac=a*b;# rational centre coupling, exact rational coefficients, angle cos=3/5, sin=4/5; real component.
 c=sy.Rational(9,50)*sy.Rational(3,5)*vac[0];MM=[sy.diag(M,M,0) for M in Ms];aa=a.row_join(a).row_join(sy.Matrix([[c]]));bb=(b/2).col_join(b/2).col_join(sy.Matrix([1]));ar,Mr,br,k=exact_min(aa,MM,bb);R=reach(aa.row_join(-ar),[sy.diag(x,y) for x,y in zip(MM,Mr)]);ok=R*bb.col_join(br)==sy.zeros(R.rows,1);rr.append(dict(case=i,input_states=aa.cols,minimum=k,equivalent=bool(ok)))
save('exact_min.csv',rr);print('exact min',rr,flush=True)
# R7 paired approximate minimisation by Gramian balancing; q error bound plus norm error.
def gr(f,obs=False):
 M=f.M;d=f.d
 if obs:M=M.conj().transpose(0,2,1);b=f.a.conj()
 else:b=f.b
 K=sum(np.kron(A.conj(),A) for A in M);Z=np.linalg.solve(np.eye(d*d)-K,np.outer(b,b.conj()).reshape(-1,order='F')).reshape(d,d,order='F');return (Z+Z.conj().T)/2
def root(A):
 l,V=np.linalg.eigh(A);return (V*np.sqrt(np.maximum(l,0)))@V.conj().T
def balanced(f):
 X=root(gr(f));Y=root(gr(f,True));U,s,Vh=svd(Y@X);S=X@Vh.conj().T@np.diag(1/np.sqrt(s));Si=np.diag(1/np.sqrt(s))@U.conj().T@Y;return WA(f.a@S,[Si@A@S for A in f.M],Si@f.b)
rr=[]
for i in range(6):
 d=3;M=rng.normal(size=(3,d,d))+1j*rng.normal(size=(3,d,d));M*=math.sqrt(.25/sum(np.linalg.norm(a,2)**2 for a in M));f=[WA(rng.normal(size=d)+1j*rng.normal(size=d),M,rng.normal(size=d)+1j*rng.normal(size=d)) for _ in (0,1)];sc=math.sqrt(sum(norm_infty(a)[0] for a in f));f=[a.scale(1/sc) for a in f];fb=[balanced(a) for a in f];q0=coeff(0,np.array([[a.val(())] for a in f]))[0]
 for k in (1,2,3):
  g=[WA(a.a[:k],a.M[:,:k,:k],a.b[:k]) for a in fb];e=math.sqrt(max(0,sum(norm_infty(a.add(b.scale(-1)))[0] for a,b in zip(f,g))));vac=np.array([[a.val(())] for a in g]);q=(abs(vac[1,0])**2-abs(vac[0,0])**2)/max(1.,sum(norm_infty(a)[0] for a in g));rr.append(dict(case=i,states_before=2*d,states_after=2*k,error=e,q_error=abs(q-q0),q_bound=2*e,passed=abs(q-q0)<=2*e+1e-7))
save('approx_min.csv',rr);print('approx',len(rr),sum(r['passed'] for r in rr),flush=True)
