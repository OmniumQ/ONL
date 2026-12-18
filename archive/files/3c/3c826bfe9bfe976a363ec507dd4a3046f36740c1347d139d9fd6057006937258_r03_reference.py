import numpy as np,time,json
from pathlib import Path
from numpy.polynomial.legendre import leggauss
P=Path(__file__).parent
S=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]],complex);I=np.eye(2)
def rot(v,k,t):return np.cos(t)*v+np.sin(t)*np.cross(k,v)+(1-np.cos(t))*np.sum(v*k,axis=-1,keepdims=True)*k
def grid(N):
 j=np.arange(N);z=1-2*(j+.5)/N;p=np.pi*(3-np.sqrt(5))*j;return np.column_stack((np.sqrt(1-z*z)*np.cos(p),np.sqrt(1-z*z)*np.sin(p),z))
def fields(D,tau,o):
 a,b=D[:,0],D[:,1];v,w=D[:,2:5],D[:,5:8];al,be,ga=D[:,8:11].T
 if not o:
  v=np.column_stack((np.linalg.norm(v,axis=1),np.zeros((len(D),2))));w=np.column_stack((np.linalg.norm(w,axis=1),np.zeros((len(D),2))))
 return a,b,v,w,al,be,ga

def closed(D,tau=1,o=True,binary=False):
 a,b,v,w,al,be,ga=fields(D,tau,o);r=np.linalg.norm(w,axis=1);dot=tau*np.sum(v*w,axis=1);cross=1j*np.cross(v,w) if o else np.zeros_like(v)
 mu=al/3;nu=be/3;k=ga/9
 if binary:J0=1/(b*b-tau*r*r);J2=J0;fac=1
 else:
  J0=1/b**2 if tau==0 else (np.arctanh(r/b) if tau==1 else np.arctan(r/b))/(b*r)
  J2=J0/3 if tau==0 else (b*b*J0-1)/(tau*r*r);fac=3
 m=mu[:,None]*v;n=nu[:,None]*w;join=lambda c,u:np.column_stack((c,u))
 return np.stack((join(a+b,m+n),join(a-b,m-n),join(a*b+k*dot,b[:,None]*m+a[:,None]*n+k[:,None]*cross),join(a*b*J0-fac*k*J2*dot,(b*J0)[:,None]*m-(a*fac*nu*J2)[:,None]*w-(fac*k*J2)[:,None]*cross)),axis=1)
def data(N,T):
 d=grid(N);e=rot(d[(np.arange(N)*37)%N],np.array([1,1,1])/np.sqrt(3),.39);k=np.array([1,2,3])/np.sqrt(14);l=np.array([-2,1,1])/np.sqrt(6);q=0.;records=[];qs=[];sw=0;prev=None;err=0.;minp=1.;margin=10.
 for t in (np.arange(T)+.5)/T:
  v=rot(d,k,2*np.pi*23*t+.3*q)*(1+.2*np.sin(2*np.pi*11*t+d[:,0]+q))[:,None];w=rot(e,l,2*np.pi*31*t+.4*q)*(1+.15*np.cos(2*np.pi*13*t+e[:,1]-q))[:,None]
  al=.27*np.tanh(2*np.sin(2*np.pi*17*t+2*d[:,0]+q));be=.26*np.tanh(2*np.cos(2*np.pi*19*t+2*e[:,1]-q));ga=.29*np.sin(2*np.pi*7*t+d[:,2]-e[:,2]+q)
  a=2+.15*d[:,2]+.1*np.cos(2*np.pi*2*t)+.05*q;b=3+.2*e[:,0]+.1*np.sin(2*np.pi*2*t)+.03*q
  wt=1+.2*d[:,0]+.15*e[:,2];wt/=wt.sum();chi=.2*np.sin(2*np.pi*7*t)+.1*d[:,2]+.04*q;orig=10+.4*np.sin(2*np.pi*3*t)+.1*q;h=2+.3*np.cos(2*np.pi*5*t)+.05*q
  aa=(orig+h*a-orig)/h;bb=(orig+h*b-orig)/h;err=max(err,float(np.max(abs(aa-a))),float(np.max(abs(bb-b))))
  D=np.column_stack((aa,bb,v,w,al,be,ga,wt,chi,np.full(N,orig),np.full(N,h)))
  M=np.einsum('n,nij->ij',wt,closed(D));qd=M[3,0]+M[3,1:]@np.array([.2,.3,.4]);q=.6*q+.4*np.tanh(qd.real-.6);qs.append(q);records.append(D)
  state=np.stack((al>0,be>0));sw+=0 if prev is None else np.count_nonzero(state!=prev);prev=state;minp=min(minp,float(np.min(1-abs(al)-abs(be)-abs(ga))));margin=min(margin,float(np.min(b-np.linalg.norm(w,axis=1))))
 return np.concatenate(records),dict(feedback_min=min(qs),feedback_max=max(qs),feedback_final=qs[-1],dominance_switches=int(sw),SIM_error=err,density_lower_bound=minp/4,denominator_spectral_margin=margin)
def quad(D,K,tau=1,o=True):
 x,g=leggauss(K);s,z=np.meshgrid(x,x,indexing='ij');s=s.ravel()[None,:,None];z=z.ravel()[None,:,None];wg=np.outer(g,g).ravel()[None,:]/4;out=[]
 for j in range(0,len(D),256):
  a,b,v,w,al,be,ga=fields(D[j:j+256],tau,o);a=a[:,None,None];b=b[:,None,None];V=s*v[:,None,:];W=z*w[:,None,:];p=wg*(1+al[:,None]*s[0,:,0]+be[:,None]*z[0,:,0]+ga[:,None]*(s*z)[0,:,0]);dot=tau*np.sum(V*W,axis=-1,keepdims=True);cross=1j*np.cross(V,W) if o else 0;den=b*b-tau*np.sum(W*W,axis=-1,keepdims=True)
  avg=lambda c:np.einsum('nk,nki->ni',p,c);join=lambda c,u:np.concatenate((np.broadcast_to(c,(len(a),K*K,1)),u),axis=-1)
  out.append(np.stack((avg(join(a+b,V+W)),avg(join(a-b,V-W)),avg(join(a*b+dot,b*V+a*W+cross)),avg(join((a*b-dot)/den,(b*V-a*W-cross)/den))),axis=1))
 return np.concatenate(out)
def macro(D,F,T):return np.einsum('n,nij->ij',D[:,11]/T,F)
def bench(f,n=5):
 f();ts=[]
 for _ in range(n):
  t=time.perf_counter();f();ts.append((time.perf_counter()-t)*1000)
 return float(np.median(ts))
def serial(F):return np.stack((F.real,F.imag),axis=-1).tolist()
def mat(C):return C[...,0,None,None]*I+np.einsum('...i,ijk->...jk',C[...,1:],S)
def controls(D):
 R=D[::32];rng=np.random.default_rng(28);s=rng.uniform(-1,1,len(R));z=rng.uniform(-1,1,len(R));A=np.column_stack((R[:,0],s[:,None]*R[:,2:5]));B=np.column_stack((R[:,1],z[:,None]*R[:,5:8]));Am=mat(A);Bm=mat(B);chi=R[:,12,None,None];At=Am-chi*I;Bt=Bm-chi*I;A1=At+chi*I;B1=Bt+chi*I
 ref=[Am+Bm,Am-Bm,Am@Bm,Am@np.linalg.inv(Bm)];trans=[A1+B1-chi*I,A1-B1-chi*I,A1@B1-chi*I,A1@np.linalg.inv(B1)-chi*I];mt=max(float(np.max(abs(f-(g+chi*I)))) for f,g in zip(ref,trans))
 a=A[:,:1];b=B[:,:1];v=A[:,1:];w=B[:,1:];dot=np.sum(v*w,1,keepdims=True);cross=1j*np.cross(v,w);den=b*b-np.sum(w*w,1,keepdims=True);c=[A+B,A-B,np.concatenate((a*b+dot,b*v+a*w+cross),1),np.concatenate(((a*b-dot)/den,(b*v-a*w-cross)/den),1)]
 eq=max(float(np.max(abs(mat(x)-y))) for x,y in zip(c,ref));rho=(I+np.einsum('i,ijk->jk',[.2,.3,.4],S))/2;qd=float(np.max(abs(np.trace(rho@ref[3],axis1=-2,axis2=-1)-(c[3][:,0]+c[3][:,1:]@np.array([.2,.3,.4])))))
 k=np.array([1,2,3])/np.sqrt(14);t=np.linspace(0,2*np.pi,257);U=np.cos(t[:,None,None]/2)*I-1j*np.sin(t[:,None,None]/2)*np.einsum('i,ijk->jk',k,S);Ud=U.conj().transpose(0,2,1);rv=np.array([rot(np.array([0.,0.,1.]),k,ang) for ang in t]);return dict(MT=mt,matched_matrix=eq,QD=qd,rotation=float(np.max(abs(U@S[2]@Ud-np.einsum('ni,ijk->njk',rv,S)))),Born=float(np.max(abs(abs(U[:,1,0])**2-(1-rv[:,2])/2))),unitarity=float(np.max(abs(U@Ud-I))))
if __name__=='__main__':
 N,T,K=64,256,12;D,checks=data(N,T);res={'N':N,'T':T,'K':K,'nodes':len(D),'continuous_quadrature_points_per_model':len(D)*K*K,'checks':checks,'controls':controls(D),'models':{}}
 for name,tau,o in [('ONL',0,False),('OMNL',1,False),('ONL_tau_minus1',-1,False),('OONL',1,True)]:
  C=closed(D,tau,o);Q=quad(D,K,tau,o);B=closed(D,tau,o,True);M=macro(D,C,T);MB=macro(D,B,T);res['models'][name]={'macro':serial(M),'binary_matched_moments_macro':serial(MB),'binary_difference_by_op':np.max(abs(M-MB),axis=1).tolist(),'quadrature_error_by_op':np.max(abs(C-Q),axis=(0,2)).tolist(),'closed_ms':bench(lambda:macro(D,closed(D,tau,o),T))}
 a,b=D[:,0],D[:,1];cl=lambda:np.einsum('n,ni->i',D[:,11]/T,np.column_stack((a+b,a-b,a*b,a/b)));res['classical_macro']=cl().tolist();res['classical_ms']=bench(cl);res['OONL_quad_ms']=bench(lambda:macro(D,quad(D,K),T),3);res['OONL_speedup']=res['OONL_quad_ms']/res['models']['OONL']['closed_ms']
 D2,ck2=data(128,512);res['resolution_change_by_op']=np.max(abs(macro(D2,closed(D2),512)-macro(D,closed(D),256)),axis=1).tolist();res['finer_checks']=ck2;res['source']={'abs_inverse_mean_cutoffs':[float(np.log(1/e)/(1-e)) for e in (.1,.01,.001,.0001)],'cutoffs':[.1,.01,.001,.0001]};(P/'results.json').write_text(json.dumps(res,indent=2));print(json.dumps(res,indent=2))
