import numpy as np, json, csv, time, itertools
from pathlib import Path
from r03_reference import data,closed,quad,macro,bench,grid,rot,controls
P=Path(__file__).parent
# S: equivalent source chart vs ordinary origin. Not an ablation of the full source ontology.
# G: scalar (0) vs continuously distributed full Pauli geometry (1).
# D: ordinary arithmetic (0) vs ONL-MT with changing chi applied to fixed labels (1).
def chart(X,S):
 Y=X.copy()
 if S:
  o,h=X[:,13:14],X[:,14:15]; Y[:,:2]=(o+h*X[:,:2]-o)/h
 else:
  Y[:,:2]=X[:,:2]
 return Y

def calc(X,S,G,D,kind='sphere',numeric=False):
 Y=chart(X,S); chi=Y[:,12] if D else np.zeros(len(Y));Y[:,:2]+=chi[:,None]
 a,b=Y[:,:2].T
 if not G:
  C=np.zeros((len(Y),4,4),complex);C[:,:,0]=np.column_stack([a+b,a-b,a*b,a/b])
 else:
  tau,o={'sphere':(1,True),'dual':(0,False),'split':(1,False),'complex':(-1,False)}[kind]
  C=quad(Y,16,tau,o) if numeric else closed(Y,tau,o)
 C[:,:,0]-=chi[:,None]
 return C

def reduce(X,C,T):return macro(X,C,T)

def autonomous(N,T,S,G,D,kind='sphere',speed=1):
 d=grid(N);e=rot(d[(np.arange(N)*37)%N],np.array([1,1,1])/np.sqrt(3),.39);k=np.array([1,2,3])/np.sqrt(14);l=np.array([-2,1,1])/np.sqrt(6);q=0.;qs=[];out=[];records=[];prev=None;sw=0
 for t in (np.arange(T)+.5)/T:
  v=rot(d,k,2*np.pi*23*speed*t+.3*q)*(1+.2*np.sin(2*np.pi*11*speed*t+d[:,0]+q))[:,None];w=rot(e,l,2*np.pi*31*speed*t+.4*q)*(1+.15*np.cos(2*np.pi*13*speed*t+e[:,1]-q))[:,None]
  al=.27*np.tanh(2*np.sin(2*np.pi*17*speed*t+2*d[:,0]+q));be=.26*np.tanh(2*np.cos(2*np.pi*19*speed*t+2*e[:,1]-q));ga=.29*np.sin(2*np.pi*7*speed*t+d[:,2]-e[:,2]+q)
  a=2+.15*d[:,2]+.1*np.cos(2*np.pi*2*t)+.05*q;b=3+.2*e[:,0]+.1*np.sin(2*np.pi*2*t)+.03*q
  wt=1+.2*d[:,0]+.15*e[:,2];wt/=wt.sum();chi=.2*np.sin(2*np.pi*7*t)+.1*d[:,2]+.04*q;orig=10+.4*np.sin(2*np.pi*3*t)+.1*q;h=2+.3*np.cos(2*np.pi*5*t)+.05*q
  X=np.column_stack((a,b,v,w,al,be,ga,wt,chi,np.full(N,orig),np.full(N,h)))
  C=calc(X,S,G,D,kind);M=np.einsum('n,nij->ij',wt,C);qd=M[3,0]+M[3,1:]@np.array([.2,.3,.4]);q=.6*q+.4*np.tanh(qd.real-.6);qs.append(q);out.append(M);records.append(X)
  state=np.stack((al>0,be>0));sw+=0 if prev is None else np.count_nonzero(state!=prev);prev=state
 return np.concatenate(records),np.array(out),np.array(qs),int(sw)

# independent matched conventional matrix quadrature for full directional representation.
def matched(X,D,K=16):
 from numpy.polynomial.legendre import leggauss
 from r03_reference import mat
 x,w=leggauss(K);s,z=np.meshgrid(x,x,indexing='ij');s=s.ravel();z=z.ravel();wt=np.outer(w,w).ravel()/4;out=[]
 for Y in np.array_split(X,max(1,(len(X)+63)//64)):
  a,b=Y[:,:2].T;chi=Y[:,12] if D else np.zeros(len(Y));a=a+chi;b=b+chi
  ac=np.concatenate((np.broadcast_to(a[:,None,None],(len(Y),len(s),1)),s[None,:,None]*Y[:,None,2:5]),axis=2);bc=np.concatenate((np.broadcast_to(b[:,None,None],(len(Y),len(z),1)),z[None,:,None]*Y[:,None,5:8]),axis=2)
  A,B=mat(ac),mat(bc);p=wt[None,:]*(1+Y[:,8,None]*s+Y[:,9,None]*z+Y[:,10,None]*s*z);I=np.eye(2);sh=chi[:,None,None,None]*I
  out.append(np.stack([np.einsum('nk,nkij->nij',p,C-sh) for C in (A+B,A-B,A@B,A@np.linalg.inv(B))],axis=1))
 return np.concatenate(out)

def main():
 from r03_reference import mat
 N,T=64,256;X,ck=data(N,T);res={'N':N,'T':T,'nodes':len(X),'R03_checks':ck,'factorial':{},'autonomous':{},'families':{},'stress':{}}
 F={}
 for S,G,D in itertools.product(range(2),repeat=3):
  C=calc(X,S,G,D);F[S,G,D]=C;M=reduce(X,C,T)
  res['factorial'][f'{S}{G}{D}']={'scalar':M[:,0].real.tolist(),'internal_norm':np.linalg.norm(M[:,1:],axis=1).tolist(),'ms':bench(lambda:reduce(X,calc(X,S,G,D),T),7)}
 res['source_chart_max_error']=max(float(np.max(abs(F[1,g,d]-F[0,g,d]))) for g,d in itertools.product(range(2),repeat=2))
 res['geometry_effect_D0']=(reduce(X,F[0,1,0]-F[0,0,0],T)[:,0].real).tolist();res['law_effect_G0']=(reduce(X,F[0,0,1]-F[0,0,0],T)[:,0].real).tolist();res['interaction_GD']=(reduce(X,F[0,1,1]-F[0,1,0]-F[0,0,1]+F[0,0,0],T)[:,0].real).tolist()
 for k in ['dual','split','complex','sphere']:
  for D in [0,1]:
   C=calc(X,1,1,D,k);q=calc(X[::32],1,1,D,k,True);res['families'][f'{k}_{D}']={'scalar':reduce(X,C,T)[:,0].real.tolist(),'quad_error':float(np.max(abs(C[::32]-q)))}
 for D in [0,1]:
  C=F[0,1,D];res[f'matched_matrix_error_D{D}']=float(np.max(abs(mat(C[::32])-matched(X[::32],D))))
 res['geometry_vs_aligned_max']=float(np.max(abs(F[0,1,0][:,2:]-calc(X,0,1,0,'split')[:,2:])))
 # True zero vs zero-labelled operator, identical with or without source name.
 Z=X[::16].copy();Z[:,1]=0.;r=np.linalg.norm(Z[:,5:8],axis=1);u=Z[:,5:8]/r[:,None];B=np.column_stack((np.zeros(len(Z)),u));Bm=mat(B);res['zero']={'tested_directions':len(B),'inverse_residual':float(np.max(abs(Bm@Bm-np.eye(2)))),'true_zero_invertible':False,'source_identity_output':'Omega (special law only); ordinary inverse product I'}
 # Autonomous model-specific feedback (not common-trace replay). Speeds 1x and 2x at separate sampling resolutions.
 for N,T,speed in [(64,256,1),(128,512,2)]:
  for S,G,D in itertools.product(range(2),repeat=3):
   XX,M,q,sw=autonomous(N,T,S,G,D,speed=speed);key=f'{N}x{T}_speed{speed}_{S}{G}{D}';res['autonomous'][key]={'macro_scalar':M.mean(axis=0)[:,0].real.tolist(),'feedback_final':float(q[-1]),'feedback_min':float(q.min()),'feedback_max':float(q.max()),'switches':sw,'nodes':len(XX)}
 # actual equal-target timing; standard math uses exactly the same analytic kernel.
 C=calc(X,0,1,1);Q=calc(X,0,1,1,numeric=True);res['equal_target_error']=float(np.max(abs(C-Q)));res['analytic_ms']=bench(lambda:reduce(X,calc(X,0,1,1),256),7);res['quadrature_ms']=bench(lambda:reduce(X,calc(X,0,1,1,numeric=True),256),3);res['speedup']=res['quadrature_ms']/res['analytic_ms']
 # Correct exact integral vs early average, at dynamic law D=1.
 Y=chart(X,0);chi=Y[:,12];a=Y[:,0]+chi;b=Y[:,1]+chi;v=Y[:,2:5]*Y[:,8,None]/3;w=Y[:,5:8]*Y[:,9,None]/3;A=mat(np.column_stack((a,v)));B=mat(np.column_stack((b,w)));Cmat=A@np.linalg.inv(B)-chi[:,None,None]*np.eye(2);early=np.trace(Cmat,axis1=-2,axis2=-1).real/2;ex=F[0,1,1][:,3,0].real;res['early_average']={'max_scalar_div_error':float(np.max(abs(ex-early))),'mean_div_exact':float(np.dot(X[:,11]/256,ex)),'mean_div_early':float(np.dot(X[:,11]/256,early))}
 # Same algebra, denominator margin approaches singularity. Analytic expected inverse vs finite quadrature.
 for eps in [.1,.01,.001,.0001]:
  Y=X[:64].copy();Y[:,1]=np.linalg.norm(Y[:,5:8],axis=1)+eps;C=calc(Y,0,1,0);Q=calc(Y,0,1,0,numeric=True);res['stress'][str(eps)]={'max_div_error_K16':float(np.max(abs(C[:,3]-Q[:,3]))),'max_div_norm':float(np.max(np.linalg.norm(C[:,3],axis=1)))}
 (P/'results.json').write_text(json.dumps(res,indent=2));print(json.dumps(res,indent=2))
if __name__=='__main__':main()
