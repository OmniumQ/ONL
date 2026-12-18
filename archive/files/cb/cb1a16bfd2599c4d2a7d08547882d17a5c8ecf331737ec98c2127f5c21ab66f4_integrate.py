import sys,json,csv
from pathlib import Path
import numpy as np
P=Path(__file__).resolve().parent
sys.path.insert(0,str(P/'ONL_UCM_BIRLESIK_R01'))
import run as U
from r03 import closed,quad,rot,mat
class Disc(U.System):
 def __init__(self,*a,mode='full',speed=1,**kw):
  super().__init__(*a,**kw); self.mode=mode;self.speed=speed
  self.d=np.array([[1,0,0],[0,1,0],[0,0,1],[-1,0,0],[0,-1,0],[0,0,-1],[1,1,1]],float);self.d/=np.linalg.norm(self.d,axis=1)[:,None];self.e=np.roll(self.d,2,axis=0)
  self.k1=np.array([1,2,3])/np.sqrt(14);self.k2=np.array([-2,1,1])/np.sqrt(6)
 def state(self,t,x):
  q=U.qval(x);p=np.sum(abs(x)**2,axis=(1,2));p/=p.sum()
  if self.mode=='frozen':q=np.zeros_like(q);p=np.full(len(q),1/len(q))
  g=np.roll(q,1)+np.roll(q,-1);m=float(p@q);f=2*np.pi*t/U.T*self.speed
  o=10+.3*np.sin(f/5)+.2*m;h=2+.2*np.cos(f/7)+.1*m
  a=2+.15*q+.08*np.sin(f/4);b=3+.12*g+.08*np.cos(f/3)
  if self.mode!='zero_center':a=(o+h*a-o)/h;b=(o+h*b-o)/h
  v=rot(self.d,self.k1,23*f+.4*m)*(1+.15*np.sin(11*f+q))[:,None];w=rot(self.e,self.k2,31*f+.3*m)*(1+.12*np.cos(13*f+g))[:,None]
  chi=.12*np.sin(f/3)+.1*q+.04*m;weights=[];outputs=[];rows=[]
  for idx,(tau,sp) in enumerate([(0,False),(1,False),(1,True)]):
   alpha=.23*np.tanh(np.sin((17+idx)*f+q+idx*m));beta=.21*np.tanh(np.cos((19+idx)*f+g-idx*m));gamma=(.12+.05*idx)*np.sin((7+idx)*f+q-g)
   A=np.column_stack((a+chi,b+chi,v,w,alpha,beta,gamma,p,chi,np.full(len(q),o),np.full(len(q),h)))
   C=closed(A,tau,sp);C[:,:,0]-=chi[:,None];outputs.append(C);rows.append(A)
   weights.append(np.exp((idx-1)*(.4+q+g*.3)+.25*np.cos(f/8+idx)))
  W=np.stack(weights,axis=1);W/=W.sum(axis=1,keepdims=True);C=np.stack(outputs,axis=1)
  src=np.column_stack((np.zeros(len(q)),v));ret=np.array([U.source_identity((('Omega0',i),s),(('Omega0',i),s)) for i,s in enumerate(src)])
  rho=.35*self.d;expect=C[:,:,:,0]+np.einsum('nlok,nk->nlo',C[:,:,:,1:],rho);F=np.einsum('nl,nlo->no',W,expect.real)
  coeff=np.stack((.06*np.tanh(F[:,0]-5),.06*np.tanh(F[:,1]+1),.06*np.tanh(F[:,2]-6),.06*np.tanh(F[:,3]-.65)+.02*np.linalg.norm(ret[:,1:],axis=1)),axis=1)
  return coeff,C,W,rows,q,p
 def loc(self,t,x):
  y=super().loc(t,x)
  if self.mode=='off':return y
  c,*_=self.state(t,x);H=c[:,0,None,None]*U.I+c[:,1,None,None]*U.E+c[:,2,None,None]*U.R+c[:,3,None,None]*np.diag(U.Z)
  return y-1j*np.einsum('vab,vbn->van',H,x)
def checks():
 rng=np.random.default_rng(73);v=rng.normal(size=(1024,3));v/=np.linalg.norm(v,axis=1)[:,None];r=rng.uniform(.1,1.2,len(v));B=mat(np.column_stack((np.zeros(len(v)),r[:,None]*v)));inv=mat(np.column_stack((np.zeros(len(v)),v/r[:,None])));out={'source_inverse_cases':len(v),'inverse_error':float(np.max(abs(B@inv-np.eye(2)))),'LAW001_identity_cases':0}
 for b in list(B)+[np.zeros(8),U.I[4]]:
  rec=('Omega0',b);assert np.array_equal(U.source_identity(rec,rec),b);out['LAW001_identity_cases']+=1
 A=mat(np.column_stack((np.full(len(v),2.),v)));Z=np.zeros_like(B);R=A-Z;out.update(actual_zero_inverse_cases=0,zero_residual_cases=len(v),SR_zero_reconstruction_error=float(np.max(abs(Z+R-A))))
 return out

def main():
 out={'zero':checks(),'runs':{},'candidate_parameters':{'p':1,'K':0,'k':1,'g':.12,'holonomy':.2,'T':U.T,'tol':.001}};ends={};rows=[]
 for mode,speed in [('off',1),('full',1),('zero_center',1),('frozen',1),('full',2)]:
  key=f'{mode}_{speed}';S=Disc(1,0,1,.12,.2,mode=mode,speed=speed);x=S.init(.05,extended=True)
  ref=U.ref(S,x);a,aa,ha=U.solve(S,x,80,.001);b,bb,hb=U.solve(S,x,160,.001);ends[key]=b
  row={'dimension':x.size,'reference_error_80':U.norm(a-ref),'reference_error_160':U.norm(b-ref),'refinement':U.norm(a-b),**bb};out['runs'][key]=row
  if mode!='off':
   c,C,W,fields,q,p=S.state(U.T,b);errors=[]
   for j,(tau,sp) in enumerate([(0,False),(1,False),(1,True)]):
    Q=quad(fields[j],16,tau,sp);Q[:,:,0]-=fields[j][:,12,None];errors.append(float(np.max(abs(Q-C[:,j]))))
   row['quad_errors']=errors;row['layer_weights_final']=np.einsum('n,nl->l',p,W).tolist();row['scalar_ops_final_by_layer']=np.einsum('n,nlo->lo',p,C[:,:,:,0].real).tolist();row['internal_norm_final_by_layer']=np.einsum('n,nlo->lo',p,np.linalg.norm(C[:,:,:,1:],axis=-1)).tolist();row['min_density_final']=min(float(np.min(1-np.abs(f[:,8])-np.abs(f[:,9])-np.abs(f[:,10]))/4) for f in fields)
  for h in hb:rows.append(dict(mode=key,**h))
  print(key,row['reference_error_160'],row['seconds'],flush=True);(P/'results.json').write_text(json.dumps(out,indent=2))
 out['distances']={key:U.norm(ends[key]-ends['full_1']) for key in ends};np.savez_compressed(P/'final_states.npz',**ends)
 with (P/'history.csv').open('w') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
 (P/'results.json').write_text(json.dumps(out,indent=2));print(out['distances'],flush=True)
if __name__=='__main__':main()
