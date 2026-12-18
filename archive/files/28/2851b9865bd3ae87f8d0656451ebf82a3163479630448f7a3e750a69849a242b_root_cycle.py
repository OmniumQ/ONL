import numpy as np,json
from run import dirs,fields,operands,summary,SIG,MODES,P

def cycle():
 d=dirs(128); T=256; data={};
 for m in MODES:
  q=0.;counts=dict(total=0,positive=0,negative=0,zero_projection=0,invertible=0,stable=0,zero_projection_stable=0,unresolved=0,ill_conditioned=0,actually_zero=0,ledger_error=0.,inverse_residual=0.); pos=neg=0; last=None; flips=0
  for j in range(T):
   t=(j+.5)/T;a,_,v,w,_,_=fields(d,t,q,23)
   # signed context-selected root state; explicit zero scalar events; preserve angular information
   b=.85*np.sin(2*np.pi*23*t+np.arctan2(w[:,1],w[:,0])+.2*q)
   if j%8==0:b[:]=0.
   z=.5*w/np.linalg.norm(w,axis=1)[:,None];
   # actual inactive test: no internal realization at 1/32 steps
   if j%32==0:z[:]=0.
   A,B=operands(m,a,b,v,z,q);n=B.shape[-1];sv=np.linalg.svd(B,compute_uv=False);ok=sv[:,-1]>1e-10;stable=sv[:,-1]>=.05;zero=b==0;realzero=np.linalg.norm(B,axis=(1,2))==0
   counts['total']+=len(b);counts['positive']+=int((b>0).sum());counts['negative']+=int((b<0).sum());counts['zero_projection']+=int(zero.sum());counts['invertible']+=int(ok.sum());counts['stable']+=int(stable.sum());counts['zero_projection_stable']+=int((zero&stable).sum());counts['unresolved']+=int((~ok).sum());counts['ill_conditioned']+=int((ok&~stable).sum());counts['actually_zero']+=int(realzero.sum());
   # store singular operands as typed records, not output of division. Exact recovery check is trivial storage.
   if (~stable).any():
    ledger=(A[~stable].copy(),B[~stable].copy(),b[~stable].copy());counts['ledger_error']=max(counts['ledger_error'],float(np.max(abs(ledger[0]-A[~stable]))),float(np.max(abs(ledger[1]-B[~stable]))))
   R3=np.stack((A+B,A-B,A@B),1);s,i=summary(R3); div=0.
   if stable.any():
    Y=B[stable]; inv=np.linalg.inv(Y);D=A[stable]@inv;div=float(np.trace(D,axis1=-2,axis2=-1).real.mean()/n);counts['inverse_residual']=max(counts['inverse_residual'],float(np.max(abs(Y@inv-np.eye(n)))))
   # no invented division value for unresolved; update using first three operations and coverage-weighted valid division only
   target=np.tanh(.10*(s[0]-2)+.10*(s[1]-2)+.10*s[2]+.10*i[2]+.15*np.tanh(div)*stable.mean());alpha=np.exp(-12/T);q=alpha*q+(1-alpha)*target
   sg=np.sign(b);flips+=0 if last is None else int(((sg*last)<0).sum());last=sg
  counts.update(final_q=float(q),direct_positive_negative_changes=flips);data[m]=counts
 return data

def quantum():
 d=dirs(1024);a,b,v,w,c,_=fields(d,.347,.02,23);A,B=operands('D',a,b,v,w,.02);I=np.eye(2);axis=d;theta=.31+2*np.pi*d[:,2];K=np.einsum('nk,kij->nij',axis,SIG);U=np.cos(theta/2)[:,None,None]*I-1j*np.sin(theta/2)[:,None,None]*K;Ud=U.conj().swapaxes(-1,-2);X=A+c[:,None,None]*I;Y=B+c[:,None,None]*I;R=np.stack([X+Y-c[:,None,None]*I,X-Y-c[:,None,None]*I,X@Y-c[:,None,None]*I,X@np.linalg.inv(Y)-c[:,None,None]*I],1);XX=U@X@Ud;YY=U@Y@Ud;Q=np.stack([XX+YY-c[:,None,None]*I,XX-YY-c[:,None,None]*I,XX@YY-c[:,None,None]*I,XX@np.linalg.inv(YY)-c[:,None,None]*I],1);rho=(I+.4*K)/2;rr=U@rho@Ud;ex=np.trace(rho[:,None]@R,axis1=-2,axis2=-1);ex2=np.trace(rr[:,None]@Q,axis1=-2,axis2=-1)
 return dict(samples=len(d),unitarity_error=float(np.max(abs(U@Ud-I))),covariance_error=float(np.max(abs(Q-U[:,None]@R@Ud[:,None]))),QD_expectation_error=float(np.max(abs(ex-ex2))))
if __name__=='__main__':
 out=dict(root_cycle=cycle(),quantum=quantum());(P/'root_cycle_results.json').write_text(json.dumps(out,indent=2,allow_nan=False));print(json.dumps(out,indent=2))
