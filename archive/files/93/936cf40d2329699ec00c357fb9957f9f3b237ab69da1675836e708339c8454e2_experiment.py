import numpy as np, json
from scipy.stats import norm
from scipy.integrate import quad
from scipy.optimize import linprog
from pathlib import Path
rng=np.random.default_rng(11); out={}
# dual jets via analytic derivatives, finite differences independent
S,K,r,q,v,T=100.,100.,.05,.02,.2,1.
def call(s):
 d=(np.log(s/K)+(r-q+v*v/2)*T)/(v*np.sqrt(T)); return s*np.exp(-q*T)*norm.cdf(d)-K*np.exp(-r*T)*norm.cdf(d-v*np.sqrt(T))
d=(np.log(S/K)+(r-q+v*v/2)*T)/(v*np.sqrt(T)); h=.01
out['option']={'price':call(S),'delta':np.exp(-q*T)*norm.cdf(d),'gamma':np.exp(-q*T)*norm.pdf(d)/(S*v*np.sqrt(T)),'delta_fd':(call(S+h)-call(S-h))/(2*h),'gamma_fd':(call(S+h)-2*call(S)+call(S-h))/h**2,'quadrature':np.exp(-r*T)*quad(lambda z:max(S*np.exp((r-q-v*v/2)*T+v*np.sqrt(T)*z)-K,0)*norm.pdf(z),-12,12,epsabs=1e-9)[0]}
# covariance spectral factor, certified discarded risk
n=128; Q,_=np.linalg.qr(rng.normal(size=(n,n))); lam=.04*.8**np.arange(n); C=(Q*lam)@Q.T; w=rng.normal(size=(1000,n)); w/=np.linalg.norm(w,axis=1)[:,None]; full=np.einsum('bi,ij,bj->b',w,C,w); rows=[]
for k in [4,8,16,24,32,48]:
 approx=((w@Q[:,:k])**2)@lam[:k]; err=full-approx; rows.append(dict(rank=k,max_error=float(err.max()),bound=float(lam[k]),mean_relative=float(np.mean(err/full)),storage_reduction=1-(n*k+k)/n**2))
out['rank']=rows
# zero net equity different risk; recovery
x=rng.normal(size=(1000,2)); F=np.ones((2,2))/2; D=np.eye(2)-F; out['recovery']={'max_error':float(np.max(np.abs(x@F@F+x@D@D-x))),'main_only_rmse':float(np.sqrt(np.mean((x@F-x)**2)))}
# zero expectation ratio scenario
A=np.array([-6,6/7,6/7,-6]); B=np.array([1,-1/7,1/7,-1]); p=np.array([.25,1.75,5.25,.75])/8; out['QD']={'EA':p@A,'EB':p@B,'Eratio':p@(A/B),'variance':p@((A/B)**2)-(p@(A/B))**2}
# systemic clearing: outside leakage 20%; ring
P=np.array([[0,.8,0],[0,0,.8],[.8,0,0]]); bar=np.ones(3)*100
out['clearing']=[]
for e0 in [20,10,0]:
 e=np.array([e0,20,20]); z=bar.copy()
 for i in range(1000):
  zz=np.minimum(bar,e+P.T@z)
  if np.max(abs(zz-z))<1e-10: break
  z=zz
 out['clearing'].append({'external':e.tolist(),'payments':zz.tolist(),'shortfall':float(sum(bar-zz)),'iterations':i+1,'residual':float(np.max(abs(zz-np.minimum(bar,e+P.T@zz))))})
# risk tail scenarios, ES correct empirical top 1%
N=100000; loss=rng.standard_t(3,N); g=rng.normal(0,np.sqrt(3),N); out['tail']={name:{'VaR99':float(np.quantile(a,.99)),'ES99':float(np.sort(a)[-1000:].mean())} for name,a in [('student_t3',loss),('normal',g)]}
# robust incomplete market: S0=100, terminal 60,100,140 r=0, call K=100
M=np.array([[1,1,1],[60,100,140]]); b=[1,100]; payoff=np.array([0,0,40]); out['robust']={'lower':linprog(payoff,A_eq=M,b_eq=b,bounds=(0,None),method='highs').fun,'upper':-linprog(-payoff,A_eq=M,b_eq=b,bounds=(0,None),method='highs').fun}
# discounted cashflow with duration
cf=np.array([5,5,105]); t=np.arange(1,4); y=.04; pv=cf*np.exp(-y*t); out['bond']={'PV':pv.sum(),'dPdy':-t@pv,'d2Pdy2':(t*t)@pv,'duration':t@pv/pv.sum()}
# sorting adaptive tied groups; exact reference
keys=rng.integers(0,10000,10000); extra=rng.normal(size=(10000,3)); ids=sorted(range(len(keys)),key=lambda i:(keys[i],*extra[i])); counts=np.bincount(keys); tied=counts[keys]>1; adapt=sorted(range(len(keys)),key=lambda i:(keys[i],*(extra[i] if tied[i] else [0,0,0]))); out['sort']={'same':ids==adapt,'eager_keys':40000,'adaptive_keys':int(10000+3*tied.sum())}
# rough kernel quadrature L1 error using positive exponential mixture quadrature
from scipy.special import gamma
H=.1; a=.5-H; ts=np.geomspace(1e-4,1,1000); truth=ts**(-a)/gamma(1-a); out['kernel']=[]
for m in [16,32,64,128]:
 edges=np.linspace(-12,16,m+1); u=(edges[1:]+edges[:-1])/2; x=np.exp(u); weights=np.exp(a*u)*(edges[1]-edges[0])/(gamma(a)*gamma(1-a)); approx=np.exp(-ts[:,None]*x)@weights; out['kernel'].append({'factors':m,'relative_L2_grid':float(np.linalg.norm(approx-truth)/np.linalg.norm(truth))})
Path(__file__).with_name('results.json').write_text(json.dumps(out,indent=2)); print(json.dumps(out,indent=2))
