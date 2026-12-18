from switch_control import *
from source import select_c,groups
from scipy.special import roots_legendre
import source
# Native directional family check: signed paths [1,-c], positive covariance (1,r;r,1), vs scalar formula.
rng=np.random.default_rng(15);checks=[]
for i in range(100):
 w=rng.uniform(0,1,12);r=rng.uniform(0,1);b=rng.uniform(0,12)
 for kind in groups:
  c=select_c(w,r,kind,b);v=np.stack([np.ones(12),-c],axis=1);C=np.array([[1,r],[r,1]]);res=np.einsum('ni,ij,nj->n',v,C,v);ref=1+c*c-2*r*c
  # Dual source E²=0: (1-(c+E)r...) derivative of rate factor, numerical check.
  grad=2*(c-r);eps=1e-5;fd=((1+(c+eps)**2-2*r*(c+eps))-(1+(c-eps)**2-2*r*(c-eps)))/(2*eps)
  # OMNL split: source pair projections; reconstruct shared mean and contrast.
  plus=1+c;minus=1-c;split=np.max(abs((plus-minus)/2-c));checks.append(dict(case=i,kind=kind,variance_error=max(abs(res-ref)),dual_derivative_error=max(abs(grad-fd)),split_error=split,budget_excess=max(0,c@c-b),min_residual=min(res)))
pd.DataFrame(checks).to_csv(out/'source_algebra.csv',index=False)
# Candidate: weight two-body error rates for code-aware control. Same physical budget.
original=source.select_c
def weighted(w,r,kind,budget):
 if kind=='OONL_QEC':return original(w*np.r_[np.ones(3),np.full(9,20.)],r,'OONL',budget)
 return original(w,r,kind,budget)
source.select_c=weighted
rows=[];matches=[]
for pr in [.003,.01,.03]:
 for kind in ['ONL','OONL','OONL_QEC']:
  a,p,e=sim(kind=kind,pairrate=pr,dt=.05,keep=True);rows.append(a);print('weighted',kind,pr,a['Fe'],flush=True)
  if kind=='OONL_QEC':
   b,q,f=sim(kind=kind,pairrate=pr,dt=.05,native=False,keep=True);matches.append(dict(pair=pr,Fe_diff=abs(a['Fe']-b['Fe']),L1=np.abs(p-q).sum(),same_events=len(e)==len(f) and all(x['action']==y['action'] and x['bank']==y['bank'] and x['t_end']==y['t_end'] for x,y in zip(e,f))))
pd.DataFrame(rows).to_csv(out/'code_aware.csv',index=False);pd.DataFrame(matches).to_csv(out/'code_aware_matched.csv',index=False)
