import pandas as pd, numpy as np, pathlib, json
from scipy.stats import spearmanr
from scipy.optimize import minimize
from scipy.special import log_ndtr
P=pathlib.Path(__file__).parent
x=pd.concat([pd.read_csv(P/'sweep_part1.csv'),pd.read_csv(P/'sweep_part2.csv')]+[pd.read_csv(P/f'remain{i}.csv') for i in range(4)],ignore_index=True)
assert len(x)==5730 and x.id.nunique()==1146 and not x.duplicated(['id','method']).any()
# Preserve exact integer counts/witnesses (all <=2^50, exactly representable). Portfolio peak includes failed attempts and is not a final-order width.
x['censored']=x.status!='EXACT';x['peak_lower_bound']=x.peak
x=x.drop(columns=['rss_kib']) # process cumulative RSS invalid for per-method comparison
x.to_csv(P/'sweep_all.csv',index=False)
a=x[x.method=='guarded'].copy();r=x[x.family=='random3'].copy();r['logpeak']=np.log2(r.peak)
def summarize(g):
 return pd.Series(dict(N=len(g),exact=(~g.censored).sum(),capped=g.censored.sum(),peak_p10_lower=g.peak.quantile(.1),peak_median_lower=g.peak.median(),peak_p90_lower=g.peak.quantile(.9),transitions_median_lower=g.transitions.median(),observed_runtime_median_ms=g.ms.median(),exact_runtime_median_ms=g.loc[~g.censored,'ms'].median()))
s=r.groupby(['method','n','ratio']).apply(summarize,include_groups=False).reset_index();s.to_csv(P/'strata.csv',index=False)
rows=[]
for (method,ratio),g in r[r.method!='portfolio'].groupby(['method','ratio']):
 X=g.n.to_numpy();y=g.logpeak.to_numpy();c=g.censored.to_numpy();z=(X-35)/10
 slope,intercept=np.polyfit(X,y,1)
 def nll(p):
  mu=p[0]+p[1]*z;sig=np.exp(p[2]);t=(y-mu)/sig
  return -np.sum(np.where(c,log_ndtr(-t),-.5*t*t-np.log(sig)-.5*np.log(2*np.pi)))
 p=minimize(nll,[7,2,0],method='L-BFGS-B',bounds=[(-30,50),(-20,50),(-5,5)]) if (~c).sum()>=20 else None
 rows.append(dict(method=method,ratio=ratio,N=len(g),exact=(~c).sum(),censored=c.sum(),lower_bound_ols_bits_per_var=slope,tobit_bits_per_var=p.x[1]/10 if p is not None and p.success else np.nan,tobit_sigma=np.exp(p.x[2]) if p is not None and p.success else np.nan,model='Gaussian log2(peak), censor at log2(1025); descriptive not asymptotic'))
pd.DataFrame(rows).to_csv(P/'growth_fits.csv',index=False)
w=[]
for method,g in r[r.method!='portfolio'].groupby('method'):
 v=g[(g.path_width_upper>=0)&~g.censored];vv=g[g.path_width_upper>=0];w.append(dict(method=method,exact_with_width=len(v),all_with_width=len(vv),exact_spearman=spearmanr(v.path_width_upper,v.logpeak).statistic if len(v)>2 else np.nan,lower_bound_spearman=spearmanr(vv.path_width_upper,vv.logpeak).statistic,median_gap_width_minus_logpeak=(v.path_width_upper-v.logpeak).median(),bound_violations=(vv.logpeak>vv.path_width_upper+1e-9).sum()))
pd.DataFrame(w).to_csv(P/'width_analysis.csv',index=False)
print('FITS\n',pd.DataFrame(rows).query('method=="guarded"').to_string(index=False));print('WIDTH\n',pd.DataFrame(w).to_string(index=False));print('SUMMARY\n',s[(s.method=='guarded')&(s.ratio==4.26)].to_string(index=False));print('METHODS\n',r.groupby('method').apply(summarize,include_groups=False).to_string());print('BASELINES',a.ref_status.value_counts().to_dict(),a.bdd_status.value_counts().to_dict());print('DPLL v BDD exact both',len(a[(a.ref_status=='EXACT')&(a.bdd_status=='EXACT')]),'mismatch',((a.ref_count!=a.bdd_count)&(a.ref_status=='EXACT')&(a.bdd_status=='EXACT')).sum());print('new exact DP rows',(~x.censored).sum(),'validated independently',((~x.censored)&((x.ref_status=='EXACT')|(x.bdd_status=='EXACT'))).sum(),'SAT witnesses',((~x.censored)&(x['count']>0)).sum())
paired=a[(a.ref_status=='EXACT')&~a.censored];print('paired guard/DPLL median', (paired.ms/paired.ref_ms).median(),len(paired));print('exact all by family\n',x.groupby(['family','method']).status.apply(lambda s:(s=='EXACT').sum()).unstack());print('portfolio rescue',len(x[(x.method=='portfolio')&~x.censored])-len(a[~a.censored]));print('BDD paired guard',len(a[(a.bdd_status=='EXACT')&~a.censored]),(a.loc[(a.bdd_status=='EXACT')&~a.censored,'ms']/a.loc[(a.bdd_status=='EXACT')&~a.censored,'bdd_ms']).median())
