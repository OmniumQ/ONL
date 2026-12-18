import numpy as np, pandas as pd, matplotlib.pyplot as plt
from scipy.stats import spearmanr
from pathlib import Path
import json
p=Path(__file__).parent
raw='''2025-03-03 5849.72 22.78
2025-03-04 5778.15 23.51
2025-03-05 5842.63 21.93
2025-03-06 5738.52 24.87
2025-03-07 5770.20 23.37
2025-03-10 5614.56 27.86
2025-03-11 5572.07 26.92
2025-03-12 5599.30 24.23
2025-03-13 5521.52 24.66
2025-03-14 5638.94 21.77
2025-03-17 5675.12 20.51
2025-03-18 5614.66 21.70
2025-03-19 5675.29 19.90
2025-03-20 5662.89 19.80
2025-03-21 5667.56 19.28
2025-03-24 5767.57 17.48
2025-03-25 5776.65 17.15
2025-03-26 5712.20 18.33
2025-03-27 5693.31 18.69
2025-03-28 5580.94 21.65
2025-03-31 5611.85 22.28
2025-04-01 5633.07 21.77
2025-04-02 5670.97 21.51
2025-04-03 5396.52 30.02
2025-04-04 5074.08 45.31
2025-04-07 5062.25 46.98
2025-04-08 4982.77 52.33
2025-04-09 5456.90 33.62
2025-04-10 5268.05 40.72
2025-04-11 5363.36 37.56
2025-04-14 5405.97 30.89
2025-04-15 5396.63 30.12
2025-04-16 5275.70 32.64
2025-04-17 5282.70 29.65'''
from io import StringIO
d=pd.read_csv(StringIO(raw),sep=r'\s+',names=['date','SP500','VIX']);d.to_csv(p/'market.csv',index=False)
x=np.log(d[['SP500','VIX']]); r=x.diff(); scale=r[d.date<'2025-04-01'].std(); z=r/scale
# backward quadratic interpolation of log levels, in units of March daily volatility
b=(3*z-z.shift(1))/2;c=(z-z.shift(1))/2
# contrast equity vs volatility; centered source levels both zero
B=b.SP500-b.VIX; C=c.SP500-c.VIX
d['return_pct']=100*np.expm1(r.SP500);d['b']=B;d['c']=C;d['rho']=np.hypot(B,C);d['theta_deg']=np.degrees(np.arctan2(C,B))%360
# jet interaction q=1+ standardized VIX slope E + curvature E^2
# (bE+cE^2)q = bE+(c+b*q1)E^2
d['coupled_c']=C+B*b.VIX;d['coupled_rho']=np.hypot(B,d.coupled_c)
d['next_abs_return']=d.return_pct.abs().shift(-1);d['abs_return']=d.return_pct.abs();d['abs_vix_change']=r.VIX.abs();d['vix_level']=d.VIX
# exact recovery of past standardized difference returns from two jet coefficients
err=max(np.nanmax(abs((B-C)-(z.SP500-z.VIX))),np.nanmax(abs((B-3*C)-(z.SP500-z.VIX).shift(1))))
# 10-day trailing covariance, select rank 1 only if omitted eigenvalue <= 10% trace
ranks=[]; tails=[]
for i in range(len(d)):
 a=z.iloc[max(0,i-9):i+1].dropna()
 if len(a)<10:ranks.append(np.nan);tails.append(np.nan);continue
 e=np.linalg.eigvalsh(a.cov());tail=e[0]/e.sum();tails.append(tail);ranks.append(1 if tail<=.1 else 2)
d['rank']=ranks;d['tail_fraction']=tails
te=d[d.date.ge('2025-04-01')].dropna(subset=['next_abs_return']); scores={k:float(spearmanr(te[k],te.next_abs_return).statistic) for k in ['rho','coupled_rho','abs_return','abs_vix_change','vix_level']}
d.to_csv(p/'results.csv',index=False)
fig,ax=plt.subplots(subplot_kw={'projection':'polar'},figsize=(7,7)); ok=d.rho.notna(); train=ok&d.date.lt('2025-04-01'); test=ok&~train
for mask,label in [(train,'Mart'),(test,'Nisan')]: ax.plot(np.radians(d.loc[mask,'theta_deg']),d.loc[mask,'rho'],'o-',label=label,alpha=.8)
for i in d.index[d.date.isin(['2025-04-03','2025-04-04','2025-04-07','2025-04-09'])]:ax.annotate(d.date[i][5:],(np.radians(d.theta_deg[i]),d.rho[i]),fontsize=9)
ax.set_title('ONL-FM: sıfır izdüşümlü piyasa kaynak farkı');ax.legend(loc='upper right');fig.savefig(p/'radial.png',dpi=160,bbox_inches='tight');plt.close(fig)
summary={'n':len(d),'test_n':len(te),'scale':scale.to_dict(),'scores':scores,'recovery_error':float(err),'rank_counts':d['rank'].value_counts().to_dict(),'march_mean_rho':float(d.loc[train,'rho'].mean()),'april_mean_rho':float(d.loc[test,'rho'].mean())};print(json.dumps(summary,indent=2));print(d.loc[test,['date','return_pct','VIX','rho','theta_deg','rank']].round(3).to_string(index=False));(p/'summary.json').write_text(json.dumps(summary,indent=2))
