import numpy as np,pandas as pd
from pathlib import Path
p=Path(__file__).parent
x=pd.read_csv(p/'market.csv'); x['WTI']=[106.35,103.23,102.66,100.95,101.19,95.52,91.49,97.39,97.50,46.78,45.90,41.14,31.05,34.47,33.13,31.56,31.72,28.96,79.62,80.39,77.45,76.56,75.60,76.55,74.68,71.18,67.38];x.to_csv(p/'market_with_oil.csv',index=False)
rows=[]
for yr,g in x.groupby(x.date.str[:4]):
 r=np.diff(np.log(g.iloc[:,1:].values),axis=0)*100;b=(3*r[1:]-r[:-1])/2;c=(r[1:]-r[:-1])/2
 for k,(B,C) in enumerate(zip(b,c)):
  J=np.column_stack([B,C]); n=np.linalg.norm(J,axis=1); G=J@J.T; A=np.degrees(np.arccos(np.clip(G/np.outer(n,n),-1,1))); D=np.linalg.norm(J[:,None]-J[None,:],axis=2); eig=np.linalg.eigvalsh(G); # QD signed duplicated scenario operators, not actual quantum hardware
  a=B[0];den=B[-1]; q=a/den if den else np.nan
  # MT coordinate representation of positive gross returns with chi=1, transported product
  aa=np.exp(r[k,0]/100)-1;bb=np.exp(r[k+1,0]/100)-1;mt=(aa+1)*(bb+1)-1
  rows.append(dict(date=g.date.iloc[k+2],rho=np.linalg.norm(J),oil_stock_angle=A[0,-1],oil_stock_distance=D[0,-1],rank1_share=eig[-1]/eig.sum(),qd= q,mt_two_day_spy=mt))
f=pd.DataFrame(rows);f.to_csv(p/'extended_results.csv',index=False);print(f.round(4).to_string(index=False));
res=pd.DataFrame([['2008','2008-09-10','2008-09-17',9020,46998],['2020','2020-03-04','2020-03-18',1698855,1895588],['2023','2023-03-08','2023-03-15',2999720,3251482]],columns=['year','before','after','reserve_before_musd','reserve_after_musd']);res['change_musd']=res.reserve_after_musd-res.reserve_before_musd;res['pct_change']=100*res.change_musd/res.reserve_before_musd;res.to_csv(p/'reserves.csv',index=False);print(res.to_string(index=False))
