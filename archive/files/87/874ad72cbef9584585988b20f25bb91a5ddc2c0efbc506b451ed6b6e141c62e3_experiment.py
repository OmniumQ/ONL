import numpy as np,pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path
p=Path(__file__).parent
x=pd.read_csv(p/'market.csv'); names=x.columns[1:]; rows=[]; pairs=[]
for year,g in x.groupby(x.date.str[:4]):
 r=np.diff(np.log(g.iloc[:,1:].values),axis=0)*100
 # centered jet from three consecutive log prices; backwards differences, h in trading sessions
 b=(3*r[1:]-r[:-1])/2;c=(r[1:]-r[:-1])/2
 for i,(B,C) in enumerate(zip(b,c)):
  J=np.stack([B,C],axis=1); norm=np.linalg.norm(J,axis=1); T=J@J.T; eig=np.linalg.eigvalsh(T); ang=np.degrees(np.arccos(np.clip(T/np.outer(norm,norm),-1,1))); D=np.linalg.norm(J[:,None]-J[None,:],axis=2); K=B[:,None]*B[None,:]; delta=np.linalg.norm(J-np.stack([b[i-1],c[i-1]],axis=1)) if i else np.nan
  rows.append(dict(date=g.date.iloc[i+2],year=year,rho=np.linalg.norm(J),step_distance=delta,angle_stock_bond=ang[0,4],angle_stock_gold=ang[0,1],angle_stock_financial=ang[0,5],distance_stock_bond=D[0,4],coupling_norm=np.linalg.norm(K),rank1_share=eig[-1]/eig.sum(),**{f'{n}_{v}':J[j,k] for j,n in enumerate(names) for k,v in enumerate(['b','c'])}))
  for j in range(len(names)):
   for k in range(j+1,len(names)): pairs.append(dict(date=g.date.iloc[i+2],a=names[j],b=names[k],angle=ang[j,k],distance=D[j,k],coupling=K[j,k]))
f=pd.DataFrame(rows);f.to_csv(p/'results.csv',index=False);pd.DataFrame(pairs).to_csv(p/'pairs.csv',index=False)
print(f[['date','rho','step_distance','angle_stock_bond','angle_stock_gold','distance_stock_bond','coupling_norm','rank1_share']].round(3).to_string(index=False))
fig,axs=plt.subplots(1,3,figsize=(13,4.5),subplot_kw={'projection':'polar'})
for ax,(year,g) in zip(axs,f.groupby('year')):
 row=g.iloc[3];prev=g.iloc[2]
 for n in names:
  v=np.array([row[n+'_b'],row[n+'_c']]);w=np.array([prev[n+'_b'],prev[n+'_c']]);a=np.arctan2(v[1],v[0]);rr=np.linalg.norm(v); line=ax.plot([a],[rr],'o',label=n)[0];ax.plot([np.arctan2(w[1],w[0]),a],[np.linalg.norm(w),rr],color=line.get_color(),alpha=.5)
 ax.set_title(str(year)+' | '+row.date);ax.text(0,0,'Ω₀',ha='center',va='center')
axs[-1].legend(loc='upper left',bbox_to_anchor=(1.05,1));fig.tight_layout();fig.savefig(p/'radial.png',dpi=180,bbox_inches='tight')
