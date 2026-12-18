from pathlib import Path
import csv,json, math
import numpy as np,pandas as pd,swisseph as swe
from scipy.optimize import minimize
from scipy.stats import poisson
from scipy.special import gammaln
from itertools import combinations
P=Path(__file__).resolve().parent
D=P.parent
raw=pd.read_csv(P/'input_catalog.txt',sep='\t',encoding='cp1254',usecols=[0,1,2,3,4,5]);raw.columns=['time','lat','lon','depth','mag','place'];raw['time']=pd.to_datetime(raw.time,format='%Y.%m.%d %H:%M:%S');raw['place']=raw.place.str.strip();raw=raw.sort_values('time').reset_index(drop=True)
masses={r['body']:float(r['mass_kg']) for r in csv.DictReader(open(P/'input_constants.csv',encoding='utf-8-sig'))}
ids={'Güneş':swe.SUN,'Merkür':swe.MERCURY,'Venüs':swe.VENUS,'Mars':swe.MARS,'Jüpiter':swe.JUPITER,'Satürn':swe.SATURN,'Uranüs':swe.URANUS,'Neptün':swe.NEPTUNE,'Ay':swe.MOON}
flags=swe.FLG_MOSEPH|swe.FLG_SPEED|swe.FLG_XYZ|swe.FLG_TRUEPOS|swe.FLG_J2000|swe.FLG_NONUT
G=6.67430e-11;AU=149597870700.;R=6371000.;H=1e-13
angles=np.arange(0,181,45)
def features(t,offset=3):
 u=t-pd.Timedelta(hours=offset); jd=swe.julday(u.year,u.month,u.day,u.hour+u.minute/60+u.second/3600)
 vec={n:np.array(swe.calc_ut(jd,i,flags)[0])*np.array([AU]*3+[AU/86400]*3) for n,i in ids.items()}
 T=np.zeros((3,3)); Td=T.copy(); Q=T.copy(); S=0; dirs={}
 for n,x in vec.items():
  r,v=x[:3],x[3:];l=np.linalg.norm(r);q=r/l;k=G*masses[n]/l**3;vr=q@v;dq=(v-vr*q)/l;A=3*np.outer(q,q)-np.eye(3);T+=k*A;Td+=k*(3*(np.outer(dq,q)+np.outer(q,dq))-3*vr/l*A);Q+=k*np.outer(q,q);S+=k;dirs[n]=q
 Q/=S;e,V=np.linalg.eigh(T/H);pos=(V*np.maximum(e,0))@V.T;neg=(V*np.maximum(-e,0))@V.T;a=(pos+neg)/2;b=(pos-neg)/2
 hs=[]
 for i,j in combinations(dirs,2):
  angle=np.degrees(np.arccos(np.clip(dirs[i]@dirs[j],-1,1)));tol=3 if 'Ay' in (i,j) else .2;hs.extend(np.exp(-.5*((angle-angles)/tol)**2))
 return dict(tidal_norm_scaled=np.linalg.norm(T)/H,tidal_derivative_scaled_day=np.linalg.norm(Td)*86400/H,tidal_max_accel=R*max(abs(e))*H,geometry_index=np.mean(hs),oonl_max_eigen=np.linalg.eigvalsh(Q)[-1],omnl_reconstruction_error=np.max(abs(2*b-T/H)),oonl_reconstruction_error=np.max(abs((S/H)*(3*Q-np.eye(3))-T/H)))
# Source time zone unspecified; nominal local time, sensitivity UTC. Complete clock-hour intervals only.
start=raw.time.min().ceil('h');end=raw.time.max().floor('h');times=pd.date_range(start,end-pd.Timedelta(hours=1),freq='h');future=pd.date_range('2026-12-12 20:00',periods=6,freq='h')
print('raw',len(raw),'start',start,'end',end,'n hours',len(times),'mag',raw.mag.describe().to_dict(),'depth',raw.depth.describe().to_dict(),'zeros',sum(raw.depth==0))
raw['region']=raw.place.str.extract(r'\(([^()]*)\)\s*$')[0].fillna(raw.place)
print(raw.region.value_counts().to_string());print('M>=2',sum(raw.mag>=2),'M>=2.5',sum(raw.mag>=2.5));print('quantiles',raw[['mag','depth']].quantile([.1,.5,.9]))
raw.join(pd.DataFrame([features(t) for t in raw.time])).to_csv(P/'event_features.csv',index=False)
res=[]; allpred=[]
for offset in [3,0]:
 frame=pd.DataFrame([features(t,offset) for t in list(times)+list(future)]);frame['time']=list(times)+list(future);frame['count']=[sum((raw.time>=t)&(raw.time<t+pd.Timedelta(hours=1))) for t in times]+[np.nan]*len(future)
 N=len(times);ntrain=12;y=frame['count'].to_numpy()[:N];print('counts',y,'training',sum(y[:ntrain]),'test',sum(y[ntrain:]))
 for name,cols in [('B0',[]),('R02',['tidal_norm_scaled','tidal_derivative_scaled_day']),('R03',['geometry_index']),('R02+R03',['tidal_norm_scaled','tidal_derivative_scaled_day','geometry_index'])]:
  def fit(k):
   x=frame[cols].to_numpy();mu=x[:k].mean(axis=0);sd=np.maximum(x[:k].std(axis=0),1e-12);x=(x-mu)/sd;x=np.column_stack([np.ones(len(x)),x]);yt=y[:k];xt=x[:k]
   def obj(b):
    z=xt@b;return np.sum(np.exp(z)-yt*z)+5*np.sum(b[1:]**2)
   def jac(b):return xt.T@(np.exp(xt@b)-yt)+np.r_[0,10*b[1:]]
   b=minimize(obj,np.r_[np.log(yt.mean()),np.zeros(len(cols))],jac=jac,method='BFGS').x
   return np.exp(np.clip(x@b,-50,50)),b
  pred,b=fit(ntrain);p=pred[ntrain:N];actual=y[ntrain:];ll=np.sum(actual*np.log(p)-p-gammaln(actual+1));final,bb=fit(N);total=final[N:].sum();r=dict(offset_hours=offset,model=name,train_hours=ntrain,test_hours=N-ntrain,actual_test=int(actual.sum()),predicted_test=float(p.sum()),test_mae=float(np.mean(abs(p-actual))),test_loglik=float(ll),future_6h_mean=float(total),future_6h_poisson_p025=float(poisson.ppf(.025,total)),future_6h_poisson_p975=float(poisson.ppf(.975,total)),coefficients=b.tolist(),refit_coefficients=bb.tolist());res.append(r);print(r)
  for j,t in enumerate(frame.time):allpred.append(dict(offset_hours=offset,model=name,time=t,period='train' if j<ntrain else 'test' if j<N else 'future_demo',observed=frame['count'].iloc[j],holdout_prediction=pred[j] if j<N else np.nan,refit_future_prediction=final[j] if j>=N else np.nan))
 frame.to_csv(P/f'hour_features_offset{offset}.csv',index=False)
pd.DataFrame(res).to_csv(P/'model_scores.csv',index=False);pd.DataFrame(allpred).to_csv(P/'predictions.csv',index=False)
raw.groupby('region').agg(n=('mag','size'),lat=('lat','mean'),lon=('lon','mean'),depth_median=('depth','median'),mag_median=('mag','median'),mag_max=('mag','max')).to_csv(P/'observed_regions.csv')
