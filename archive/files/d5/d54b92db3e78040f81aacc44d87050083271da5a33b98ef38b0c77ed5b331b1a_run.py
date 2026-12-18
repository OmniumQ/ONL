from pathlib import Path
import numpy as np,pandas as pd, swisseph as s
from itertools import combinations
from scipy.optimize import minimize
from scipy.special import gammaln
P=Path(__file__).parent; D=P.parent
raw=pd.read_csv(P/'input_catalog.csv');raw.time=pd.to_datetime(raw.time);raw['region']=raw.place.str.extract(r'\(([^()]*)\)\s*$')[0].fillna(raw.place)
mass=pd.read_csv(P/'input_constants.csv').set_index('body').mass_kg.to_dict()
ids={'Güneş':s.SUN,'Merkür':s.MERCURY,'Venüs':s.VENUS,'Mars':s.MARS,'Jüpiter':s.JUPITER,'Satürn':s.SATURN,'Uranüs':s.URANUS,'Neptün':s.NEPTUNE,'Ay':s.MOON}
G=6.67430e-11; AU=149597870700.;R=6371000.;H=1e-13; angles=np.arange(0,181,45)
# true equatorial of date, no nutation; mean sidereal time via sidtime0
flags=s.FLG_MOSEPH|s.FLG_SPEED|s.FLG_XYZ|s.FLG_TRUEPOS|s.FLG_EQUATORIAL|s.FLG_NONUT

def kernel(theta,tol):return np.exp(-.5*((theta-angles)/tol)**2).mean()
def astro(t,offset=3):
 u=t-pd.Timedelta(hours=offset); jd=s.julday(u.year,u.month,u.day,u.hour+u.minute/60+u.second/3600)
 vec={n:np.array(s.calc_ut(jd,i,flags)[0])*np.array([AU]*3+[AU/86400]*3) for n,i in ids.items()};vec['Dünya']=np.zeros(6)
 T=np.zeros((3,3));Td=T.copy();Q=T.copy();K=0; dirs={}; bodies=[]
 for n in ids:
  r,v=vec[n][:3],vec[n][3:];l=np.linalg.norm(r);q=r/l;k=G*mass[n]/l**3;vr=q@v;dq=(v-vr*q)/l;A=3*np.outer(q,q)-np.eye(3);T+=k*A;Td+=k*(3*(np.outer(dq,q)+np.outer(q,dq))-3*vr/l*A);Q+=k*np.outer(q,q);K+=k;dirs[n]=q
  bodies.append(dict(time=t,body=n,distance_km=l/1000,speed_km_s=np.linalg.norm(v)/1000,ra_deg=np.degrees(np.arctan2(q[1],q[0]))%360,dec_deg=np.degrees(np.arcsin(q[2])),sun_angle_deg=np.degrees(np.arccos(np.clip(q@ (vec['Güneş'][:3]/np.linalg.norm(vec['Güneş'][:3])),-1,1))),k_s2=k))
 Q/=K; ev,V=np.linalg.eigh(T/H);pos=(V*np.maximum(ev,0))@V.T;neg=(V*np.maximum(-ev,0))@V.T; b=(pos-neg)/2
 hs=[];earth=[];pairs=[]
 for c in vec:
  for i,j in combinations([n for n in vec if n!=c],2):
   a=vec[i][:3]-vec[c][:3];b2=vec[j][:3]-vec[c][:3];ang=np.degrees(np.arccos(np.clip(a@b2/np.linalg.norm(a)/np.linalg.norm(b2),-1,1)));tol=3 if 'Ay' in (i,j,c) else .2;val=kernel(ang,tol);hs.append(val)
   if c=='Dünya':earth.append(val)
   pairs.append(dict(time=t,center=c,body1=i,body2=j,angle_deg=ang,index=val))
 # obliquity mean and mean sidereal angle, consistent with nonut true equator of date
 obl=s.calc_ut(jd,s.ECL_NUT)[0][1]; gst=s.sidtime0(jd,obl,0)*15
 return T,Td,Q,gst,dict(time=t,tidal_max_accel=R*max(abs(ev))*H,tidal_norm=np.linalg.norm(T)/H,tidal_deriv=np.linalg.norm(Td)*86400/H,earth_geometry=np.mean(earth),all_center_geometry=np.mean(hs),moon_sun_angle=bodies[-1]['sun_angle_deg'],omnl_err=np.max(abs(2*b-T/H)),oonl_err=np.max(abs(K/H*(3*Q-np.eye(3))-T/H))),bodies,pairs

def local(T,Td,gst,lat,lon):
 la,th=np.radians([lat,gst+lon]); n=np.array([np.cos(la)*np.cos(th),np.cos(la)*np.sin(th),np.sin(la)]);v=T@n;rad=n@v; tang=np.linalg.norm(v-rad*n);return rad*R,tang*R

regions=['BOLU','KAHRAMANMARAS','MALATYA','BALIKESIR','IZMIR','MUGLA']; now=pd.Timestamp('2026-12-12 20:23');times=pd.date_range(raw.time.min().ceil('h'),raw.time.max().floor('h')-pd.Timedelta(hours=1),freq='h'); future=pd.date_range(now,periods=6,freq='h'); old=pd.Timestamp('2026-12-12 19:42'); outputtimes=[old,now,now+pd.Timedelta(hours=3),now+pd.Timedelta(hours=6)]
summary=[];bodies=[];pairs=[];loc=[];tests=[];preds=[]
for offset in [3,0]:
 cache={t:astro(t,offset if t in times else 3) for t in set(list(times)+list(future)+outputtimes)}
 if offset==3:
  for t in outputtimes:
   T,Td,Q,gst,f,bb,pp=cache[t];summary.append(f);bodies+=bb;pairs+=pp
   for name in regions:
    a=raw[raw.region==name];rad,tang=local(T,Td,gst,a.lat.mean(),a.lon.mean());loc.append(dict(time=t,region=name,lat=a.lat.mean(),lon=a.lon.mean(),radial=rad,tangential=tang))
 for mode,ntrain in [('test',12),('future',21)]:
  hist=raw[(raw.time>=times[0])&(raw.time<times[ntrain-1]+pd.Timedelta(hours=1))]; rows=[]
  for name in regions:
   a=hist[hist.region==name];lat=a.lat.mean();lon=a.lon.mean();base=(len(a)+.5)/(ntrain+1)
   if not len(a):continue
   for t in list(times)+list(future):
    T,Td,Q,gst,f,_,_=cache[t];rad,tang=local(T,Td,gst,lat,lon);cnt=sum((raw.region==name)&(raw.time>=t)&(raw.time<t+pd.Timedelta(hours=1)));rows.append(dict(time=t,region=name,lat=lat,lon=lon,depth=a.depth.median(),mag=a.mag.median(),count=cnt,base=base,radial=rad*1e6,tangential=tang*1e6,**{k:f[k] for k in ['tidal_norm','tidal_deriv','earth_geometry','all_center_geometry']}))
  df=pd.DataFrame(rows);train=df.time.isin(times[:ntrain]).to_numpy();test=df.time.isin(times[ntrain:] if mode=='test' else future).to_numpy();y=df['count'].to_numpy();base=np.log(df.base.to_numpy())
  for model,cols in [('baseline',[]),('R02_local',['radial','tangential','tidal_norm','tidal_deriv']),('R03_multi',['earth_geometry','all_center_geometry']),('combined',['radial','tangential','tidal_norm','tidal_deriv','earth_geometry','all_center_geometry'])]:
   x=df[cols].to_numpy();x=(x-x[train].mean(axis=0))/np.maximum(x[train].std(axis=0),1e-12);xt=x[train];yt=y[train];bt=base[train]
   if cols:
    fit=minimize(lambda b: np.sum(np.exp(bt+xt@b)-yt*(bt+xt@b))+5*np.sum(b*b),np.zeros(len(cols)),jac=lambda b:xt.T@(np.exp(bt+xt@b)-yt)+10*b,method='BFGS');b=fit.x
   else:b=np.zeros(0)
   p=np.exp(np.clip(base+x@b,-50,50));ll=np.sum(y[test]*np.log(p[test])-p[test]-gammaln(y[test]+1)) if mode=='test' else np.nan
   tests.append(dict(offset=offset,mode=mode,model=model,expected=p[test].sum(),actual=y[test].sum() if mode=='test' else np.nan,loglik=ll))
   if mode=='future' and offset==3:
    out=df.loc[test,['time','region','lat','lon','depth','mag']].copy();out['model']=model;out['expected']=p[test];preds.append(out)
for name,rows in [('astro',summary),('bodies',bodies),('angles',pairs),('local',loc),('test',tests)]:pd.DataFrame(rows).to_csv(P/(name+'.csv'),index=False)
pd.concat(preds).to_csv(P/'scenario.csv',index=False)
print(pd.DataFrame(summary).to_string(index=False));print(pd.DataFrame(loc).to_string(index=False));print(pd.DataFrame(tests).to_string(index=False));print(pd.concat(preds).groupby(['model','region']).expected.sum().unstack().to_string())
