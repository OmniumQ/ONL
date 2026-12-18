"""Finite R02 source representation. No earthquake forecast or operational alert."""
from pathlib import Path
from datetime import datetime, timezone
import csv, json, numpy as np, swisseph as swe
P=Path(__file__).resolve().parent
D=P/'inputs'
G=6.67430e-11; R=6371000.; AU=149597870700.; DAY=86400.; H=1e-13
IDS={'Güneş':swe.SUN,'Merkür':swe.MERCURY,'Venüs':swe.VENUS,'Mars':swe.MARS,'Jüpiter':swe.JUPITER,'Satürn':swe.SATURN,'Uranüs':swe.URANUS,'Neptün':swe.NEPTUNE,'Ay':swe.MOON}
FLAGS=swe.FLG_MOSEPH|swe.FLG_SPEED|swe.FLG_XYZ|swe.FLG_TRUEPOS|swe.FLG_J2000|swe.FLG_NONUT

def read(name):
 with (D/name).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def save(name,rows):
 with (P/name).open('w',encoding='utf-8',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
masses={r['body']:float(r['mass_kg']) for r in read('P1_constants.csv')}
def data_at(t):
 d=datetime.fromisoformat(t.replace('Z','+00:00')); jd=swe.julday(d.year,d.month,d.day,d.hour+d.minute/60+d.second/3600)
 return {n:(np.array(swe.calc_ut(jd,i,FLAGS)[0][:3])*AU,np.array(swe.calc_ut(jd,i,FLAGS)[0][3:])*AU/DAY) for n,i in IDS.items()}
def models(vec):
 Ts={}; Ds={}; ws={}; Ns={}
 for n,(r,v) in vec.items():
  l=np.linalg.norm(r); q=r/l; k=G*masses[n]/l**3; vr=q@v; dq=(v-vr*q)/l
  Ts[n]=k*(3*np.outer(q,q)-np.eye(3));Ds[n]=k*(3*(np.outer(dq,q)+np.outer(q,dq))-3*vr/l*(3*np.outer(q,q)-np.eye(3)))
  ws[n]=k; Ns[n]=np.outer(q,q)
 T=sum(Ts.values()); Dt=sum(Ds.values()); S=sum(ws.values()); Q=sum(ws[n]*Ns[n] for n in ws)/S
 eig,V=np.linalg.eigh(T/H); plus=(V*np.maximum(eig,0))@V.T; minus=(V*np.maximum(-eig,0))@V.T
 a=(plus+minus)/2; b=(plus-minus)/2
 checks={'trace_scaled':float(np.trace(T/H)), 'symmetry_scaled':float(np.max(np.abs((T-T.T)/H))), 'oonl_trace':float(np.trace(Q)), 'oonl_min_eigen':float(np.linalg.eigvalsh(Q)[0]), 'oonl_reconstruct_max':float(np.max(np.abs(T/H-(S/H)*(3*Q-np.eye(3))))), 'omnl_plus_reconstruct_max':float(np.max(np.abs(a+b-plus))), 'omnl_minus_reconstruct_max':float(np.max(np.abs(a-b-minus))), 'omnl_net_reconstruct_max':float(np.max(np.abs(2*b-T/H)))}
 return Ts,Ds,T,Dt,Q,ws,eig,checks
r=read('P1_geocentric_model.csv');vec={q['body']:(np.array([float(q[k]) for k in ['x_km','y_km','z_km']])*1000,np.array([float(q[k]) for k in ['vx_km_s','vy_km_s','vz_km_s']])*1000) for q in r}
Ts,Ds,T,Dt,Q,ws,eig,checks=models(vec)
rows=[]
for n in vec:
 rows.append({'body':n,'tidal_coefficient_s^-2':ws[n],'frobenius_s^-2':np.linalg.norm(Ts[n]),'axial_surface_acceleration_m_s2':2*ws[n]*R,'oonl_weight':ws[n]/sum(ws.values()),'derivative_frobenius_s^-3':np.linalg.norm(Ds[n])})
save('P1_tidal_tensor_components.csv',rows)
# Event-time astronomical features only; all events are reported secondary samples; no negative/control times.
events=[]
for label,name in [('TR','P3_turkey_samples.csv'),('GLOBAL','P3_global_samples.csv')]:
 for e in read(name):
  vs=data_at(e['origin_utc']); _,_,Te,De,Qe,we,ee,ce=models(vs)
  sun=vs['Güneş'][0];moon=vs['Ay'][0]; ang=np.degrees(np.arccos(np.clip(sun@moon/np.linalg.norm(sun)/np.linalg.norm(moon),-1,1)))
  events.append({'region':label,'origin_utc':e['origin_utc'],'place':e['place'],'magnitude':e['magnitude'],'scale':e.get('scale','unknown'),'depth_km':e['depth_km'],'lat_deg':e.get('lat_deg',''),'lon_deg':e.get('lon_deg',''),'sun_moon_angle_deg':ang,'tidal_frobenius_s^-2':np.linalg.norm(Te),'tidal_rate_frobenius_s^-3':np.linalg.norm(De),'oonl_max_eigen':np.linalg.eigvalsh(Qe)[-1],'local_fault_stress_Pa':'','actual_reservoir_load_Pa':'','earthquake_probability':'','status':'secondary_event_sample_no_controls' if 'Tobelo' not in e['place'] else 'unconfirmed_secondary_event_no_controls'})
save('event_source_features.csv',events)
dams=read('P2_20_dams.csv'); damrows=[]
for d in dams:
 cap=float(d['user_capacity_km3']); damrows.append({'dam':d['dam'],'country':d['country_or_reservoir_region'],'user_capacity_km3':cap,'nominal_mass_kg':cap*1e12,'nominal_weight_N':cap*1e12*9.80665,'actual_volume_km3':d['actual_volume_km3'],'local_load_Pa':'','status':d['verification_status']})
save('P2_nominal_dam_sources.csv',damrows)
# Rotation invariance control: same input after orthogonal change of basis.
O=np.array([[0.,-1,0],[1,0,0],[0,0,1]])
_,_,Tr,Dr,Qr,_,_,_=models({n:(O@r,O@v) for n,(r,v) in vec.items()})
checks['rotation_tensor_scaled_max']=float(np.max(np.abs((Tr-O@T@O.T)/H)))
checks['rotation_Q_max']=float(np.max(np.abs(Qr-O@Q@O.T)))
# derivative check with central difference at reference epoch using ephemeris times ±60 s.
_,_,Tm,_,_,_,_,_=models(data_at('2026-12-12T16:41:00Z'));_,_,Tp,_,_,_,_,_=models(data_at('2026-12-12T16:43:00Z'))
checks['derivative_fd_relative']=float(np.linalg.norm((Tp-Tm)/120-Dt)/np.linalg.norm(Dt))
summary={'epoch_utc':'2026-12-12T16:42:00Z','scale_s^-2':H,'T_s^-2':T.tolist(),'Tdot_s^-3':Dt.tolist(),'onl_dual_a':(T/H).tolist(),'onl_dual_b':(Dt*DAY/H).tolist(),'T_eigen_s^-2':(eig*H).tolist(),'T_frobenius_s^-2':float(np.linalg.norm(T)),'T_max_surface_acceleration_m_s2':float(R*max(abs(eig))*H),'oonl_Q':Q.tolist(),'oonl_Q_eigen':np.linalg.eigvalsh(Q).tolist(),'moon_sun_weight_fraction':(ws['Ay']+ws['Güneş'])/sum(ws.values()),'other_planet_tensor_relative_frobenius':float(np.linalg.norm(sum(Ts[n] for n in Ts if n not in ['Ay','Güneş']))/np.linalg.norm(Ts['Ay']+Ts['Güneş'])),'nominal_dam_capacity_km3':sum(d['user_capacity_km3'] for d in damrows),'TR_dam_capacity_km3':sum(d['user_capacity_km3'] for d in damrows if d['country']=='Türkiye'),'CN_dam_capacity_km3':sum(d['user_capacity_km3'] for d in damrows if d['country']=='Çin'),'dam_count':len(damrows),'events':len(events),'events_with_coordinates':sum(bool(e['lat_deg'] and e['lon_deg']) for e in events),'actual_dam_volume_count':sum(bool(d['actual_volume_km3']) for d in damrows),'checks':checks,'forecast':'NOT_ESTIMATED','operational_alert':'NOT_IMPLEMENTED'}
(P/'summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(summary,ensure_ascii=False,indent=2))
