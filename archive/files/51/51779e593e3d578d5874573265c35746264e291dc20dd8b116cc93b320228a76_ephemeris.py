import swisseph as s, numpy as np, csv
from pathlib import Path
p=Path(__file__).parent
AU=149597870.7; G=6.67430e-11; RE=6371000
bodies=[('Güneş',s.SUN,1.989e30,609.1, None,None,None,None),('Merkür',s.MERCURY,3.30e23,1407.6,47.4,7,.034,.206),('Venüs',s.VENUS,4.87e24,-5832.5,35,3.4,177.4,.007),('Dünya',s.EARTH,5.97e24,23.9,29.8,0,23.4,.017),('Mars',s.MARS,6.42e23,24.6,24.1,1.8,25.2,.094),('Jüpiter',s.JUPITER,1.898e27,9.9,13.1,1.3,3.1,.049),('Satürn',s.SATURN,5.68e26,10.7,9.7,2.5,26.7,.052),('Uranüs',s.URANUS,8.68e25,-17.2,6.8,.8,97.8,.047),('Neptün',s.NEPTUNE,1.02e26,16.1,5.4,1.8,28.3,.010),('Ay',s.MOON,7.3e22,655.7,1,5.1,6.7,.055)]
f=s.FLG_MOSEPH|s.FLG_SPEED|s.FLG_XYZ|s.FLG_TRUEPOS|s.FLG_J2000|s.FLG_NONUT
jd=s.julday(2026,12,12,16.7)
vec={name:np.array(s.calc_ut(jd,i,f)[0]) for name,i,*_ in bodies if i!=s.EARTH}; vec['Dünya']=np.zeros(6)
def angle(a,b):return np.degrees(np.arccos(np.clip(np.dot(a,b)/np.linalg.norm(a)/np.linalg.norm(b),-1,1)))
def save(name,header,rows):
 with (p/name).open('w',newline='',encoding='utf-8') as out:w=csv.writer(out);w.writerow(header);w.writerows(rows)
save('P1_constants.csv',['body','mass_kg','rotation_h','mean_orbit_km_s','inclination_deg','obliquity_deg','eccentricity','rotation_angular_rad_s'],[[n,m,t,v,i,o,e,2*np.pi/(t*3600)] for n,_,m,t,v,i,o,e in bodies])
rows=[]
for n,_,m,*_ in bodies:
 if n=='Dünya':continue
 x=vec[n][:3]*AU; v=vec[n][3:]*AU/86400; r=np.linalg.norm(x); speed=np.linalg.norm(v); lon=np.degrees(np.arctan2(x[1],x[0]))%360; lat=np.degrees(np.arcsin(x[2]/r)); tidal=2*G*m*RE/(r*1000)**3
 rows.append([n,'2026-12-12T16:42:00Z',*x,*v,r,speed,lon,lat,angle(x,vec['Güneş'][:3]),G*m/(r*1000)**2,tidal]); print(n,round(r/1e6,4),round(speed,3),round(lon,3),round(angle(x,vec['Güneş'][:3]),3),f'{tidal:.3e}')
save('P1_geocentric_model.csv',['body','epoch_utc_approx','x_km','y_km','z_km','vx_km_s','vy_km_s','vz_km_s','distance_km','speed_km_s','ecliptic_lon_j2000_deg','ecliptic_lat_j2000_deg','sun_elongation_deg','center_acceleration_m_s2','axial_tidal_acceleration_m_s2'],rows)
names=[n for n in vec if n!='Dünya']; save('P1_pair_angles.csv',['body']+names,[[n]+[angle(vec[n][:3],vec[k][:3]) for k in names] for n in names])
save('P1_heliocentric_model.csv',['body','x_km','y_km','z_km','vx_km_s','vy_km_s','vz_km_s','distance_km','speed_km_s'],[[n,*((vec[n]-vec['Güneş'])[:3]*AU),*((vec[n]-vec['Güneş'])[3:]*AU/86400),np.linalg.norm((vec[n]-vec['Güneş'])[:3])*AU,np.linalg.norm((vec[n]-vec['Güneş'])[3:])*AU/86400] for n in vec])
