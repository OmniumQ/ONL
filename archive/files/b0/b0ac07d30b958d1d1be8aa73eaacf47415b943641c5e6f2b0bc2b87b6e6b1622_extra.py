import csv,json,math,ast
from pathlib import Path
from collections import defaultdict,Counter
from fractions import Fraction as F
from sympy import factorint
P=Path(__file__).parent;R=json.loads((P/'results.json').read_text()); groups=defaultdict(dict)
with (P/'internal_mapping.csv').open() as f:
 for x in csv.DictReader(f):
  if x['passes']=='1':groups[x['model']][(int(x['a']),tuple(ast.literal_eval(x['internal'])))]=x
with (P/'internal_twin_geometry.csv').open('w') as f:
 w=csv.writer(f);w.writerow(['model','a','b','internal','distance_same_internal','angle_between_deg','phase10_sep_deg','phase60_sep_deg','source_o10_h2_cycle10_sep_deg'])
 for name,G in groups.items():
  ang=[]
  for (a,v),x in G.items():
   if (a+2,v) not in G:continue
   r=float(x['internal_norm']);theta=abs(math.degrees(math.atan2(r,a)-math.atan2(r,a+2)));ang.append(theta);w.writerow([name,a,a+2,str(v),2,theta,72,12,36])
  R['algebra'][name]['twin_geometric_angle_mean']=sum(ang)/len(ang) if ang else None;R['algebra'][name]['twin_geometric_angle_max']=max(ang,default=0)
  counts={}
  for o,h in [(0,1),(1,1),(10,2)]:
   cc=Counter()
   for (a,v),x in G.items():
    u=F(a-o,h);n=u.numerator//u.denominator;t=u-n;phase=((n%10)+t)/10;cc[str(360*phase)]+=1
   counts[f'{o},{h}']=dict(cc)
  R['algebra'][name]['phase_counts10']=counts
  R['algebra'][name]['hidden_distinct']=len(R['algebra'][name]['hidden_projection_values'])
# Base modulus exceptions and twin midpoint patterns, source coordinates exact
R['additional']={'base_factorizations':{str(a):{'dual':dict(factorint(a*a)),'split':dict(factorint(a*a-1)),'complex':dict(factorint(a*a+1))} for a in [2,3,8,10,12,16,20,60,100]},'checks':{'chart_reconstructions':4*9999,'prime_gap_rows':9*1228,'internal_rows':sum(x['tested'] for x in R['algebra'].values())},'twin_geometry_note':'same internal vector and coefficient a+2; distance 2 under normalized Frobenius. Cycle phases depend on chart and m. Not same as intrinsic direction angle.'}
(P/'results.json').write_text(json.dumps(R,indent=2,ensure_ascii=False))
for name,x in R['algebra'].items():print(name, 'hidden distinct',x['hidden_distinct'],'tw angle mean',x['twin_geometric_angle_mean'],'max',x['twin_geometric_angle_max'])
print('direction',R['OONL_direction_examples']);print('counts',R['additional']['checks'])
