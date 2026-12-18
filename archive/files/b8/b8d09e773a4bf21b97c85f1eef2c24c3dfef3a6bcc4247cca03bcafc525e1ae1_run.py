from math import isqrt,gcd,sqrt,atan2,degrees,sin,pi
from fractions import Fraction as F
from itertools import product
from collections import Counter
from functools import lru_cache
from bisect import bisect_left
from pathlib import Path
import csv,json,hashlib
from sympy import isprime
P=Path(__file__).parent
@lru_cache(None)
def prime(x):return bool(isprime(abs(x)))
def posprime(x):return x>=2 and prime(x)
N=10000;ps=[n for n in range(2,N+1) if posprime(n)];pset=set(ps)
charts=[('zero',0,1),('ordinal',1,1),('source_R02_example',10,2),('century',1,100)]
cycles=[2,3,8,10,12,16,20,60,100]
res={'charts':{},'cycles':{},'algebra':{},'root_shifts':{}}
with (P/'scalar_mapping.csv').open('w') as f:
 w=csv.writer(f);w.writerow(['x','prime','even','least_prime_factor','chart','origin','step','u','index','fraction','index_prime','period10','local_index10','phase_turns10','angle_deg10'])
 for label,o,h in charts:
  cnt=Counter();local=set()
  for x in range(2,N+1):
   u=F(x-o,h);n=u.numerator//u.denominator;t=u-n;assert F(o)+h*(n+t)==x
   p=x in pset;ip=posprime(n);cnt['value_prime']+=p;cnt['index_prime']+=ip;cnt['both_prime']+=p and ip;cnt['prime_lost_if_index_used']+=p and not ip;cnt['false_prime_if_index_used']+=ip and not p;cnt['fractional']+=t!=0
   if ip:local.add(n)
   fac=next((k for k in range(2,isqrt(x)+1) if x%k==0),x)
   q,j=divmod(n,10);phase=(F(j)+t)/10;assert 10*(q+phase)==u
   w.writerow([x,int(p),int(x%2==0),fac,label,o,h,str(u),n,str(t),int(ip),q,j,str(phase),float(360*phase)])
  cnt['distinct_prime_indices']=len(local);cnt['distinct_index_twins']=sum(n+2 in local for n in local);res['charts'][label]=dict(cnt)
pairs=list(zip(ps,ps[1:]));twins=[(p,q) for p,q in pairs if q-p==2]
mg=max(q-p for p,q in pairs)
res['standard']={'primes':len(ps),'composites':N-1-len(ps),'even_primes':1,'twins':len(twins),'mean_gap':sum(q-p for p,q in pairs)/len(pairs),'max_gap':mg,'max_gap_pairs':[(p,q) for p,q in pairs if q-p==mg]}
with (P/'prime_gaps.csv').open('w') as f:
 w=csv.writer(f);w.writerow(['p','next_p','gap','cycle','phase_p_deg','phase_next_deg','shortest_arc_deg','unwrapped_deg','chord_unit_radius','twin'])
 for m in cycles:
  C=Counter(p%m for p in ps);ds=[]
  for p,q in pairs:
   delta=(q-p)%m;arc=min(delta,m-delta)*360/m;ds.append(arc);w.writerow([p,q,q-p,m,p%m*360/m,q%m*360/m,arc,(q-p)*360/m,2*sin(pi*arc/360),int(q-p==2)])
  res['cycles'][str(m)]={'prime_residues':dict(sorted(C.items())),'coprime_primes':sum(gcd(p,m)==1 for p in ps),'exceptions':[p for p in ps if gcd(p,m)!=1],'twin_shortest_deg':min(2%m,(-2)%m)*360/m,'mean_shortest_deg':sum(ds)/len(ds),'same_phase_consecutive':sum(a==0 for a in ds),'twin_midpoint_residues':dict(Counter((p+1)%m for p,q in twins))}
@lru_cache(None)
def pp(a):
 if a<2:return 0
 for p in range(2,isqrt(a)+1):
  if a%p==0:
   while a%p==0:a//=p
   return p if a==1 else 0
 return a
def dual_ir(a,v):
 b=v[0];p=pp(a);return abs(b)==1 if a==0 else bool(p and (a==p or b%p))
def split_pr(a,v):
 b=v[0];u,t=a+b,a-b
 return (u==0 and abs(t)==2) or (t==0 and abs(u)==2) or (abs(u)==1 and prime(t) and t%2!=0) or (abs(t)==1 and prime(u) and u%2!=0)
def rootc_det(a,v):
 b,c,d=v;A=a+50*b;B=a+50*c;C=a-50*(b+c);x=22*d;y=15*c;z=22*b
 return A*B*C+2*x*y*z-A*z*z-B*y*y-C*x*x
def rootc_r(v):
 b,c,d=v;return sqrt(((50*b)**2+(50*c)**2+(50*(b+c))**2+2*((22*d)**2+(15*c)**2+(22*b)**2))/3)
def herm_det(a,v):return a*a-sum(x*x for x in v)
def real_det(a,v):b,c,d=v;return a*a-b*b-c*c+d*d
def near(a):
 j=bisect_left(ps,a);return min(ps[max(0,j-1):j+1],key=lambda p:(abs(p-a),p))
models=[('standard',0,0,lambda a,v:posprime(a),'prime',lambda a,v:a,lambda v:0),('ONL',1,3,dual_ir,'irreducible',lambda a,v:a*a,lambda v:abs(v[0])/sqrt(2)),('OMNL',1,3,split_pr,'prime_element',lambda a,v:a*a-v[0]**2,lambda v:abs(v[0])),('OONL',3,3,lambda a,v:prime(herm_det(a,v)),'rational_prime_det',herm_det,lambda v:sqrt(sum(x*x for x in v))),('ROOT-A',0,0,lambda a,v:posprime(a),'integer_slice_prime',lambda a,v:a,lambda v:0),('ROOT-B',1,3,dual_ir,'irreducible',lambda a,v:a*a,lambda v:abs(v[0])/sqrt(2)),('ROOT-C',3,2,lambda a,v:prime(rootc_det(a,v)),'prime_det_M3Z',rootc_det,rootc_r),('ROOT-D',3,3,lambda a,v:prime(herm_det(a,v)),'rational_prime_det',herm_det,lambda v:sqrt(sum(x*x for x in v))),('OONL_R01_real_control',3,3,lambda a,v:prime(real_det(a,v)),'prime_det_real_order',real_det,lambda v:sqrt(sum(x*x for x in v)))]
with (P/'internal_mapping.csv').open('w') as f:
 w=csv.writer(f);w.writerow(['model','a','internal','criterion','passes','scalar_prime','det','nearest_standard_prime','scalar_distance','internal_norm','distance_nearest_prime','angle_to_scalar_axis_deg','cycle10_phase_deg'])
 for name,d,k,fn,kind,det,rnorm in models:
  V=list(product(range(-k,k+1),repeat=d));allx=[(a,v) for a in range(2,101) for v in V];selected={(a,v) for a,v in allx if fn(a,v)};proj={a for a,v in selected};hidden={(a,v) for a,v in selected if not posprime(a)};ts={(a,v) for a,v in selected if (a+2,v) in selected};vals=[];angs=[];dist=[];examples=[]
  for a,v in allx:
   r=rnorm(v);p=near(a);angle=degrees(atan2(r,a));distance=sqrt((a-p)**2+r*r);ok=(a,v) in selected
   w.writerow([name,a,str(v),kind,int(ok),int(posprime(a)),det(a,v),p,abs(a-p),r,distance,angle,(a%10)*36])
   if ok:
    vals.append(abs(a-p));angs.append(angle);dist.append(distance)
    if (a,v) in hidden and len(examples)<5:examples.append([a,v,det(a,v),p,distance,angle])
  gold={n:sum((n-a,tuple(-x for x in v)) in selected and (a,v)<=(n-a,tuple(-x for x in v)) for a,v in selected) for n in range(4,201,2)}
  out={'criterion':kind,'tested':len(allx),'selected':len(selected),'not_selected':len(allx)-len(selected),'hidden_composite_projection':len(hidden),'distinct_projections':len(proj),'hidden_projection_values':sorted(proj-set(ps)),'missed_classical_primes':sorted(set(p for p in ps if p<=100)-proj),'twins_same_internal':len(ts),'even_scalar_selected':sum(a%2==0 for a,v in selected),'det_abs2':sum(abs(det(a,v))==2 for a,v in selected),'distance_scalar_mean':sum(vals)/len(vals) if vals else None,'distance_full_mean':sum(dist)/len(dist) if dist else None,'angle_mean':sum(angs)/len(angs) if angs else None,'angle_max':max(angs,default=0),'examples_hidden':examples,'twin_examples':sorted(ts)[:6],'gold_covered':sum(v>0 for v in gold.values()),'gold_pairs':sum(gold.values()),'center_selected':[(a,v,det(a,v)) for a in (0,1) for v in V if fn(a,v)],'det_gaussian_prime_subset':sum(abs(det(a,v))%4==3 and prime(det(a,v)) for a,v in selected) if name in ('OONL','ROOT-D') else None}
  if name in ('ONL','ROOT-B'):out['prime_elements_center']=[(0,(-1,)),(0,(1,))];out['prime_elements_positive_slice']=0
  res['algebra'][name]=out
for chi in [-2,-1,0,1,2]:
 S={a for a in range(2,N+1) if posprime(a+chi)};res['root_shifts'][str(chi)]={'count':len(S),'hidden_labels':len(S-pset),'twin_pairs':sum(a+2 in S for a in S),'example_hidden':sorted(S-pset)[:10]}
res['OONL_direction_examples']=[{'a':a,'target_det':p,'r_squared':a*a-p,'radius':sqrt(a*a-p),'angle_deg':degrees(atan2(sqrt(a*a-p),a))} for a,p in [(4,2),(4,7),(6,5),(9,17),(11,3)]]
res['assumptions']={'scalar_range':[2,10000],'algebra_range':[2,100],'internal_coefficients':[-3,3],'root_C_internal':[-2,2],'metric':'normalized Frobenius; angle to scalar axis; cyclic phase independent','root_C':'q=0; v=100*(b,c,d) in archived tri(v,q), integer symmetric slice of M3(Z)','OONL':'Hermitian integer Pauli slice in Gaussian integer coefficient order; rational prime determinant mod4=3 sufficient irreducibility; continuous state determinant criterion only.'}
res['sources_sha256']={n:hashlib.sha256((P.parent/n).read_bytes()).hexdigest() for n in ['ONL_SIM_DINAMIK_R01.zip','ONL_ROOT_ABCD_R03.zip','OONL_SUREKLI_R03.zip','onl_taban_asal_r01.py'] if (P.parent/n).exists()}
(P/'results.json').write_text(json.dumps(res,indent=2,ensure_ascii=False))
print('STANDARD',res['standard']);print('CHARTS',res['charts']);print('CYCLES',res['cycles']);print('ROOT',res['root_shifts'])
for n,x in res['algebra'].items(): print(n,{k:v for k,v in x.items() if k not in ['center_selected','hidden_projection_values','missed_classical_primes','examples_hidden','twin_examples']});print('  examples',x['examples_hidden'][:2],x['twin_examples'][:2], 'center',len(x['center_selected']))
