from scipy.stats import norm
from scipy.integrate import quad
import json,math
from pathlib import Path
mu=norm.isf(.01)
# y_i | bit=1 ~ N(mu,1); equal prior/symmetric decision, independent samples conditional on fixed syndrome.
# after sample 1 if |y1|<=a measure again; after sample 2 if |y1+y2|<=b measure a third time, sign final sum.
def adaptive(a,b):
    pdf=lambda x: norm.pdf(x-mu)
    r1=norm.cdf(a-mu)-norm.cdf(-a-mu)
    e1=norm.cdf(-a-mu)
    if a==0:return .01,1.
    def rr(y):return pdf(y)*(norm.cdf(b-y-mu)-norm.cdf(-b-y-mu))
    r2=quad(rr,-a,a,epsabs=1e-11)[0]
    def er(y):
        x0=-b-y;x1=b-y
        tail=norm.cdf(x0-mu)
        late=quad(lambda z:pdf(z)*norm.cdf(-mu-y-z),x0,x1,epsabs=1e-11)[0] if b>0 else 0.
        return pdf(y)*(tail+late)
    err=e1+quad(er,-a,a,epsabs=1e-11)[0]
    return err,1+r1+r2
rows=[]
for a,b in [(1.6,0),(1.6,1.6),(2.5,2.5),(3,3),(4,4),(5,5)]:
 q,m=adaptive(a,b);rows.append(dict(a=a,b=b,q=q,mean_reads=m));print(a,b,q,m)
rows.extend([dict(policy='one',q=.01,mean_reads=1),dict(policy='two analog',q=norm.cdf(-mu*2**.5),mean_reads=2),dict(policy='three majority',q=3*.01**2-2*.01**3,mean_reads=3),dict(policy='three analog',q=norm.cdf(-mu*3**.5),mean_reads=3)])
base=Path(__file__).parent; five=json.loads((base/'genel_kod_sonuclari.json').read_text()); f=next(v for v in five if v['t']==1.1 and v['extra_per_data_depolarizing']==.002); seventeen=json.loads((base/'kod17_sinir_sonuclari.json').read_text());s=next(v for v in seventeen if v['t_us']==1.1 and v['gate_per_data']==0);s2=next(v for v in seventeen if v['t_us']==.5 and v['gate_per_data']==.002)
for row in rows:
 q=row['q'];row['five_error_eta99_gate002_t1p1']=1-(.99*(1-q)**4*(1-f['ideal_error'])+.01*(1-f['raw_error'])); row['17_upper_ideal_gate0_t1p1']=1-(1-s['upper_bound_ideal'])*(1-q)**6;row['17_upper_ideal_gate002_t0p5']=1-(1-s2['upper_bound_ideal'])*(1-q)**6
 print(row)
(base/'onl_okuma_sonuclari.json').write_text(json.dumps(rows,indent=2))
