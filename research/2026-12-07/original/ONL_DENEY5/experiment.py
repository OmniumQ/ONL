import mpmath as m
import csv,time
from pathlib import Path
p=Path(__file__).parent
m.mp.dps=35
start=time.perf_counter()
K=64
zs=[m.im(m.zetazero(j)) for j in range(1,K+1)]
print('zeros',len(zs),'height',float(zs[-1]),'seconds',time.perf_counter()-start,flush=True)
xs=[1/(t*t+m.mpf('.25')) for t in zs]
L1=1+m.euler/2-m.log(4*m.pi)/2
L2=2*L1-1-2*m.stieltjes(1)-m.euler**2+m.pi**2/8
M2=4*L1-L2
print('moments',m.nstr(L1,18),m.nstr(M2,18),flush=True)
ns=[1,2,5,10,20,30,50]
def ref(rad,N):
    r=m.mpf(rad)
    samples=[]
    for j in range(N):
        z=r*m.exp(2j*m.pi*j/N)
        s=1/(1-z)
        xi=s*(s-1)*m.power(m.pi,-s/2)*m.gamma(s/2)*m.zeta(s)/2
        samples.append(m.log(xi))
    return {n:m.re(n*m.fsum(samples[j]*m.exp(-2j*m.pi*j*n/N) for j in range(N))/(N*r**n)) for n in ns}
m.mp.dps=65
refs=ref('.55',128)
refs2=ref('.50',128)
print('reference max diff',float(max(abs(refs[n]-refs2[n]) for n in ns)),flush=True)
print('reference check',float(refs[1]-L1),float(refs[2]-L2),flush=True)
rows=[]
for n in ns:
    for k in range(1,K+1):
        H=zs[k-1]
        t1=L1-m.fsum(xs[:k]); t2=M2-m.fsum(x*x for x in xs[:k])
        raw=m.fsum(4*m.sin(n*m.atan(1/(2*t)))**2 for t in zs[:k])
        a1=n*n
        a2=-m.mpf(n*n)*(n*n-1)/12
        boundmass=m.sqrt(1+1/H**2)*t1
        v1=raw+a1*t1
        v2=v1+a2*t2
        b1=(0 if n<=1 else m.mpf(n)**4/12/H**2*m.cosh(n/H)*boundmass)
        b2=(0 if n<=2 else m.mpf(n)**6/360/H**4*m.cosh(n/H)*boundmass)
        for method,v,b in [('raw',raw,n*n*m.cosh(n/H)*boundmass),('moment1',v1,b1),('moment2',v2,b2)]:
            err=abs(v-refs[n]); rows.append([n,k,method,float(v),float(err),float(b)])
            if b and err>b+m.mpf('1e-25'): raise Exception((n,k,method,err,b))
with (p/'results.csv').open('w') as f:
    w=csv.writer(f);w.writerow(['n','zeros','method','value','abs_error_vs_independent','analytic_tail_bound']);w.writerows(rows)
with (p/'zeros.csv').open('w') as f:
    w=csv.writer(f);w.writerow(['index','gamma']);w.writerows((i,m.nstr(t,33)) for i,t in enumerate(zs,1))
print('n ref raw64err moment1_64err moment2_64err bound2_64 minK_bound2_1e-4 minK_bound2_1e-6')
for n in ns:
    rr={r[2]:r for r in rows if r[0]==n and r[1]==K}
    mins=[next((r[1] for r in rows if r[0]==n and r[2]=='moment2' and r[5]<=tol),None) for tol in [1e-4,1e-6]]
    print(n,float(refs[n]),rr['raw'][4],rr['moment1'][4],rr['moment2'][4],rr['moment2'][5],*mins,flush=True)
print('rows',len(rows),'elapsed',time.perf_counter()-start,flush=True)
