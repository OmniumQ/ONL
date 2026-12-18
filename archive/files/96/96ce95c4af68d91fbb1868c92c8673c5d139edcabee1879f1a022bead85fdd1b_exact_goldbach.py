import numpy as np, math, time, csv
from pathlib import Path
P=Path(__file__).parent;N=1000000;mod=998244353;root=3
B=np.ones(N+1,bool);B[:2]=False
for i in range(2,math.isqrt(N)+1):
 if B[i]:B[i*i::i]=False
L=1<<(2*len(B)-1).bit_length();nbit=L.bit_length()-1
idx=np.arange(L,dtype=np.int64);rev=np.zeros(L,dtype=np.int64)
for i in range(nbit):rev=(rev<<1)|((idx>>i)&1)
def ntt(x,inverse=False):
 a=x[rev].copy();h=1
 while h<L:
  w=pow(root,(mod-1)//(2*h),mod)
  if inverse:w=pow(w,-1,mod)
  ws=np.ones(1,dtype=np.int64)
  while len(ws)<h:ws=np.concatenate((ws,ws*pow(w,len(ws),mod)%mod))
  b=a.reshape(-1,2*h);u=b[:,:h].copy();v=b[:,h:]*ws%mod
  b[:,:h]=(u+v)%mod;b[:,h:]=(u-v)%mod;h*=2
 return a*pow(L,-1,mod)%mod if inverse else a
start=time.perf_counter();a=np.zeros(L,dtype=np.int64);a[:N+1]=B;v=ntt(a);c=ntt(v*v%mod,True)
fft=np.rint(np.fft.irfft(np.fft.rfft(B,L)**2,L)).astype(np.int64)
assert np.array_equal(c,fft);assert c.max()<=B.sum()
e=np.arange(4,N+1,2);g=(c[e]+B[e//2])//2
assert g.min()>=1
with (P/'exact_goldbach.csv').open('w') as f:
 w=csv.writer(f);w.writerow(['N','NTT_modulus','transform_length','matched_coefficients','even_numbers','zero_pairs','max_pairs','elapsed_seconds']);w.writerow([N,mod,L,L,len(e),int((g==0).sum()),int(g.max()),time.perf_counter()-start])
print('exact coefficients',L,'even',len(e),'min',g.min(),'max',g.max(),'seconds',time.perf_counter()-start)
