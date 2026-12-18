from pathlib import Path
import itertools,json,csv,time
import numpy as np,torch
from torch import nn
import torch.nn.functional as F
P=Path(__file__).resolve().parent;torch.set_num_threads(1);M=17
seqs=[]
for x,a,b in itertools.product(range(M),repeat=3):
 for fam in range(5):
  s=[x]
  for t in range(8):
   y=[s[-1]+a,a*s[-1]+b,s[-1]+a+b*t,s[-1]+(a if t%2==0 else b),a*s[-1]+b*(s[-2] if t else x)][fam];s.append(y%M)
  seqs.append(s)
L=np.unique(np.array(seqs,dtype=np.int16),axis=0)
class Net(nn.Module):
 def __init__(self):super().__init__();self.net=nn.Sequential(nn.Linear(9*M,96),nn.GELU(),nn.Linear(96,96),nn.GELU(),nn.Linear(96,M))
 def forward(self,z):return self.net(F.one_hot(z,M).float().flatten(1))
def data(g,lib,n,kind):
 s=torch.from_numpy(lib[g.integers(len(lib),size=n),:5].astype(np.int64));lo,hi={'train':(0,4),'same':(0,4),'new':(4,M),'mixed':(0,M)}[kind];c=torch.from_numpy(g.integers(lo,hi,size=(n,5)));return s,(s-c)%M,c
def inp(s,x,c,mode):return torch.cat([x[:,:4] if mode=='raw' else s[:,:4],c if mode=='raw' else torch.zeros_like(c)],1)
rows=[]
for seed in (16,17,18):
 g=np.random.default_rng(seed);p=g.permutation(len(L));trainlib=L[p[:int(len(L)*.8)]];testlib=L[p[int(len(L)*.8):]];train=data(g,trainlib,12000,'train');test={k:data(g,testlib,2400,k) for k in ['same','new','mixed']}
 for mode in ('raw','source'):
  torch.manual_seed(seed);net=Net();opt=torch.optim.AdamW(net.parameters(),lr=.003);start=time.perf_counter();s,x,c=train
  for epoch in range(8):
   for ids in torch.randperm(len(s)).split(128):
    opt.zero_grad();z=net(inp(s[ids],x[ids],c[ids],mode));y=(x if mode=='raw' else s)[ids,4];loss=F.cross_entropy(z,y);loss.backward();opt.step()
  elapsed=time.perf_counter()-start
  with torch.no_grad():
   for k,(s,x,c) in test.items():
    pred=net(inp(s,x,c,mode)).argmax(1);pred=pred if mode=='raw' else (pred-c[:,4])%M
    rows.append(dict(seed=seed,model=mode,test=k,n=len(s),correct=int((pred==x[:,4]).sum()),accuracy=float((pred==x[:,4]).float().mean()),parameters=sum(p.numel() for p in net.parameters()),seconds=elapsed,train_sequences=len(trainlib),heldout_sequences=len(testlib)))
  print(seed,mode,[(r['test'],round(r['accuracy'],4)) for r in rows[-3:]],round(elapsed,2),flush=True)
with (P/'learning.csv').open('w') as f:w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
for mode in ('raw','source'):
 print(mode,{k:float(np.mean([r['accuracy'] for r in rows if r['model']==mode and r['test']==k])) for k in ['same','new','mixed']})
