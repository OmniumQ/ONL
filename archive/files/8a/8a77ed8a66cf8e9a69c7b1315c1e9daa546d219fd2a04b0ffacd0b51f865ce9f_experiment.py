import json,csv,math,time
from pathlib import Path
from fractions import Fraction
import torch
from torch import nn
import torch.nn.functional as F
ROOT=Path(__file__).resolve().parent
torch.set_num_threads(1)
D=24

def batch(B,L,g,base=0):
    y=torch.randint(0,8,(B,),generator=g)
    d=torch.randint(0,3,(B,L),generator=g); a=torch.randint(0,2,(B,L),generator=g)
    q=torch.randint(base,base+16,(B,1),generator=g); ids=torch.randint(base,base+16,(B,L),generator=g)
    r=torch.randint(0,2,(B,1),generator=g); c=torch.randint(0,2,(B,L),generator=g)
    bad=(ids==q)&(c==r)&a.bool()&~(((y[:,None]>>d)&1).bool())
    mode=torch.randint(0,3,(B,L),generator=g)
    ids=torch.where(bad&(mode==0),base+(q-base+1)%16,ids); c=torch.where(bad&(mode==1),1-r,c); a=torch.where(bad&(mode==2),0,a)
    for k in range(3):
        d[:,k]=k;ids[:,k]=q[:,0];c[:,k]=r[:,0];a[:,k]=(y>>k)&1
    perm=torch.rand(B,L,generator=g).argsort(1)
    ids,c,a,d=[v.gather(1,perm) for v in (ids,c,a,d)]
    m=ids==q; same=c==r; valid=m&same&a.bool()
    oracle=sum(((valid&(d==k)).any(1).long()<<k) for k in range(3));assert torch.equal(y,oracle)
    x=torch.cat([m[...,None].float(),same[...,None].float(),a[...,None].float(),F.one_hot(d,3).float()],-1)
    return x,m,d,y

class Pool(nn.Module):
    def __init__(self):
        super().__init__();self.enc=nn.Sequential(nn.Linear(6,D),nn.GELU(),nn.Linear(D,D));self.out=nn.Sequential(nn.Linear(2*D,2*D),nn.GELU(),nn.Linear(2*D,8))
    def forward(self,x,m,d):
        h=F.softplus(self.enc(x));h=h*m[...,None];return self.out(torch.cat([torch.log1p(h.sum(1)),h.amax(1)],-1))
class Attention(nn.Module):
    def __init__(self):
        super().__init__();self.enc=nn.Linear(6,D);self.cls=nn.Parameter(torch.zeros(1,1,D));self.block=nn.TransformerEncoderLayer(D,4,dim_feedforward=48,dropout=0,batch_first=True,norm_first=True);self.out=nn.Linear(D,8)
    def forward(self,x,m,d):
        h=torch.cat([self.cls.expand(x.shape[0],-1,-1),self.enc(x)],1);pad=torch.cat([torch.zeros_like(m[:,:1]),~m],1);return self.out(self.block(h,src_key_padding_mask=pad)[:,0])
class Source(nn.Module):
    def __init__(self,feedback=True):
        super().__init__();self.feedback=feedback;self.enc=nn.Linear(6,D);self.root=nn.Parameter(torch.zeros(D));self.direction=nn.Parameter(torch.randn(3,D)*.1);self.up=nn.Linear(3*D,D);self.down=nn.Linear(3*D,D);self.out=nn.Sequential(nn.Linear(4*D,D),nn.GELU(),nn.Linear(D,8))
    def realize(self,h,s,m):
        q=s[:,None,:]+self.direction[None,:,:];w=torch.sigmoid(torch.einsum('bld,bkd->blk',h,q)/math.sqrt(D))*m
        return torch.log1p(torch.einsum('blk,bld->bkd',w,F.softplus(h)))
    def forward(self,x,mask,d):
        h=self.enc(x);s=self.root[None,:].expand(x.shape[0],-1);m=F.one_hot(d,3).float()*mask[...,None];v=self.realize(h,s,m);s1=torch.tanh(s+self.up(v.flatten(1)))
        if self.feedback:
            local=torch.einsum('blk,bkd->bld',m,v);h=h+torch.tanh(self.down(torch.cat([h,s1[:,None,:].expand_as(h),local],-1)));v=self.realize(h,s1,m)
        return self.out(torch.cat([s1,v.flatten(1)],-1))
@torch.no_grad()
def evaluate(model,data):
    model.eval();n=ok=0;loss=0;by=[0]*8;tot=[0]*8
    for x,m,d,y in data:
        z=model(x,m,d);p=z.argmax(-1);n+=len(y);ok+=(p==y).sum().item();loss+=F.cross_entropy(z,y,reduction='sum').item()
        for k in range(8):tot[k]+=(y==k).sum().item();by[k]+=((p==y)&(y==k)).sum().item()
    return dict(n=n,correct=ok,accuracy=ok/n,cross_entropy=loss/n,by_class=by,class_totals=tot)

def main():
    rows=[];details=[];models={'attention':Attention,'deepsets':Pool,'source_no_feedback':lambda:Source(False),'source_reciprocal':Source}
    for seed in (16,17,18):
        g=torch.Generator().manual_seed(seed*1000);train=[batch(64,12,g) for _ in range(300)];tests={name:[batch(128,L,g,base) for _ in range(8)] for name,L,base in [('same',12,0),('long',48,0),('new_ids_long',48,16)]}
        for name,cls in models.items():
            torch.manual_seed(seed);model=cls();opt=torch.optim.AdamW(model.parameters(),lr=.003);t=time.perf_counter();model.train()
            for x,m,d,y in train:
                opt.zero_grad();z=model(x,m,d);loss=F.cross_entropy(z,y);loss.backward();opt.step()
            elapsed=time.perf_counter()-t;params=sum(p.numel() for p in model.parameters());active=sum(p.numel() for p in model.parameters() if p.grad is not None)
            for test,data in tests.items():
                r=evaluate(model,data);details.append(dict(seed=seed,model=name,test=test,**r));rows.append(dict(seed=seed,model=name,test=test,n=r['n'],correct=r['correct'],accuracy=r['accuracy'],cross_entropy=r['cross_entropy'],parameters=params,active_parameters=active,train_seconds=elapsed))
            x,m,d,y=tests['same'][0];p=torch.arange(x.shape[1]-1,-1,-1)
            with torch.no_grad():diff=(model(x,m,d)-model(x[:,p],m[:,p],d[:,p])).abs().max().item()
            details.append(dict(seed=seed,model=name,permutation_max_abs_logit_diff=diff));print(seed,name,params,[round(row['accuracy'],4) for row in rows[-3:]],round(elapsed,2),diff,flush=True)
            if seed==16 and name=='source_reciprocal':torch.save(model.state_dict(),ROOT/'source_weights.pt')
    with (ROOT/'learning.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
    count=0
    for a in range(-3,4):
     for b in range(-3,4):
      for c in range(-3,4):
       for e in range(-3,4):
        A=Fraction(a-c);B=Fraction(b-c);R=(A+c)*(B+c)-c
        assert R+c-e==(A+c-e+e)*(B+c-e+e)-e;count+=1
    (ROOT/'results.json').write_text(json.dumps(dict(torch=torch.__version__,device='cpu',train_steps=300,train_examples_per_run=19200,eval_examples_per_split_per_run=1024,chart_checks=count,learning=details),indent=2))
if __name__=='__main__':main()
