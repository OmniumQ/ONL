from quantum import *
rows=[]
for d in [3,4,5,6]:
 for p in [0,2]:
  pars=(p,0,10,.12,.2);base=old.System(*pars,af=1.,lam=.35);x=base.init(.05,extended=True);z,_,_=old.solve(base,x,16,.001)
  out={}
  for steps in [16,32,64]:
   s=GD(d,'factor',*pars,af=1.,lam=.35);y,h,m=old.solve(s,x,steps,.001);out[steps]=y
  rows.append(dict(d=d,p=p,dimension=x.size,coupling_effect=norm(out[16]-z),step16_vs32=norm(out[16]-out[32]),step32_vs64=norm(out[32]-out[64]),step16_vs64=norm(out[16]-out[64])))
write('control_results.csv',rows)
print(rows)
