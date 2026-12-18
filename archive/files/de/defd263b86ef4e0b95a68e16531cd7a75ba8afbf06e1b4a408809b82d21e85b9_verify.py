from run_r02 import *
# Verify the analytic leakage kernel against explicitly padded archived RHS.
rng=np.random.default_rng(20261209);checks=[]
for p in (0,1,2,3,4):
 S=Extended(p,0,10,True);G=Extended(p+3,0,10,True)
 x=rng.normal(size=(7,8,S.n))+1j*rng.normal(size=(7,8,S.n));x/=u.norm(x)
 for t in (0.,.037,.2):
  xp=pad(x,G.n);v=G.rhs(t,xp);inside=u.norm(v[:,:,:S.n]-S.rhs(t,x));outer=abs(u.norm(v[:,:,S.n:])-leakage(p,t,x));checks.append(dict(p=p,t=t,projected_rhs_error=inside,leak_norm_error=outer));assert max(inside,outer)<1e-11
write('leakage_checks.csv',checks)
print('checks',len(checks),'max',max(max(r['projected_rhs_error'],r['leak_norm_error']) for r in checks))
