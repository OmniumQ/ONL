import numpy as np
from scipy.optimize import brentq
from itertools import product
from r05_core import bits,lab,maps0
labels=['X','Y','Z']+[a+b for a,b in product('XYZ',repeat=2)]
ops=[[bits('I'*i+a+'I'*(4-i)) for i in range(5)] for a in 'XYZ']
for a,b in product('XYZ',repeat=2):
 g=[]
 for i in range(5):
  s=['I']*5;s[i]=a;s[(i+1)%5]=b;g.append(bits(''.join(s)))
 ops.append(g)
groups={'ONL':[list(range(12))],'OMNL':[[0,1,2,3,7,11],[4,5,6,8,9,10]],'OONL':[[i] for i in range(12)]}
# Same counterpath norm budget for all. These grouping constraints are chosen realizations, not ONL axioms.
def select_c(w,r,kind,budget):
 if kind=='none' or budget==0 or r==0:return np.zeros(12)
 G=groups[kind]; W=np.array([w[g].sum() for g in G]);N=np.array([len(g) for g in G]);
 def c(l):return np.divide(r*W,W+l*N,out=np.zeros_like(W),where=W+l*N>0)
 a=c(0)
 if N@(a*a)>budget:a=c(brentq(lambda l:N@(c(l)**2)-budget,0,max(W)*100+1))
 out=np.zeros(12)
 for g,x in zip(G,a):out[g]=x
 return out

def effective(t,rate,pair,kind,r,budget,extra=0):
 a=.2+.7*np.sin(.7*t+np.arange(3)*2.1)**2;a/=a.sum();v=np.outer(a,np.roll(a,1)).ravel();v/=v.sum();w=np.r_[rate*a,pair*v];c=select_c(w,r,kind,budget);z=w*(.15+.85*(1+c*c-2*r*c));z[:3]+=extra/3;return z,c

def evolve(p,w,dt,native):
 a=maps0[native][0]
 for rate,g in zip(w,ops):
  q=-np.expm1(-2*rate*dt)/2
  if q:
   for e in g:p=(1-q)*p+q*p[a^(lab[e] if native else e)]
 return p
