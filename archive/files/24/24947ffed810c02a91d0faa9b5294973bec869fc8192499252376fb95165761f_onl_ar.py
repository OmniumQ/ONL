from fractions import Fraction as F
from dataclasses import dataclass

# A single source label is metadata, not a numerical value or extra geometric point.
@dataclass(frozen=True)
class Source:
    a: F
    b: F
    tau: F
    def __post_init__(self):
        for k in ('a','b','tau'): object.__setattr__(self,k,F(getattr(self,k)))
    def _check(self,o):
        if self.tau!=o.tau: raise ValueError('Explicit condition transition required')
    def __add__(self,o):
        self._check(o); return Source(self.a+o.a,self.b+o.b,self.tau)
    def __sub__(self,o):
        self._check(o); return Source(self.a-o.a,self.b-o.b,self.tau)
    def __mul__(self,o):
        self._check(o); return Source(self.a*o.a+self.tau*self.b*o.b,self.a*o.b+self.b*o.a,self.tau)
    def inverse(self):
        n=self.a*self.a-self.tau*self.b*self.b
        if not n: raise ZeroDivisionError('Nonunit source')
        return Source(self.a/n,-self.b/n,self.tau)
    def __truediv__(self,o): return self*o.inverse()
    def project(self): return self.a
    def is_null(self): return self.a==0 and self.b!=0
    def recondition(self,tau):
        # Preserve coordinates, not necessarily products.
        return Source(self.a,self.b,tau)
    def transport(self,tau,scale):
        tau,scale=F(tau),F(scale)
        if scale==0 or scale*scale*tau!=self.tau: raise ValueError('Not an invertible algebra transport')
        return Source(self.a,self.b*scale,tau)
    def __str__(self): return f'{self.a};{self.b}'

def D(n,internal,tau):
    # Candidate source realization: one source label, condition and supplied coordinates.
    return Source(n,internal,tau)
