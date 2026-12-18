from fractions import Fraction as Q
from dataclasses import dataclass

@dataclass(frozen=True)
class Source:
    origin: Q
    step: Q
    index: int
    fraction: Q
    direction: int
    def __post_init__(self):
        if self.step <= 0 or not 0 <= self.fraction < 1: raise ValueError('invalid source chart')
        if self.direction not in (-1,0,1): raise ValueError('invalid direction')
    @property
    def u(self): return self.index + self.fraction
    @property
    def value(self): return self.origin + self.step*self.u
    def cycle(self, size):
        if not isinstance(size,int) or size<=0: raise ValueError('invalid cycle')
        q,r=divmod(self.index,size)
        return q,r,(Q(r)+self.fraction)/size # phase in turns
    def advance(self, delta):
        return encode(self.value+Q(delta),self.origin,self.step,self.direction)
    def rechart(self, origin, step):
        return encode(self.value,origin,step,self.direction)

def encode(x, origin=0, step=1, zero_direction=0):
    x,o,h=map(Q,(x,origin,step))
    if h<=0: raise ValueError('nonpositive step')
    u=(x-o)/h; n=u.numerator//u.denominator
    s=(u>0)-(u<0) if u else zero_direction
    return Source(o,h,n,u-n,s)

def combine(a,b,op):
    # dimensionless source displacement coordinates, same chart required
    if (a.origin,a.step)!=(b.origin,b.step): raise ValueError('chart mismatch')
    if op=='+': u=a.u+b.u
    elif op=='-': u=a.u-b.u
    elif op=='*': u=a.u*b.u
    elif op=='/': u=a.u/b.u
    else: raise ValueError(op)
    return encode(a.origin+a.step*u,a.origin,a.step)
