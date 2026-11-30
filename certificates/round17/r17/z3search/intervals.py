"""Outward rational interval checks for the vertical Barnes contour. Standard library only."""
from fractions import Fraction as Q
from functools import lru_cache
from math import isqrt

GRID=10**32
def low(v): return Q((Q(v)*GRID).__floor__(), GRID)
def high(v): return Q((Q(v)*GRID).__ceil__(), GRID)
class I:
    def __init__(self,a,b=None):
        self.lo, self.hi=low(a),high(a if b is None else b)
        assert self.lo<=self.hi
    def __add__(self,o):
        o=box(o); return I(self.lo+o.lo,self.hi+o.hi)
    __radd__=__add__
    def __neg__(self): return I(-self.hi,-self.lo)
    def __sub__(self,o): return self+-box(o)
    def __rsub__(self,o): return box(o)+(-self)
    def __mul__(self,o):
        o=box(o); vs=[a*b for a in (self.lo,self.hi) for b in (o.lo,o.hi)]
        return I(min(vs),max(vs))
    __rmul__=__mul__
    def __truediv__(self,o):
        o=box(o); assert o.lo>0 or o.hi<0
        return self*I(1/o.hi,1/o.lo)
    def __rtruediv__(self,o): return box(o)/self
    def check(self,a,b): assert Q(a)<self.lo<=self.hi<Q(b),(self.lo,self.hi,a,b)
    def mag(self): return max(abs(self.lo),abs(self.hi))
def box(x):return x if isinstance(x,I) else I(x)
def sqrt(x):
    x=box(x); assert x.lo>=0
    def f(v):return Q(isqrt(int(v*GRID**2)),GRID)
    return I(f(x.lo),f(x.hi)+Q(1,GRID))
@lru_cache(None)
def logpt(v):
    d=v.numerator.bit_length()-v.denominator.bit_length()
    u=v/(Q(2)**d)
    if u<1:u*=2;d-=1
    assert 1<=u<=2
    def atanh(u):
        z=box((u-1)/(u+1)); zz=z*z; s=I(0); term=z
        for j in range(44):
            s+=2*term/(2*j+1);term*=zz
        rem=2*term/(89*(1-zz))
        return s+I(0,rem.hi)
    return d*atanh(Q(2))+atanh(u)
def ln(x):
    x=box(x);return I(logpt(x.lo).lo,logpt(x.hi).hi)
def atan_small(x):
    x=box(x); assert 0<=x.lo<=x.hi<=Q(1,2)
    term=x;step=-(x*x);s=I(0)
    for j in range(55):
        s+=term/(2*j+1);term*=step
    err=(term/111).mag()
    return s+I(-err,err)
PI=16*atan_small(Q(1,5))-4*atan_small(Q(1,239))
def atanpt(t):
    if t<0:return -atanpt(-t)
    if t>1:return PI/2-atanpt(1/t)
    # half angle maps [0,1] inside [0,1/2]
    return 2*atan_small(t/(1+sqrt(1+t*t)))
def atan(x):
    x=box(x);return I(atanpt(x.lo).lo,atanpt(x.hi).hi)
def cprod(x,y):return x[0]*y[0]-x[1]*y[1],x[0]*y[1]+x[1]*y[0]

def roots(co,lr):
    a,b,c,d=co
    p=lambda t:((a*t+b)*t+c)*t+d
    l,r=map(Q,lr);assert p(l)<0<p(r)
    for _ in range(110):
        x=(l+r)/2
        if p(x)<0:l=x
        else:r=x
    real=I(l,r);sigma=(-Q(b,a)-real)/2
    eta=sqrt(-Q(d,a)/real-sigma*sigma)
    return real,sigma,eta
