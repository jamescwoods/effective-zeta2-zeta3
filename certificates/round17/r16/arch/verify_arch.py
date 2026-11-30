"""Outward rational interval checks for both vertical Barnes contours. Standard library only."""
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

FIRST=( [(1,1,a,1) for a in (146,123,100,169)]+[(1,-1,-b,0) for b in (0,23,46)]+[(-1,1,292,2)],
       [(1,123),(-1,146),(-1,100),(-1,54)],
       (177,86013,9067866,303490200), (-356,-355))
HAT=([(1,2,223,2)]+[(1,1,a,1) for a in (54,77,100)]+[(-1,1,b,2) for b in (200,223)]+[(1,-2,-31,-1),(1,-1,0,0)],
     [(1,123),(1,123),(-1,192),(-1,54)],
     (93000,22607832,1186256082,20677318200),(-179,-178))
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
def contour(profile):
    data,pref,poly,initial=profile
    _,sigma,eta=roots(poly,initial)
    # Each row (epsilon,k,c,shift) encodes Gamma(n*(k*tau+c)+shift)^epsilon.
    fre=sum(sign*a*ln(a) for sign,a in pref)+PI*eta;fim=-PI*sigma
    dre=I(0);dim=-PI;sec=I(0);secim=I(0)
    logabsA=sum(sign*ln(a)/2 for sign,a in pref)
    third=I(0);aderiv=I(0);err=sum(Q(1,12*a) for _,a in pref)
    curvature=I(0);pos=[];neg=[]
    for sign,k,c,shift in data:
        x=k*sigma+c;y=k*eta;assert x.lo>10
        sgnx=(pos if sign>0 else neg)
        sgnx.append((x,abs(k)))
        norm=x*x+y*y;lg=ln(norm)/2;arg=atan(y/x)
        dre+=sign*k*lg;dim+=sign*k*arg
        re,im=cprod((x,y),(lg,arg));fre+=sign*re;fim+=sign*im
        sec+=sign*k*k*x/norm;secim-=sign*k*k*y/norm
        # lower Re F'' throughout +/- 1 around the saddle
        ewin=eta+I(-1,1)
        curvature+=sign*k*k*x/(x*x+(k*ewin)*(k*ewin))
        power=sign*(Q(shift)-Q(1,2));logabsA+=power*lg
        third+=abs(k)**3/(x*x);aderiv+=abs(power*k)/x
        err+=Q(1,12)/x.lo
        if shift in (-1,2):err+=1/(x.lo-1)
    assert max(x.hi/k for x,k in pos)<min(x.lo/k for x,k in neg)
    # The total x surplus is a symbolic equality/inequality, not a rounded point test.
    surplus_const=sum(s*c for s,_,c,_ in data)
    assert sum(s*k for s,k,_,_ in data)==0 and surplus_const>=0
    assert err<1 and sqrt(sec*sec+secim*secim).hi < Q(1,4)
    fre.check('-325.4478457713170','-325.4478457713168')
    dre.check('-.00000000000001','.00000000000001');dim.check('-0.01','0.01')
    assert curvature.lo>Q(8,100)
    if profile is FIRST:
        step=2*fim-67*2*PI
        step.check('-1.603','-1.599')
        assert third.hi<Q(12,1000) and aderiv.hi<Q(2,10)
        logabsA.check('-11','-9')
        assert sec.lo>Q(1,10)
    else:assert logabsA.hi < 2
    return (sigma,eta,fre)
def entropy(x,k):
    return x*ln(x)-k*ln(k)-(x-k)*ln(x-k)
def coefficient():
    t=I('178.6680707820211392337');v=2*t-31
    g=entropy(v,192)+entropy(t,54)+entropy(123,t-77)+entropy(123,t-100)
    slope=2*(ln(v)-ln(v-192))+(ln(t)-ln(t-54))
    slope+=ln(200-t)-ln(t-77)+ln(223-t)-ln(t-100)
    upper=g+100*slope.mag()
    upper.check('467.6940803994601','467.6940803994603')
    return upper
def run():
    for name,profile in [('first',FIRST),('Whipple mate',HAT)]:
        s,y,f=contour(profile)
        print(name,'Re saddle, Im saddle, Re F inside mesh 1e-12:',
              [(int(a.lo*10**12//1),int(-((-a.hi*10**12)//1))) for a in (s,y,f)])
    print('coefficient entropy <', '467.6940803994603');coefficient()
    print('For n>=10000, four indices n+{0,2,4,6} contain opposite signs. Both Mellin upper rates certified.')
if __name__=='__main__':run()
