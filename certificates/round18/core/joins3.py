"""Rational verification of the improved optimal-multiplier join for zeta(3).
Inputs are the stated Round 17 practical mesh, CF, Gaussian and row bounds.
No external packages or new prime sieve are needed for the join.
"""
from fractions import Fraction as F
from math import prod
from functools import cache

@cache
def small_log(x):
    assert 1<=x<=2
    t=(x-1)/(x+1);v=t;s=F(0)
    for i in range(48):
        s+=2*v/(2*i+1); v*=t*t
    return s,s+2*v/(97*(1-t*t))

def logs(x):
    x=F(x)
    k=x.numerator.bit_length()-x.denominator.bit_length()
    p=F(2)**k
    if x<p: k-=1;p/=2
    u,v=small_log(x/p); a,b=small_log(F(2))
    return u+min(k*a,k*b), v+max(k*a,k*b)

def verify():
    h=F('63.247508980372');u=F('87.053512862758');c=F('34.965')
    kap=6; e=F(1,100); A=8
    a=F(203,250); beta=F(203,1000)
    assert sum(F(1,i**3) for i in range(2,31))+F(1,2*30**2)<beta
    assert 2*F(22,7)*(F(312,100)*100)**2<(F(8,3)**14)
    odds=lambda x:F(prod(x+i for i in (13,15,17))*prod(i-x for i in (21,23)),
                     prod(x+i for i in (0,2,4))*prod(x-i for i in (2,3)))
    assert odds(6)>1>odds(18)
    assert F(4,19)+F(4,20)>F(2,5)
    assert 10*F(22,7)<36
    assert F(2,5)*400000>F(5,2)*logs(400000)[1]
    N=411170
    D=h-c; v=u+c; tau=v/D
    L=(2**24)*logs(2)[0]
    bn=logs(N)[0]; bn_hi=logs(N)[1]
    assert L+logs(kap*e/a)[0]-2*bn_hi>N*D
    logloss=5*v+logs(beta*kap*A/(1-a))[1]-2*bn+tau*(logs(kap*e/a)[1]-2*bn)
    assert logloss>0
    t=tau+logloss/L
    sharp=F(4314314718127,10**12)
    assert t<sharp<t+F(1,10**12)
    assert sharp<F('4.314314719')<F('4.314329691')
    print('zeta3 optimal-prefactor linear exponent upper = 4.314314718127')
    print('buffered = 4.314315; asymptotic measure unchanged')
    print('tail loss in nats below', (logloss*10**6).__ceil__(), '/10^6')
    return sharp

if __name__=='__main__':verify()
