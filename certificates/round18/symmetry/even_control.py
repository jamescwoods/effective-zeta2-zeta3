"""Positive-degree even-reflection control for zeta(3), with 170-digit quadrature.
Usage: python even_control.py [--quad]. No asymptotic bound is inferred.
"""
from fractions import Fraction as Q
from itertools import accumulate, pairwise
from math import comb, factorial, prod, gcd
import sys

def exact(n):
    d=2*n
    poles=range(n,3*n+1)
    H,H2,H3=(list(accumulate((Q(1,k**m) for k in range(1,7*n+1)),initial=Q())) for m in (1,2,3))
    norm=Q(factorial(2*n)**2,factorial(3*n)**2)
    A=[]; B=[]
    for j in range(2*n+1):
        a=(-1)**(3*n)*comb(5*n+j,3*n)*comb(7*n-j,3*n)*comb(2*n,j)**2
        A.append(a)
        B.append(a*(H[2*n+j]-H[5*n+j]+H[7*n-j]-H[4*n-j]+2*H[j]-2*H[2*n-j]))
    assert A==A[::-1] and B==[-x for x in B[::-1]] and sum(B)==0 and sum(A)!=0
    def quotient(t):
        R=norm*prod(t-4*n+i for i in range(3*n))*prod(t+5*n+1+i for i in range(3*n))/prod(t+k for k in poles)**2
        return R - sum(Q(a,(t+k)**2)+b/(t+k) for k,a,b in zip(poles,A,B))
    vals=[quotient(d+k) for k in range(2*n-1)]
    Qint=Q()
    for i in range(2*n-1):
        Qint+=Q((-1)**i,i+1)*vals[0]
        vals=[b-a for a,b in pairwise(vals)]
    coefficient=2*sum(A)
    p=sum(2*a*H3[d+k-1]+b*H2[d+k-1] for a,b,k in zip(A,B,poles))-Qint
    return coefficient,p

def quadrature(n,mp):
    a,p=exact(n)
    target=a*mp.zeta(3)-mp.mpf(p.numerator)/p.denominator
    norm=mp.mpf(factorial(2*n)**2)/factorial(3*n)**2
    def func(y):
        t=2*n-mp.mpf('0.375')+1j*y
        R=norm*mp.fprod(t-4*n+i for i in range(3*n))*mp.fprod(t+5*n+1+i for i in range(3*n))/mp.fprod(t+k for k in range(n,3*n+1))**2
        return (R*(mp.pi/mp.sin(mp.pi*t))**2).real/mp.pi
    got=mp.quadgl(func,[0,.25,.5,1,2,4,8,16,32,64,104,160])
    err=abs(got/target-1)
    assert err<mp.mpf('1e-100')
    return int(-mp.log10(err))

def zeta3_interval(J):
    # Euler transformation of eta(3), with a positive integral remainder.
    H=Q(); H2=Q(); total=Q()
    for j in range(J):
        H+=Q(1,j+1); H2+=Q(1,(j+1)**2)
        total+=(H*H+H2)/((j+1)*2**(j+2))
    lo=Q(4,3)*total
    return lo,lo+Q(4,3*2**J)

def run(quad=False):
    lo,hi=zeta3_interval(730)
    for n in range(1,33):
        a,p=exact(n)
        v=Q(p.denominator,gcd(p.numerator,a))
        ends=sorted((v*(a*lo-p), v*(a*hi-p)))
        assert ends[0]>1 or ends[1]<-1
    print('Primitive even-family linear forms larger than 1 for all n=1..32 (exact enclosure).')
    for n in range(1,9):
        a,p=exact(n)
        print('even family',n,a,p)
    if quad:
        import mpmath as mp
        mp.mp.dps=170
        for n in (1,2): print('even family',n,'quadrature decimal digits',quadrature(n,mp))
if __name__=='__main__':run('--quad' in sys.argv)
