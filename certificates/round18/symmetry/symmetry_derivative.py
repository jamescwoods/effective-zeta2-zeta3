"""Exact parity and differentiated Barnes audit, Python 3.10+. --quad needs mpmath.

The line for the exact rows is Re(s)=-1/2 and t=s-6n in the original kernel.
This file certifies no new irrationality exponent or prime window.
"""
from fractions import Fraction as Q
from math import comb, factorial, prod, lcm, gcd, log
from itertools import accumulate, pairwise
import argparse

def harmonic(n, d):
    return list(accumulate((Q(1,j**d) for j in range(1,n+1)),initial=Q()))

def barnes_rows(n):
    N=11*n
    poles=[5*n+1+j for j in range(N+1)]
    residue=[(-1)**j * comb(N,j)*prod(comb((11-v)*n+j,8*n) for v in range(3)) for j in range(N+1)]
    coefficient=sum(residue)
    norm=Q(factorial(11*n),factorial(8*n)**3)
    def value(s):
        t=s-6*n
        num=prod(t+v*n+i for v in range(3) for i in range(1,8*n+1))
        den=prod(t+11*n+i for i in range(1,11*n+2))
        return norm*num/den
    degree=13*n-1
    vals=[value(s)-sum(Q(a,s+j) for a,j in zip(residue,poles)) for s in range(degree+1)]
    P=[]
    while vals:
        P.append(vals[0]); vals=[b-a for a,b in pairwise(vals)]
    H,H2,H3=(harmonic(max(poles)+1,d) for d in range(1,4))
    z2= sum(a*H2[d-1] for a,d in zip(residue,poles)) - sum(c*Q((-1)**j,j+1) for j,c in enumerate(P))
    z3= 2*sum(a*H3[d-1] for a,d in zip(residue,poles))
    z3 += sum(P[j]*Q((-1)**(j-1)*2,j+1)*H[j] for j in range(1,len(P)))
    # Independent interpolation of the derivative using its values at half-integers
    for s in (Q(1,2),Q(3,2)):
        t=s-6*n
        b=[Q(1)]
        for k in range(degree): b.append(b[-1]*(s-k)/(k+1))
        derivative_poly=sum(P[j]*sum(Q((-1)**(a-1),a)*b[j-a] for a in range(1,j+1)) for j in range(1,len(P)))
        divlog=sum(1/(t+v*n+i) for v in range(3) for i in range(1,8*n+1))-sum(1/(t+11*n+i) for i in range(1,11*n+2))
        assert derivative_poly - sum(a/(s+j)**2 for a,j in zip(residue,poles)) == value(s)*divlog
    # From integer-valued divided differences for the simple-pole kernel.
    L=lcm(*range(1,16*n+1))
    assert (z2*L**2).denominator==1 and (z3*L**3).denominator==1
    return coefficient,z2,z3

def quadrature(n,mp):
    A,p2,p3=barnes_rows(n)
    cv=lambda x:mp.mpf(x.numerator)/x.denominator
    target=2*A*mp.zeta(3)-cv(p3)
    sigma=-6*n-mp.mpf(3)/8
    num=[j+v*n for v in range(3) for j in range(1,8*n+1)]
    den=list(range(11*n+1,22*n+2))
    norm=mp.mpf(factorial(11*n))/factorial(8*n)**3
    def integrand(y):
        t=sigma+1j*y
        terms_num=[t+k for k in num]; terms_den=[t+k for k in den]
        derivative=-norm*mp.fprod(terms_num)/mp.fprod(terms_den)*(
             mp.fsum(1/z for z in terms_num)-mp.fsum(1/z for z in terms_den))
        return mp.re(derivative*(mp.pi/mp.sin(mp.pi*t))**2)/mp.pi
    test=mp.quadgl(integrand,[0,.25,.5,1,2,4,8,16,32,64,104,160])
    err=abs(test/target-1)
    assert err<mp.mpf('1e-100')
    return int(-mp.log10(err))

def parity_check():
    # G(t)=(t+2)^5/((t+2)^2-1)^2 has poles -1,-3 and quotient t+2.
    # Its simple residues are both 1; inverse-square coefficients are ±1/4.
    for t in (Q(5,7),Q(4,3),Q(-6,7),Q(7,5)):
        x=t+2
        G=x**5/(x*x-1)**2
        partial=x+1/(t+1)+1/(t+3)+1/(4*(t+1)**2)-1/(4*(t+3)**2)
        assert G==partial and -G==(-x)**5/(x*x-1)**2
    # J(G)=-1/2+2 + 2 ζ(2) - H_2^(2) + H_2^(3)/2 = 2 ζ(2) + 13/16
    assert Q(3,2) - sum(Q(1,k*k) for k in [1,2])+sum(Q(1,2*k**3) for k in [1,2])==Q(13,16)

def run(quad=False):
    parity_check()
    for n in range(1,9):
        A,p2,p3=barnes_rows(n)
        print('derivative',n,'coefficient',2*A,'p3',p3)
    for n in (8,12):
        A,_,p3=barnes_rows(n)
        print('primitive normalization rate sample',n,(log(p3.denominator)-log(gcd(p3.numerator,2*A)))/n)
    if quad:
        import mpmath as mp
        mp.mp.dps=170
        for n in [1,2]: print('derivative quadrature',n,'agreeing relative decimal digits',quadrature(n,mp))

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--quad',action='store_true')
    run(parser.parse_args().quad)
