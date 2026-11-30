"""Exact zero/pole expansion and an independent quadrature of a new Barnes kernel."""
from fractions import Fraction as Q
from functools import cache
from math import factorial, prod, lcm
from itertools import accumulate
from pathlib import Path
from hashlib import sha256

def factors(n):
    roots=[k for x in (0,2,4) for k in range(x*n+1,(x+13)*n+1)]
    poles=[k for b,m in ((2,19),(3,20)) for k in range(b*n,(b+m)*n+1)]
    norm=Q(factorial(19*n)*factorial(20*n),factorial(13*n)**3)
    return roots,poles,norm

def row(n):
    roots,poles,norm=factors(n)
    h2=[*accumulate((Q(1,j*j) for j in range(1,25*n+1)),initial=Q(0))]
    h3=[*accumulate((Q(1,j**3) for j in range(1,25*n+1)),initial=Q(0))]
    a_total=b_total=p_total=Q()
    from collections import Counter
    for j,order in sorted(Counter(poles).items()):
        num=[-j-k for k in roots];den=[k-j for k in poles if k!=j]
        lead=norm*Q(prod(num),prod(den))
        if order==2:
            a=lead;b=lead*(sum(Q(1,v) for v in num)-sum(Q(1,v) for v in den))
        else:a,b=0,lead
        a_total+=a;b_total+=b;p_total+=a*h3[j+2*n]+b*h2[j+2*n]/2
    assert b_total==0 and a_total.denominator==1
    return a_total,p_total

def read_cells(path):
    return [(Q(a),Q(b),int(g),int(t)) for a,b,g,t in 
            (line.split()[:4] for line in Path(path).read_text().splitlines() if line and line[0]!='#')]

def test_rows(cells=None):
    from math import isqrt
    for n in range(1,9):
        q,p=row(n);norm=1
        if cells:
            for ell in range(41,25*n+1):
                if ell**2<=40*n or n%ell==0 or any(ell%k==0 for k in range(2,isqrt(ell)+1)):continue
                x=Q(n,ell);r=x%1
                head,tail=next((h,t) for a,b,h,t in cells if a<r<b)
                norm*=ell**(head if x<1 else tail)
        mult=Q(6*lcm(*range(1,25*n+1))**3,norm)
        assert (mult*q).denominator==(mult*p).denominator==1
        print(n,'Qbits',int(abs(q)).bit_length(),'den(P)bits',p.denominator.bit_length(),'deleted',norm)

def quad(n):
    import mpmath as mp
    mp.mp.dps=240
    roots,poles,norm=factors(n);q,p=row(n)
    def cv(a):return mp.mpf(a.numerator)/a.denominator
    sigma=mp.mpf(10)*n+mp.mpf('0.125')
    def integrand(y):
        z=sigma+1j*y
        num=mp.fprod(z-k for k in roots);den=mp.fprod(z+k for k in poles)
        return (num/den*(mp.pi/mp.sin(mp.pi*z))**2).real
    cuts=[0,.25,.5,1,2,3,5,8,12,18,24,36,56,80,110]
    direct=cv(norm)/(2*mp.pi)*mp.quadgl(integrand,cuts)
    exact=cv(q)*mp.zeta(3)-cv(p)
    assert abs(direct/exact-1)<mp.mpf('1e-100')
    print('independent contour',n,mp.nstr(direct,108),'relative matching decimal digits',int(-mp.log10(abs(direct/exact-1))))
if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser();parser.add_argument('--quad',action='store_true');parser.add_argument('--cells',type=Path)
    args=parser.parse_args()
    test_rows(read_cells(args.cells) if args.cells else None)
    if args.quad:
        for n in (1,2):quad(n)
