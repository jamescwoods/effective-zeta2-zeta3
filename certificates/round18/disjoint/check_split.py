"""Verify the mirror-split zeta(2) diagnostic. Python 3.10+, mpmath for --quad."""
from fractions import Fraction as Q
from math import prod, factorial, comb, gcd
from argparse import ArgumentParser
from itertools import product


def sets(n, blocks):
    """Pole labels j mean t=-j and t=j-1. Zeros in 0,1,2 outside mirror-block pairs."""
    poles = list(range(n + 1, 4*n + 2))
    starts = (6*n + 1, 8*n + 1)[:blocks]
    zeros = [z for a in starts for z in range(a, a+n)]
    return poles, zeros


def row(poles, zeros):
    # The normalized rational function has value 1 at -1/2.
    ds = [Q(2*j - 1, 2) for j in poles]
    cs = [Q(2*j - 1, 2) for j in zeros]
    harmonic = [Q(0)]
    for j in range(1, max(poles)+1):
        harmonic.append(harmonic[-1] + Q(1, j*j))
    residues = []
    for d in ds:
        numerator = prod(1-d*d/(z*z) for z in cs)
        denominator = prod(1-d*d/(e*e) for e in ds if d != e)
        residues.append((d/2)*numerator/denominator)
    coeff = 2*sum(residues)
    offset = 2*sum(r*harmonic[j-1] for r, j in zip(residues, poles))
    assert coeff > 0
    return coeff,offset


def exact_check():
    for (n, b) in product(range(1,9),range(3)):
        poles, zeros=sets(n,b)
        coeff,offset=row(poles,zeros)
        M=coeff.denominator*offset.denominator//gcd(coeff.denominator,offset.denominator)
        assert (M*coeff).denominator == (M*offset).denominator == 1
        # For the bare pair, sum of residues is a beta integral.
        if b == 0:
            N,m=poles[0],len(poles)-1
            ds=[Q(2*j-1,2) for j in poles]
            factor=prod(d*d for d in ds)/(factorial(m)**2)
            identity=2*factor*Q(1,(2*N+2*m-1)*comb(2*N+2*m-2,2*m))
            assert identity==coeff
        print('row',n,b,'clear',M,'Qint',M*coeff,'Pint',M*offset)


def quadrature():
    import mpmath as mp
    mp.mp.dps=145
    def convert(x):return mp.mpf(x.numerator)/x.denominator
    for (n,b) in product((1,2),range(3)):
        poles, zeros=sets(n,b)
        coeff,offset=row(poles,zeros)
        def factors(t, labels):
            return mp.fprod((t+j)*(t+1-j)/(-(mp.mpf(j)-mp.mpf('0.5'))**2) for j in labels)
        def integrand(y):
            t=mp.mpc(-0.5,y)
            return (mp.pi/mp.sin(mp.pi*t))**2*factors(t,zeros)/factors(t,poles)/(2*mp.pi)
        val=mp.quad(integrand,[-mp.inf,-4,-1,0,1,4,mp.inf])
        basis=convert(coeff)*mp.zeta(2)-convert(offset)
        error=abs(val-basis)/abs(val)
        assert error<mp.mpf('1e-110') and basis/convert(coeff)>1/(200*mp.mpf(max(poles)))
        print('quad',n,b,mp.nstr(val.real,110),'relative_error',mp.nstr(error,4))


if __name__=='__main__':
    parser=ArgumentParser()
    parser.add_argument('--quad',action='store_true')
    args=parser.parse_args()
    exact_check()
    if args.quad:quadrature()
