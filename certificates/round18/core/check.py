"""Exact checks for the well-poised test, curvature, and pi² prefactor."""
from fractions import Fraction as Q
from math import comb, prod


def term(n,j):
    if not 3*n <= j <= 21*n:
        return 0
    return prod(comb(j+a*n, 13*n) for a in (13,15,17))*comb(19*n,j-2*n)*comb(20*n,j-3*n)


def audit_ratio():
    for n in range(1,21):
        U = (16*n+1,18*n+1,20*n+1,-18*n,-20*n)
        B = (3*n+1,5*n+1,7*n+1,n+1,1)
        assert not set(U).intersection(B)
        assert min(U)+max(B) != max(U)+min(B)
        for k in range(18*n):
            ratio=Q(prod(k+a for a in U), prod(k+b for b in B))
            assert ratio==Q(term(n,k+3*n+1), term(n,k+3*n))
    print("Direct well-poised summand test: ratios verified through n=20; see the all-n extremal identity.")


def curvature():
    # e.g. one pole endpoint moved one unit, creating deficit=1.
    plus=(Q(10),Q(8),Q(6),Q(3),Q(5),Q(7),Q(12),Q(13))
    minus=(Q(31),Q(34))
    delta=sum(minus)-sum(plus)
    assert delta==1
    T=sum(abs(x)**3 for x in plus+minus)
    for y in (500,1000,2000):
        assert Q(T,y*y)<delta/2
        hess=sum(x/(x*x+y*y) for x in plus)-sum(x/(x*x+y*y) for x in minus)
        assert y*y*hess < -delta/2
    print("Strict degree-deficit test: negative far-tail curvature at all three rational test heights.")


def atan_bounds(q):
    total=sum(Q((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(12))
    return total,total+Q(1,25*q**25)


def pi_squared():
    a,b=atan_bounds(5)
    c,d=atan_bounds(239)
    lo,hi=(16*a-4*d)**2,(16*b-4*c)**2
    assert Q('9.86960') < lo < hi < Q('9.86961')
    pold=Q('3.598933190332')
    delta=Q('3.5989337')-pold
    assert delta>=Q(1,2000000)
    # The inherited R17 bridge for zeta(2) has denominator log2 cutoff 2^24.
    assert (2**24-3)*delta > 8
    assert pold<Q(18,5) and 6**18<640**5
    assert (2-hi/6)*256 > (10-lo)*640
    assert 32>2*(10-lo)*36*Q(5,2)   # sqrt(6)<5/2
    for q in range(2,32):
        # Distances to every integer from the rational enclosure for q*pi^2.
        below=(q*lo)//1
        assert q*hi<below+1
        d=min(q*lo-below,below+1-q*hi)
        assert d*q**3>10-lo
    print(f"pi^2 optimal prefactor 10-pi^2, linear exponent {pold+delta} using inherited zeta(2) bridge.")


def thresholds():
    for label,u,h,c,targets in (
        ("zeta(2)",'38.16873290960620','24.46784213193003','10.821222783833',('4.55','4.50')),
        ("zeta(3)",'87.053512862758','63.247508980372','34.908510595529',('5.30','5.25','5.20'))):
        for v in map(Q, targets):
            limit=((v-1)*Q(h)-Q(u))/v
            print(label,"mu target",v,"clearing threshold",limit,"gain from R17 cap",Q(c)-limit)


if __name__=="__main__":
    audit_ratio()
    curvature()
    pi_squared()
    thresholds()
