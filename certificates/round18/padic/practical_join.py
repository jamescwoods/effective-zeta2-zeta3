"""Directed determinant join for the banked practical zeta(2) divisibility and rank inputs."""
from fractions import Fraction as Q
from math import isqrt, prod
from coefficient_bound import small_log_upper, log_upper

def log_unit(x):
    assert 1<=x<=2
    z=(x-1)/(x+1)
    lo=2*sum(z**(2*j+1)/(2*j+1) for j in range(32))
    return lo,small_log_upper(x)

def log_bounds(x):
    x=Q(x); assert x>0
    k=x.numerator.bit_length()-x.denominator.bit_length()
    if x<Q(2)**k:k-=1
    l,r=log_unit(x/Q(2)**k)
    a,b=log_unit(Q(2))
    return (l+k*(a if k>=0 else b),r+k*(b if k>=0 else a))

def run():
    h=Q('24.46784213193003');u=Q('38.168732909607');c=Q('10.848')
    v=u+c;g=h-c;tau=v/g
    d=Q('16.77620639524419')
    # π<22/7. For each tilted private binomial at rho=8/(i+d), max-atom ≤ sqrt(π/(8 i n rho(1-rho))).
    ps=[(i,Q(8)/(i+d)) for i in (9,10,11)]
    radii=[p/(1-p) for i,p in ps]
    T=prod(1+r for r in radii)
    height=(T-1)**11 * prod((1+r)**i/r**8 for (i,p),r in zip(ps,radii))
    assert log_upper(height)<u
    coef=Q('0.082')
    assert prod(Q(22,7)/(8*i*p*(1-p)) for i,p in ps)<coef**2
    # Old Binet/Gauss: |U_n|<2 exp(-4) (sqrt(2π/1.28)+.2) n^-1.5 exp(-hn).
    err=Q('0.09')
    assert 2*Q(22,7)/Q('1.28')<Q('2.22')**2
    import math
    explow=sum(Q(4)**k/math.factorial(k) for k in range(19))
    assert 2*(Q('2.22')+Q('.2'))/explow < err
    C=Q('0.36')
    assert 2-sum(Q(1,k*k) for k in range(1,251))<C
    kappa=2; n0=853000; M=n0*isqrt(n0); lam=Q(25,32); Qlog=2**24*log_bounds(2)[0]
    assert n0>=840000 and (Qlog+log_bounds(kappa*err/(M*lam))[0])/g>n0
    # Ceil/five-index block raises latest chosen index by strictly less than 5.
    loss=5*v + tau*log_bounds(kappa*err/(M*lam))[1] + log_bounds(C*kappa*coef/(M*(1-lam)))[1]
    t=tau+loss/Qlog
    assert loss>0 and t<Q('3.598933191')
    # for q>=2 within the R15 CF range 1/(2q^{5/2}) dominates C q^{-t}.
    assert tau>Q(7,2) and C<1
    print('optimal-prefactor power <',1+(t.numerator*10**12)//t.denominator,'/ 10^12')
    print('join log-loss <',1+(loss.numerator*10**8)//loss.denominator,'/ 10^8')
    print('buffered exponent 3.598934 (sign-normalized R17 physical row and existing CF/mesh)')
    return t
if __name__=='__main__':run()
