"""Prefactor-one all-index upper bounds on Barnes one-denominator zeta(2) coefficients."""
from fractions import Fraction as F
from math import comb, prod
from whole_rows import exact_row

PROFILES = {
    'Round 17': (11, [(9,8),(10,8),(11,8)]),
    'four added': (23, [(6,2),(18,16),(20,16),(22,16)]),
    'five split': (11, [(2,1),(4,1),(10,8),(11,7),(13,7)]),
}

def root_sign(c,m,blocks):
    return (c-m)*prod(c+u for u,l in blocks) - c*prod(c+u-l for u,l in blocks)

def small_log_upper(x):
    assert 1<=x<=2
    z=(x-1)/(x+1); M=32
    return 2*sum(z**(2*j+1)/(2*j+1) for j in range(M))+2*z**(2*M+1)/((2*M+1)*(1-z*z))

def log_upper(x):
    num,den=x.as_integer_ratio()
    k=num.bit_length()-den.bit_length()
    if x<2**k:k-=1
    assert k>=0 and 2**k<=x<2**(k+1)
    t=x/2**k; step=2**84
    b=F(-((-step*t.numerator)//t.denominator),step)
    return k*small_log_upper(F(2))+small_log_upper(b)

def certify(m,blocks):
    assert all(1<=l<=u for u,l in blocks) and sum(l for _,l in blocks)>m
    lo,hi=F(m),F(2*m)
    while root_sign(hi,m,blocks)<=0: hi*=2
    for i in range(48):
        mid=(lo+hi)/2
        if root_sign(mid,m,blocks)<=0:lo=mid
        else:hi=mid
    c=(lo+hi)/2
    zs=[F(l,c+u-l) for u,l in blocks]
    G=prod((1+z)**u/z**l for z,(u,l) in zip(zs,blocks))*(prod(1+z for z in zs)-1)**m
    bound=log_upper(G)
    for n in range(1,5):
        a,b=exact_row(n,[l for u,l in blocks],[u for u,l in blocks],m)
        assert ((-1)**(m*n))*a>0 and abs(a)<G**n
    return lo,hi,bound

if __name__=='__main__':
    for name,(m,blocks) in PROFILES.items():
        l,r,b=certify(m,blocks)
        print(name,'c bracket',l,r,'all-n upper log |A_n|/n <',1+(10**12*b.numerator)//b.denominator,'/ 10^12')
