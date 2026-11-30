"""Exact sharpness of the second-order trace hypothesis, including genuine double poles."""
from fractions import Fraction as Q
from math import prod
def vp(x,p):
    if x==0:raise ValueError("valuation infinite")
    def v(a):
        j=0
        while a%p==0:a//=p;j+=1
        return j
    return v(x.numerator)-v(x.denominator)
def check():
    for p in (5,7,11,13,17,19,23,29,31):
        for v in (2,3,5,8,11,14):
            if v%p in (0,1,p-1):continue
            base=sum((Q(1,(k+p*v)*(k+p*v-1)) for k in range(p)),Q())
            assert base==Q(p,(p*v-1)*(p*(v+1)-1)) and vp(base,p)==1
            dub=sum((Q(prod(k+p*v-i-p for i in range(p)),
                          (k+p*v)*(k+p*v-1)*prod(k+p*v-i for i in range(p)))
                     for k in range(p)),Q())
            assert vp(dub,p)==1
            diff=dub/p-1+Q(1,v*v)
            assert not diff or vp(diff,p)>=1
    print("Sharp second-order trace, ordinary and double poles: exact spectral-parameter evaluations verified")
if __name__=='__main__':check()
