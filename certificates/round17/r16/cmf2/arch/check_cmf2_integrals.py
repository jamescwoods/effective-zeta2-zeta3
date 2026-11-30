"""CMF zeta(2) exact rows by finite differences, cross-checked on the vertical Barnes integral."""
from math import factorial,prod,comb
from fractions import Fraction as Q
import mpmath as mp
def numer(s,n):return prod(prod(s+u*n-i for i in range(8*n)) for u in (9,10,11))
def rows(n,eta):
    assert 2*n<=eta<=9*n
    m=11*n;den=factorial(8*n)**3
    zf=lambda s:Q(numer(s,n),den)
    b=[(-1)**j*comb(m,j) for j in range(m+1)]; vals=[zf(j) for j in range(m+1)]
    derivs=[v*sum(Q(1,j+u*n-i) for u in (9,10,11) for i in range(8*n)) for j,v in enumerate(vals)]
    coeff=[x*y for x,y in zip(b,vals)];h2=[Q(0)]
    for j in range(1,eta+m+1):h2.append(h2[-1]+Q(1,j*j))
    part=sum(c*h2[j+eta] for j,c in enumerate(coeff))
    evals=[]
    for r in range(24*n):
        x=r-eta;v=zf(x)
        evals.append(sum(u*((v-w)/(x-j) if j!=x else dw) for j,(u,w,dw) in enumerate(zip(b,vals,derivs))))
    for h in range(24*n):
        if h>=13*n:assert evals[0]==0
        part+=Q((-1)**h,h+1)*evals[0]
        evals=[y-x for x,y in zip(evals,evals[1:])]
    return sum(coeff),part
def run():
    mp.mp.dps=220
    cv=lambda x:mp.mpf(x.numerator)/x.denominator
    for n in range(1,7):
        a,b=rows(n,2*n)
        assert (a,b)==rows(n,9*n)
        print('n, sign and numerator,denominator bits of half-normalized rational part',n,(-1 if a<0 else 1),b.numerator.bit_length(),b.denominator.bit_length())
        if n>2:continue
        scale=mp.mpf(factorial(11*n))/factorial(8*n)**3
        def kern(y):
            t=-mp.mpf('4.23')*n+1j*y
            fr=mp.fprod(t+bb*n+i for bb in (2,1,0) for i in range(1,8*n+1))
            fr/=mp.fprod(t+11*n+i for i in range(1,11*n+2))
            return (fr*(mp.pi/mp.sin(mp.pi*t))**2).real
        q=scale/mp.pi*mp.quadgl(kern,[0,1,2,3,4,6,9,15,25,40,70,110])
        ref=cv(a)*mp.zeta(2)-cv(b)
        assert abs(1-q/ref)<mp.mpf('1e-100')
        print('relative test exceeds 100 digits:',mp.nstr(q,108))
if __name__=='__main__':run()
