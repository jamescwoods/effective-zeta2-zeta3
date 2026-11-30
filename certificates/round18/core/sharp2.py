"""Tighten the large-index prime-cost calculation on the unchanged Round 17 kernel.
Python standard library only. Every real quantity used in the proof is bounded by rationals.
"""
from fractions import Fraction as Q
from itertools import pairwise,combinations
from math import floor,ceil

SHELLS=[(Q(a,b),Q(c,d)) for a,b,c,d in [(1,8,2,13),(2,9,3,13),(3,10,4,13),(3,8,5,13),(4,9,6,13),(8,9,12,13)]]

def chambers():
    slopes=(0,11,-9,-10,-11,-1,-2,-3)
    den={8,11,13,*[abs(a-b) for a,b in combinations(slopes,2)]}
    mesh=sorted({Q(i,d) for d in den for i in range(d+1)})
    def frac(x):return x-floor(x)
    def val(x):
        points=sorted({Q(0),Q(1),*(frac(k*x) for k in slopes)})
        h=min(int(y>frac(11*x))+sum(frac(y+u*x)<frac(8*x) for u in (9,10,11))
              for y in points[:-1]+[(a+b)/2 for a,b in pairwise(points)])
        return h+sum(a<x<b for a,b in SHELLS)
    vals=[(x,y,val((x+y)/2)) for x,y in pairwise(mesh)]
    result=[]
    for level in range(1,max(v for x,y,v in vals)+1):
        ar=[]
        for a,b,w in vals:
            if w>=level:
                if ar and ar[-1][1]==a:ar[-1]=(ar[-1][0],b)
                else:ar.append((a,b))
        result.extend(ar)
    assert len(result)==26 and sum(b-a for a,b in result)==Q(439,455)
    return result

def ln_upper_small(x):
    assert 1<=x<=2
    t=(x-1)/(x+1); N=20
    return 2*(sum(t**(2*j+1)/(2*j+1) for j in range(N))+
              t**(2*N+1)/((2*N+1)*(1-t*t)))

def ln_upper(x):
    k=0
    while x>=2: k+=1;x/=2
    return k*ln_upper_small(Q(2))+ln_upper_small(x)

def directed(x,d):
    return Q(ceil(x*10**d),10**d)

def sharp():
    N=2**192;T=12000;J=10**10;eps=Q(246,10**14);scale=10**22
    assert N>(J+1)*3**100 and N>50*(J+1)**2
    assert 2*10**4*Q(3,8)**50 < eps-Q('0.00000000000245299')
    cap=25*(1+eps)
    for a,b in chambers():
        d=(a+b)/2
        L=min(J, floor((b-a)/(2*eps)-d))
        assert T<L and a>=Q(1,11)
        upper=lower=0
        for j in range(T):
            lower+=scale*a.denominator//(j*a.denominator+a.numerator)
            upper+=-(-scale*b.denominator//(j*b.denominator+b.numerator))
        mass=((1-eps)*lower-(1+eps)*upper)/scale
        # A lower bound on the positive nominal mass, followed by an upper bound on both theta errors.
        mass+=(b-a)*(1/(T+d)-1/(L+d)+(1/(T+d)**2-1/(L+d)**2)/2)
        mass-=2*eps*(Q(1,T)+ln_upper(Q(L,T)))
        cap-=mass
    # Display directed cuts using decimal integers, avoid representing long binary floats as bounds.
    h=Q('24.46784213193003');u=Q('38.16873290960620')
    upper_c=directed(cap,15)
    upper_mu=directed((u+h)/(h-upper_c),15)
    assert (upper_mu*2 + (N+5)*(u+upper_c))<Q('0.69')*2**199
    assert upper_mu<Q('4.589896839122')
    # Hex integers avoid the environment-specific decimal-conversion digit limit.
    print('exact rational upper clearing cost (hex numerator/denominator):', hex(cap.numerator), '/', hex(cap.denominator))
    print('clearing c ceiling times 10^15',int(10**15*upper_c))
    print('measure ceiling times 10^15',int(10**15*upper_mu))
    print('all q prefactor 2^(-2^199); threshold n=2^192')
    return upper_c,upper_mu

if __name__=='__main__':sharp()
