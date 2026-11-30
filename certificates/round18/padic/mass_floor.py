"""Directed ideal-mass enclosure; this is a geometric cost, not a finite-n prime bound."""
from math import floor
from fractions import Fraction as F
from itertools import pairwise
from shell_mesh import SHELL, carry

def run(T=2000):
    den=10**14
    cuts=sorted({F(k,j) for j in range(1,25) for k in range(j+1)})
    # The floor permutation changes only at the wall crossings of (0,11,-9,-10,-11,-1,-2,-3).
    seg=[]
    for l,r in pairwise(cuts):
        x=(l+r)/2
        g=carry(x) + int(any(a<x<b for a,b in SHELL))
        if g:
            if seg and seg[-1][1]==l and seg[-1][2]==g:seg[-1]=(seg[-1][0],r,g)
            else:seg.append((l,r,g))
    lo=hi=0
    for l,r,g in seg:
        a,b=l.as_integer_ratio();c,d=r.as_integer_ratio()
        for k in range(T):
            num=den*g*(c*b-a*d)
            bot=(k*b+a)*(k*d+c)
            lo+=num//bot;hi+=(num+bot-1)//bot
        # For k>=T, (r-l)/(k+r)^2 <= variation <= (r-l)/(k+l)^2. Integral upper and lower.
        u=den*g*(r-l)/(T-1+l);v=den*g*(r-l)/(T+r)
        hi+=-(-u.numerator//u.denominator)
        lo+=v.numerator//v.denominator
    cost_l=25-F(hi,den);cost_h=25-F(lo,den)
    # Use conservative R17 saddle values; round downward for the required savings threshold.
    # h and u here are a certified lower and upper bound respectively; use their reciprocal brackets as below.
    hlo=F('24.46784213193003'); uhi=F('38.16873290960620')
    # Screening rather than proving analytic rates from scratch.
    needed=hlo-(hlo+uhi)/F('4.55')
    print('All-shell geometric old cost interval',str(cost_l),str(cost_h))
    print('Cost required by supplied Round 17 analytic certificate at 4.55',needed)
    print('Improvement required for this certificate >',cost_l-needed)
    assert cost_l-needed > F(119,1000)
    return cost_l,cost_h,needed

if __name__=='__main__':run()
