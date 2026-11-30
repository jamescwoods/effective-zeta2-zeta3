"""Finite whole-row obstruction to connected, all-index subchamber gains. Python 3.10+."""
from fractions import Fraction as Q
from math import isqrt, lcm
from itertools import pairwise
from collections import Counter
from whole_rows import exact_row

SHELL=[(Q(1,8),Q(2,13)),(Q(2,9),Q(3,13)),(Q(3,10),Q(4,13)),
       (Q(3,8),Q(5,13)),(Q(4,9),Q(6,13)),(Q(8,9),Q(12,13))]
WALL=[0,11,-9,-10,-11,-1,-2,-3]

def carry(x):
    den=2*x.denominator
    n=2*x.numerator
    knots=sorted({v*n % den for v in WALL}|{den})
    samples=knots[:-1]+[(a+b)//2 for a,b in pairwise(knots)]
    def cost(y):
        e=int(y>(11*n)%den)
        return e+sum((y+j*n)%den < (8*n)%den for j in (9,10,11))
    return min(map(cost,samples))

def ordp(c,p):
    assert c
    ans=0
    while c%p == 0:
        ans+=1; c//=p
    return ans

def primes(x):
    flags=bytearray(b'\x01')*(x+1)
    for p in range(2,isqrt(x)+1):
        if flags[p]:
            flags[p*p::p]=bytes((x-p*p)//p+1)
    return [p for p in range(2,x+1) if flags[p]]

def mass_upper(a,b):
    # k=0 exact, k=1..15 exact upper to 10^-12, remaining derivative series bounded by integral.
    den=10**12
    vals=[(b-a)/((a+k)*(b+k)) for k in range(16)]
    return Q(sum(-((-v.numerator*den)//v.denominator) for v in vals),den)+(b-a)/(15+a)

def run(N=120, print_result=True):
    samples=[{} for _ in SHELL]
    stats=Counter()
    ups=[]
    for n in range(1,N+1):
        tests=[]
        for p in primes(8*n):
            if p*p<=50*n or p<=n: continue
            x=Q(n,p)
            idx=next((i for i,(l,r) in enumerate(SHELL) if l<x<r),None)
            if idx is not None: tests.append((p,idx,x))
        if not tests: continue
        A,B=exact_row(n)
        raw=lcm(*range(1,12*n+1))*lcm(*range(1,13*n+1))
        U=A*raw; assert raw%B.denominator==0
        V=B.numerator*(raw//B.denominator)
        for p,idx,x in tests:
            expected=1+carry(x)
            saving=min(ordp(U,p),ordp(V,p))-expected
            assert saving>=0
            stats[saving]+=1
            if not saving: samples[idx][x]=(n,p)
            elif len(ups)<6: ups.append((n,p,expected,expected+saving))
    gaps=[]
    for (l,r),s in zip(SHELL,samples):
        for a,b in pairwise(sorted([l,r]+list(s))):
            gaps.append((mass_upper(a,b),a,b))
    gaps.sort(reverse=True)
    partial=Q(0); cutoff=Q(119,1000); safe=0
    for i,(mass,a,b) in enumerate(gaps,1):
        partial+=mass
        if partial>=cutoff: break
        safe=i
    if print_result:
        print('Indices through',N, 'extra valuation histogram', sorted(stats.items()))
        print('Sampled exceptional points (n, p, guaranteed g, actual):',ups)
        print('saturation point counts', list(map(len,samples)), 'maximum periodic mass of any empty gap <=',gaps[0])
        print('for',safe,'intervals, total mass <=', float(partial-gaps[safe][0]),'and threshold',float(cutoff))
    return stats,samples,gaps,safe

if __name__=='__main__':
    import sys
    run(int(sys.argv[1]) if len(sys.argv)>1 else 120)
