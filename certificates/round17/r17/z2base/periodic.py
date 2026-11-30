"""Exact local chamber classifier for the reflected integer-valued Barnes numerator."""
from fractions import Fraction as F
from itertools import pairwise

def frac(x): return x-x.__floor__()

def certificate(x, us=(9,10,11), ls=(8,8,8), N=11):
    x=frac(F(x)); d=frac(N*x); bs=[frac(L*x) for L in ls]
    knots={F(0),F(1),d}
    for u,b in zip(us,bs): knots.update((frac(-u*x),frac(b-u*x)))
    knots=sorted(knots); samples=knots[:-1]+[(u+v)/2 for u,v in pairwise(knots)]
    def signature(y):
        ds=tuple(int(frac(y+u*x)<b) for u,b in zip(us,bs))
        return (int(y>d),ds,tuple((y+u*x).__floor__() for u in us))
    sigs=set(map(signature,samples)); carry=lambda s:s[0]+sum(s[1]); h=min(map(carry,sigs)); mins={s for s in sigs if carry(s)==h}
    # The continuous y may reach the left/right endpoints, including y=d.
    return h, len(mins)==1 and sum(bs)-d<h,mins

def cells():
    cuts=sorted({F(a,b) for b in range(1,25) for a in range(b+1)}); S=[]
    for l,r in pairwise(cuts):
        h,win,mins=certificate((l+r)/2)
        if win:
            if S and S[-1][1]==l and certificate(l)[1]: S[-1]=(S[-1][0],r)
            else: S.append((l,r))
    return S
INTERVALS=[(F(1,8),F(2,13)),(F(2,9),F(3,13)),(F(3,10),F(4,13)),
           (F(3,8),F(5,13)),(F(4,9),F(6,13)),(F(8,9),F(12,13))]

def run():
    found=cells();assert found==INTERVALS
    for d in range(1,25):
        for k in range(1,d):
            x=F(k,d)
            if any(a<x<b for a,b in INTERVALS): assert certificate(x)[1]
    print('six one-digit clauses extend to every positive integer period:',found)
if __name__=='__main__': run()
