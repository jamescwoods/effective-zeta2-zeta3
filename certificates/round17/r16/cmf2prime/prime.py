"""Finite prime arithmetic for the CMF zeta(2) principal readout."""
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from math import isqrt
from bisect import bisect_right

HERE=Path(__file__).parent
SLOPES=(0,11,-10,-9,-11,-2,-1,-3)
SHELL=[(F(13,2),F(8)),(F(13,3),F(9,2)),(F(13,4),F(10,3)),
       (F(13,5),F(8,3)),(F(13,6),F(9,4)),(F(13,12),F(9,8))]
def phi(x):
    U,V=x.as_integer_ratio();U%=V;scale=2*V;A=2*U
    key=sorted({(s*A)%scale for s in SLOPES}|{scale})
    points=key[:-1]+[(a+b)//2 for a,b in zip(key,key[1:])]
    def rho(y):
        return 11*A//scale-(11*A-y)//scale+sum((t*A+y)//scale-(8*A)//scale-((t-8)*A+y)//scale for t in (9,10,11))
    return min(rho(y) for y in points)
def intervals():
    den={8,11}|{abs(a-b) for a,b in combinations(SLOPES,2) if a!=b}
    cuts=sorted({F(k,d) for d in den for k in range(d+1)})
    seg=[]
    for a,b in zip(cuts,cuts[1:]):
        h=phi((a+b)/2)
        assert h==phi((a*3+b)/4)==phi((a+b*3)/4)
        if seg and seg[-1][2]==h:seg[-1]=(seg[-1][0],b,h)
        else: seg.append((a,b,h))
    assert len(cuts)-1==94
    return seg
def layers(blocks):
    result=[]
    for h in range(1,max(v for a,b,v in blocks)+1):
        cuts=[]
        for a,b,v in blocks:
            if v<h:continue
            if cuts and cuts[-1][1]==a:cuts[-1]=(cuts[-1][0],b)
            else:cuts.append((a,b))
        result+=cuts
    return result
def write(file,blocks):
    (HERE/file).write_text(''.join(f'{a} {b} {v}\n' for a,b,v in blocks))
def profile():
    a=intervals();write('carry.txt',a)
    b=sorted((1/r,1/l,1) for l,r in SHELL);write('shells.txt',b)
    return a
def sharp(cells):
    pieces=layers(cells); T=12000;L=10**10;scale=10**22
    eps=F(246,10**14)
    assert 2**192>50*L*L and 2**192>3**100*L and F(8,3)**14>F(L,T)
    area=sum(b-a for a,b in pieces)
    s0,t0=0,0
    for a,b in pieces:
        assert a>=F(1,13)
        for k in range(T):
            s0+=scale*a.denominator//(a.numerator+k*a.denominator)
            t0+=1+(scale*b.denominator-1)//(b.numerator+k*b.denominator)
    Mass=(1-eps)*F(s0,scale)-(1+eps)*F(t0,scale)
    Mass+=area*(F(1,T+1)-F(1,L+1))-2*eps*len(pieces)*15
    S=sum((1-eps)*r-(1+eps)*l for l,r in SHELL)
    assert sum(r-l for l,r in SHELL)==F(233,120)
    # At n huge all p in shells exceed 50 and so cannot equal a rational endpoint unless p|n, impossible.
    cost=25*(1+eps)-Mass-S
    print('chambers=94, merged cells',len(cells),'superlevel intervals',len(pieces))
    print('carry mass >=',Mass.numerator*10**12//Mass.denominator,'/1e12')
    print('shell mass ideal 233/120; arithmetic rate upper',-(-cost.numerator*10**12//cost.denominator),'/1e12')
    return cost
if __name__=='__main__':
    cells=profile();c=sharp(cells)
    assert c<F('10.929906')

def sharp_theorem():
    cost=sharp(intervals())
    h=F('24.46784213193003');u=F('38.16873290960620')
    tau=(u+cost)/(h-cost)
    assert tau<F('3.62674447')
    # 2*d12*d13 / (Dcar Dshell) clears Barnes coefficients; n+4 rank.
    assert ((1+tau)*2+5*(u+cost)+(u+cost)*2**192) < F('.69')*2**199
    print('all-q exponent upper x1e12',-(-tau.numerator*10**12//tau.denominator),
          'prefactor 2^(-2^199)')
    return tau
if __name__=='__main__':sharp_theorem()
