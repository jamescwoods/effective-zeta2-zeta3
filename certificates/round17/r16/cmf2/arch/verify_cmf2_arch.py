"""Finite-index sharp CMF zeta(2) estimates from the four-block Barnes transformation."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'arch'))
from verify_arch import I,Q,PI,sqrt,ln,atan,cprod,roots
from math import prod
DATA=[(1,1,a,1) for a in (10,9,8,11)]+[(1,-1,-b,0) for b in (2,1,0)]+[(-1,1,22,2)]
FAC=[(1,11)]+[(-1,8)]*3
def run():
    _,sigma,eta=roots((13,471,3338,7920),(-28,-27))
    f=sum(s*a*ln(a) for s,a in FAC)+PI*eta;phase=-PI*sigma
    dre=I(0);dim=-PI;sec=I(0);secim=I(0);err=sum(Q(1,12*a) for _,a in FAC)
    logamp=sum(s*ln(a)/2 for s,a in FAC)
    third=I(0);aderiv=I(0);pos=[];neg=[]
    for s,k,c,shift in DATA:
        x=k*sigma+c;y=k*eta;assert 2<x.lo<x.hi<18
        (pos if s>0 else neg).append(x)
        norm=x*x+y*y;lr=ln(norm)/2;pt=atan(y/x)
        dre+=s*k*lr;dim+=s*k*pt
        re,im=cprod((x,y),(lr,pt));f+=s*re;phase+=s*im
        sec+=s*x/norm;secim-=s*y/norm
        logamp+=s*(Q(shift)-Q(1,2))*lr
        third+=1/(x*x);aderiv+=abs(shift-Q(1,2))/x;err+=Q(1,12)/x.lo
        if shift==2:err+=1/(x.lo-1)
    assert max(x.hi for x in pos)<min(x.lo for x in neg)
    assert sum(s*c for s,_,c,_ in DATA)==13 and sum(s*k for s,k,_,_ in DATA)==0
    assert err<1 and third.hi<Q('.53') and aderiv.hi<1
    assert sec.lo>Q('1.28') and sqrt(sec*sec+secim*secim).hi<Q('1.30')
    f.check('-24.46784213193006','-24.46784213193003');logamp.check('-5','-4')
    dre.check('-.00000000000001','.00000000000001');dim.check('-.01','.01')
    (2*phase-8*PI).check('2.0858','2.0859')
    d=Q('16.77620639524419');rad=[8/(u+d-8) for u in (9,10,11)]
    cup=sum(u*ln(1+r)-8*ln(r) for u,r in zip((9,10,11),rad))+11*ln(prod(1+r for r in rad)-1)
    cup.check('38.16873290960617','38.16873290960620')
    print('CMF zeta2, largest ordinate modulus < exp(-24.46784213193003 n), n>=1000')
    print('coefficient <= exp(38.16873290960620 n), every integer n>=1; block rank {n,n+2,n+4} n>=1000')
if __name__=='__main__':run()
