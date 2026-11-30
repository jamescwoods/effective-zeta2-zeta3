"""Directed all-index archimedean checks for the (13,15,17) zeta(3) candidate."""
from intervals import I, Q, PI, sqrt, ln, atan, cprod, roots
from math import prod

LEFT=(0,2,4); RIGHT=(13,15,17); POLES=(2,3); ENDS=(21,23)
DATA=([(1,1,-u,0) for u in LEFT]+[(1,-1,v,1) for v in RIGHT]
      +[(1,1,v,0) for v in POLES]+[(-1,1,v,1) for v in ENDS])
FAC=[(1,19),(1,20)]+[(-1,13)]*3
CUBIC=(810,-4470,-178185,1601145)

def contour():
    # Verify the cubic via six exact evaluations (difference degree ≤5).
    for z in range(6):
        assert (prod(z-v for v in LEFT)*prod(z+v for v in POLES)
                -prod(z-v for v in RIGHT)*prod(z+v for v in ENDS)
                ==sum(c*z**(3-i) for i,c in enumerate(CUBIC)))
    _,sigma,eta=roots(CUBIC,(-16,-15))
    fre=sum(s*a*ln(a) for s,a in FAC)+PI*eta; phase=-PI*sigma
    dre=I(0);dim=-PI;curv=I(0);curvim=I(0);logamp=sum(s*ln(a)/2 for s,a in FAC)
    third=I(0);ader=I(0); err=sum(Q(1,12*a) for s,a in FAC)
    pos=[];neg=[]
    for s,k,c,shift in DATA:
        x=k*sigma+c;y=k*eta;assert 2<x.lo<x.hi<34
        (pos if s>0 else neg).append(x)
        d=x*x+y*y;lg=ln(d)/2;arg=atan(y/x)
        dre+=s*k*lg;dim+=s*k*arg
        re,im=cprod((x,y),(lg,arg));fre+=s*re;phase+=s*im
        curv+=s*x/d;curvim-=s*y/d
        logamp+=s*(Q(shift)-Q(1,2))*lg
        third+=1/(x*x);ader+=Q(1,2)/x;err+=Q(1,12)/x.lo
    assert max(x.hi for x in pos)<min(x.lo for x in neg)
    assert sum(s*k for s,k,c,w in DATA)==sum(s*c for s,k,c,w in DATA)==0
    dre.check('-1e-14','1e-14');dim.check('-1e-14','1e-14')
    fre.check('-63.247508980373','-63.247508980372'); logamp.check('-8','-7')
    assert Q('0.86')<curv.lo and sqrt(curv*curv+curvim*curvim).hi<Q('.91')
    assert third.hi<Q('.34') and ader.hi<Q('.71') and err<1
    assert sigma.lo>4 and sigma.hi<13 and signdistance(phase)
    assert ln(Q(3,2)).lo>Q('.36') and ln(2).hi<1 and ln(3).lo>1
    assert Q(3,2)*(Q('.71')*Q(5,2)+Q('.34')/6*Q(25,4))<Q('3.2')
    assert Q(3,2)*sqrt(PI/Q('.4')).hi<Q('4.3')
    assert Q('3.2')/31+Q('4.3')/1000<Q('.11')
    # Two-tail finite bounds for every n>=1000, using 2<e<3.
    assert Q(10000*3**9,1)/(2**80*31*Q('.34')) < Q('.0005')
    assert Q(4,1)/(Q('.86')*31*2**100)<Q('.0005')
    assert 34**3*2**7 < 5000**2 and Q(19*20,13**3)<1
    for name,x in (("sigma",sigma),("eta",eta),("rate",fre),("phase",phase),("Re C",curv), ("|C|",sqrt(curv*curv+curvim*curvim)),("third",third),("amplitude slope",ader),("log A",logamp),("error",I(err)),("step /2pi",phase/PI)):
        print(name, int(x.lo*10**12//1), -int(-x.hi*10**12//1))
    return sigma,eta,fre,phase,curv,sqrt(curv*curv+curvim*curvim),third,ader,logamp,err


def signdistance(phase):
    step=2*phase+20*PI
    step.check('-2.84','-2.80')
    assert (2*PI+2*step).hi<Q('2.84') and (2*PI+2*step).lo>0
    x=Q('1.42')
    assert 1-x*x/2+x**4/24-x**6/720>Q('.14')
    assert sqrt(2*PI/Q('.91')).lo*Q('.14')>Q('.12')
    return True


def coefficient():
    lo,hi=Q(3),Q(21)
    def odds(t):
        return prod(t+s for s in RIGHT)*prod(s-t for s in ENDS)/(
                     prod(t+s for s in LEFT)*prod(t-s for s in POLES))
    for _ in range(80):
        t=(lo+hi)/2
        if odds(t)>1:lo=t
        else:hi=t
    t=Q(int((lo+hi)*10**16/2),10**16)
    v=sum(s*c*ln(c) for s,c in FAC)+sum((t+s)*ln(t+s) for s in RIGHT)-sum((t+s)*ln(t+s) for s in LEFT)-sum((t-s)*ln(t-s) for s in POLES)-sum((s-t)*ln(s-t) for s in ENDS)
    upper=v+18*ln(odds(t)).mag()
    assert upper.hi<Q('87.053512862758')
    print('coefficient upper mesh', int(v.lo*10**12//1),-int(-upper.hi*10**12//1))
    return upper

if __name__=='__main__':
    contour();coefficient()
