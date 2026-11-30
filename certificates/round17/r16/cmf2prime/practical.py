"""Uniform arithmetic upper bound and optimal prefactor for the CMF zeta(2) ray."""
from prime import F,SHELL,intervals,layers,sharp
from math import isqrt
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess,sys
P=Path(__file__).parent
def sqrtup(x):
    s=10**9
    return F(1+isqrt(x.numerator*s*s//x.denominator),s)
def analytic(n,J,joint=False):
    cells=layers(intervals());eps=F(1,50000000)
    c=25*(1+eps)+sum(sqrtup(F(v,n))+F(12,n) for v in (12,13))
    assert n>(J+1)**2*50
    arcs=[(1/(j+b),1/(j+a)) for j in range(J) for a,b in cells]+SHELL
    if joint:
        more=([(F(1,8),F(2,13)),(F(4,9),F(5,11)),(F(8,9),F(12,13))] if joint=='both' else [(F(1,8),F(1,7)),(F(9,10),F(12,13))])
        arcs += [(1/(j+b),1/(j+a)) for j in range(1,J) for a,b in more]
    for lo,hi in arcs:
        c-=max(0,(1-eps)*hi-(1+eps)*lo-F('2.37')*sqrtup(hi/n)-F(14,n))
    return c
def finite(start,end,J,cap,joint=False):
    pieces=layers(intervals())
    payload=''.join(f'{a.numerator} {a.denominator} {b.numerator} {b.denominator}\n' for a,b in pieces)
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/'mesh'
        subprocess.run(['g++','-O3','-std=c++17',str(P/'range.cpp'),'-o',str(exe)],check=True)
        subprocess.run([str(exe),str(start),str(end),str(cap),str(J)]+([str(joint)] if joint else []),input=payload,text=True,check=True)
if __name__=='__main__':
    if '--mesh' in sys.argv:
        start,end,J,cap=map(int,sys.argv[2:6])
        finite(start,end,J,cap,"both" if "--both" in sys.argv else "--joint" in sys.argv)
    else:
        for J in (20,70,130): print(J, float(analytic(10**10,J)))

def endpoint_theorem(s, start):
    s=F(s);h=F('24.46784213193003');u=F('38.16873290960620')
    tau=(u+s)/(h-s)
    assert 2**24*F('.693')/(h-s)>start
    # The CF bridge handles 2<=q<=2^(2^24); take n=ceil(log(4q)/(h-s)) above it.
    t=tau+((1+tau)*F('1.387')+5*(u+s))/(2**24*F('.693'))
    return -(-t.numerator*10**6//t.denominator)

def certified():
    s=F('10.955');start=855000
    assert analytic(10**10,200)<s
    t=endpoint_theorem(s,start)
    print('mesh theta/psi cap',s,'above 855000; tail check x1e6',
          int(analytic(10**10,200)*10**6)+1,'optimal multiplier exponent x1e6',t)
    assert t==3635359
    return t
if __name__=='__main__' and '--mesh' not in sys.argv:certified()
