"""Exact open and closed floor geometries of the (13,15,17;2,3;19,20) double-pole kernel."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import pairwise
from pathlib import Path
from trace import events, intervals, farey, trace

def count(x,y,mod):
    return sum(w*(right[1]-left[1]+1) for left,right,w in intervals(x,y,mod,False))

def factorial_norm(x):
    return int(19*x)+int(20*x)-3*int(13*x)

def floor(x):
    return x.numerator//x.denominator

@lru_cache(None)
def H(k,s=1):
    assert k>=0
    return sum((Q(1,v**s) for v in range(1,k+1)),Q())

def first(x):
    if x<Q(1,25):return 0
    ys,d=events(x)
    raw=[]
    for y in ys:
        rr=Q(y,d)
        for v in range(-24,1):
            j=-v-rr
            if not 2*x<=j<=23*x: continue
            hh=count(x,y,d)
            double=3*x<=j<=21*x
            h=floor(j+2*x)
            s=factorial_norm(x)+hh+1+double
            if double:
                derivative=sum(H(floor(j+u*x))-H(floor(j+(u+13)*x)) for u in (0,2,4))
                derivative+=H(floor(j-2*x))+H(floor(j-3*x))-H(floor(21*x-j))-H(floor(23*x-j))
                if h:
                    raw.append(s+int(H(h,3)+derivative*H(h,2)/2==0))
                else:
                    raw.append(s+3-int(derivative!=0))
            else: raw.append(s+3-2*(h>0))
    return max(0,min(raw))

def low(x):
    ys,d=events(x)
    return factorial_norm(x)+2+min(count(x,y,d) for y in ys)

def build():
    fs=farey(40)
    assert min(low(x) for x in fs)>=0
    out=[]
    for l,r in pairwise(fs):
        x=(l+r)/2
        b=low(x);q=first(x)
        assert b>=0
        f,_=trace(x,False,None)
        t,_=trace(x,True,None)
        g=max(q,b+f) if x>=Q(1,25) else 0
        out.append((l,r,g,b+t,q,b,f,t))
    return out

def run():
    rows=build()
    text=''.join(' '.join(str(v) for v in row)+'\n' for row in rows)
    path=Path(__file__).with_name('cells.tsv')
    if path.exists(): assert text==path.read_text()
    else: path.write_text(text)
    print('Native chambers',len(rows),'first-period flags',sum(r[-2]>=1 for r in rows),sum(r[-2]>=2 for r in rows),'periodic flags',sum(r[-1]>=1 for r in rows),sum(r[-1]>=2 for r in rows),'max weight',max(max(r[2:4]) for r in rows))
    return rows

if __name__=='__main__':run()
