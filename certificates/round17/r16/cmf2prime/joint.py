"""Independent combined-carry computation for the new Whipple mate."""
from prime import F,intervals,phi,layers
from itertools import combinations
from math import floor

def hat(x):
    # breakpoints from E, with a test at every point including isolated values.
    U,V=x.as_integer_ratio();D=4*V;X=4*U
    slopes=((2,5),(2,19),(1,0),(1,6),(1,7),(1,8),(1,16),(1,19))
    ys={0,D}
    for k,s in slopes:
        for j in range(-s-1,k+1):
            y=(s*X+j*D)//k
            if 0<=y<=D:ys.add(y)
    pts=sorted(ys);ys.update((a+b)//2 for a,b in zip(pts,pts[1:]))
    def E(y):
        return (2*y-5*X)//D-(2*y-19*X)//D-(14*X//D)+y//D-(y-6*X)//D-(6*X//D)+9*X//D-(16*X-y)//D-(y-7*X)//D+11*X//D-(19*X-y)//D-(y-8*X)//D
    return min(E(y) for y in ys)
def extra():
    cuts=sorted({F(i,d) for d in range(1,60) for i in range(d+1)})
    arr=[]
    for a,b in zip(cuts,cuts[1:]):
        x=(a+b)/2
        g=max(0,hat(x)+floor(10*x)+floor(6*x)-2*floor(8*x)-phi(x))
        if g:
            if arr and arr[-1][1]==a and arr[-1][2]==g:arr[-1]=(arr[-1][0],b,g)
            else:arr.append((a,b,g))
    return arr
def savings(weights):
    # p<=n, period 0 omitted throughout.
    eps=F('0.00000000000246');scale=10**22;T=12000;L=10**10
    S=0
    for a,b,h in weights:
        s,t=0,0
        for i in range(1,T):
            s+=scale*a.denominator//(a.denominator*i+a.numerator)
            t+=(scale*b.denominator+b.denominator*i+b.numerator-1)//(b.denominator*i+b.numerator)
        S+=h*((1-eps)*F(s,scale)-(1+eps)*F(t,scale)+(b-a)*(F(1,T+1)-F(1,L+1))-2*eps*15)
    return S
if __name__=='__main__':
    w=extra()
    print('extra chambers',w)
    s=savings(w)
    print('gain >=',s.numerator*10**12//s.denominator,'/1e12')
    cost=F('10.929905151567')-s;u=F('38.16873290960620');h=F('24.46784213193003')
    tau=(u+cost)/(h-cost)
    print('new arithmetic cost <=',-(-cost.numerator*10**12//cost.denominator),'/1e12; linear exponent <=',-(-tau.numerator*10**12//tau.denominator),'/1e12')
