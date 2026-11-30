"""Uniform bound for the common-sign double residues. All logs enclosed exactly."""
from fractions import Fraction as Q
from math import factorial
def logs(x):
    x=Q(x)
    k=x.numerator.bit_length()-x.denominator.bit_length()
    y=x/(Q(2)**k)
    if y<1:k-=1;y*=2
    def approx(v):
        z=(v-1)/(v+1);t=z;ans=Q()
        for i in range(32):
            ans+=2*t/(2*i+1);t*=z*z
        return ans,ans+2*t/(65*(1-z*z))
    a,b=approx(y);c,d=approx(Q(2));return (a+k*(c if k>=0 else d),b+k*(d if k>=0 else c))
def verify():
    t=Q('12.014718')
    pos=[(2,15)]+[(1,t+10+i) for i in range(3)]
    neg=[(3,10)]+[(1,t+i) for i in range(3)]+[(1,v) for v in (t-1,t-2,16-t,17-t)]
    val=sum(k*Q(x)*logs(x)[1] for k,x in pos)-sum(k*Q(x)*logs(x)[0] for k,x in neg)
    rat=((16-t)*(17-t))/((t-1)*(t-2))
    for i in range(3): rat*=(t+i+10)/(t+i)
    # G'' contains the two strictly concave binomial entropies and three
    # differences 1/(t+10+i)-1/(t+i)<0.
    bound=val+14*max(abs(s) for s in logs(rat))
    assert bound<Q('65.451545')
    # For a sharper enclosure evaluate close to the actual zero of G'.
    a,b=Q(2),Q(16)
    for i in range(70):
        v=(a+b)/2
        sign=(16-v)*(17-v)
        other=(v-1)*(v-2)
        for j in range(3):sign*=v+j+10;other*=v+j
        if sign>other:a=v
        else:b=v
    # avoid enormous denominators in power-series bound
    t=Q(int((a+b)/2*10**15),10**15)
    ev=lambda choices,ix:sum(k*Q(x)*logs(x)[ix] for k,x in choices)
    rat=(16-t)*(17-t)/((t-1)*(t-2))
    for i in range(3):rat*=(t+10+i)/(t+i)
    up=ev([(2,15)]+[(1,t+10+i) for i in range(3)],1)-ev([(3,10)]+[(1,t+i) for i in range(3)]+[(1,v) for v in (t-1,t-2,16-t,17-t)],0)+14*max(abs(z) for z in logs(rat))
    assert up<Q('65.45153656587')
    return Q('65.45153656587')
if __name__=='__main__':print('coefficient after normalization C\' upper = (14n+1)(16n+1) exp('+str(float(verify()))+'n)')
