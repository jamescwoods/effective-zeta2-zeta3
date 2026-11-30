"""Certified positive-series enclosure, independent of the contour using only rational arithmetic."""
from fractions import Fraction as Q
from rows import row
from pathlib import Path

def zeta3(bits):
    # 4/3 times Euler's transformed alternating eta(3) series.
    h1=h2=partial=Q()
    for j in range(1,bits+1):
        h1+=Q(1,j);h2+=Q(1,j*j)
        partial+=(h1*h1+h2)/(2*j*(1<<j))
    low=4*partial/3
    return low,low+Q(4,3*(1<<bits))

def run():
    low,high=zeta3(1024)
    data=Path(__file__).with_name('rows_output.txt')
    samples={}
    for line in data.read_text().splitlines():
        if line.startswith('independent contour'):
            _,_,n,p,*_=line.split();samples[int(n)]=Q(p)
    assert sorted(samples)==[1,2]
    for n,r in samples.items():
        q,p=row(n);lo=q*low-p;hi=q*high-p
        assert lo*hi>0
        assert max(abs(lo-r),abs(hi-r))<abs(r)*Q(1,10**105)
        print('n, proved relative decimal accuracy of printed quadrature, certified interval width below 2^-k:',n,105,(1/(hi-lo)).numerator.bit_length()-(1/(hi-lo)).denominator.bit_length()-1)
if __name__=='__main__':run()
