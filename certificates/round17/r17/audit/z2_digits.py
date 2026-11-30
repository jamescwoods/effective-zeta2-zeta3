"""Rational certificate of the printed ζ(2) contour values; same Euler transform with one derivative."""
from fractions import Fraction
from pathlib import Path
import sys
root=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(root/'r16/cmf2/arch'))
from check_cmf2_integrals import rows

def run():
    h=low=Fraction()
    for j in range(1,1025):
        h+=Fraction(1,j)
        low+=2*h/(j*(1<<j))
    high=low+Fraction(2,1<<1024)
    probes=[Fraction(line.split()[-1]) for line in Path(__file__).with_name('z2_quadrature.log').read_text().splitlines() if line.startswith('relative test')]
    assert len(probes)==2
    for n,v in enumerate(probes,1):
        a,p=rows(n,2*n);lo,hi=sorted((a*low-p,a*high-p))
        assert lo*hi>0 and max(abs(lo-v),abs(hi-v))<abs(v)*Fraction(1,10**105)
        print('ζ(2), 105 certified matching digits at n=',n)
if __name__=='__main__':run()
