"""Exact normalized rational pair before and after the six periodic deletions (n=1..8)."""
from fractions import Fraction as F
from math import isqrt,lcm
from pathlib import Path
import sys
root=Path(__file__).resolve().parents[2]
sys.path[:0]=[str(root/'r17/z2base'),str(root/'r16/cmf2/arch'),str(root/'r16/cmf2prime')]
from periodic import INTERVALS
from prime import phi
from check_cmf2_integrals import rows

def main():
    for n in range(1,9):
        a,b=rows(n,2*n)
        scale=F(lcm(*range(1,12*n+1))*lcm(*range(1,13*n+1)))
        product=1
        for p in range(2,13*n+1):
            if p*p<=50*n or any(p%j==0 for j in range(2,isqrt(p)+1)):continue
            f=F(n,p)%1
            exponent=phi(f)+sum(lo<f<hi for lo,hi in INTERVALS)
            product*=p**exponent
        assert (a*scale/product).denominator==(b*scale/product).denominator==1
        print(n,'combined periodic deletion',product)
if __name__=='__main__':main()
