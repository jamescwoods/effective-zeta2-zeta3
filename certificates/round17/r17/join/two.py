from fractions import Fraction as Q
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'r16/cmf2prime'))
from prime import SHELL,sharp,intervals
from joint import savings
def main():
    arcs=[(1/b,1/a,1) for a,b in SHELL]
    base=sharp(intervals())
    c=base-savings(arcs)
    u=Q('38.16873290960620');h=Q('24.46784213193003')
    t=(u+c)/(h-c)
    assert ((1+t)*2+(u+c)*(5+2**192))<Q('.69')*2**199
    print('sharp arithmetic, irrationality exponent ceilings x1e12',-(-c*10**12//1),-(-(1+t)*10**12//1))
    return t
if __name__=='__main__':main()
