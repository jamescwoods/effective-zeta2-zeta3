from fractions import Fraction as F
from pathlib import Path
import sys
import subprocess
R=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(R.parent/'r16/cmf2prime'))
from prime import layers,intervals,SHELL
from practical import sqrtup,endpoint_theorem
def components():
    return layers(intervals())+[(1/b,1/a) for a,b in SHELL]
def rate(n,J):
    eps=F(1,50_000_000)
    c=25*(1+eps)+sum(sqrtup(F(v,n))+F(12,n) for v in (12,13))
    assert n>(J+1)**2*50 and n/(J+1)>60
    for a,b in components():
        for j in range(J):
            high,low=1/(a+j),1/(b+j)
            c-=max(0,high*(1-eps)-low*(1+eps)-F(237,100)*sqrtup(high/n)-F(14,n))
    return c
def main():
    import tempfile
    start,stop,J,cap=map(int,sys.argv[1:])
    with tempfile.TemporaryDirectory() as tmp:
        exe=Path(tmp)/'run'
        subprocess.run(['g++','-O3','-std=c++17',str(R/'join/prime_mesh.cpp'),'-o',str(exe)],check=True)
        data=''.join(f'{a.numerator} {a.denominator} {b.numerator} {b.denominator}\n' for a,b in components())
        subprocess.run([exe,str(start),str(stop),str(cap),str(J)],input=data,text=True,check=True)
    upper=rate(stop,J)
    assert upper<F(cap,10000)
    print('tail cap x1e9:',-(-upper.numerator*10**9//upper.denominator),'optimal exponent x1e6:',endpoint_theorem(F(cap,10000),start))
if __name__=='__main__':main()
