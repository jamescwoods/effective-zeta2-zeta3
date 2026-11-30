"""Find or verify exact witnesses attaining the six-shell arithmetic lower bound."""
from bisect import bisect_right
from fractions import Fraction as F
from itertools import pairwise,combinations
from math import isqrt
from pathlib import Path
from subprocess import PIPE,Popen,run
from tempfile import TemporaryDirectory
import argparse
from periodic import certificate

HERE=Path(__file__).resolve().parent
SLOPES=(0,11,-9,-10,-11,-1,-2,-3)

def arrangement():
    ds={8,11,13}|{abs(a-b) for a,b in combinations(SLOPES,2)}
    return sorted({F(a,b) for b in ds for a in range(b+1)})

def run_all(discover=False):
    cuts=arrangement();cells=[(i,l,r) for i in (0,1) for l,r in pairwise(cuts) if i or r>F(1,13)]
    primes=[p for p in range(41,1201) if all(p%d for d in range(2,isqrt(p)+1))]
    fname=HERE/'local_sharpness.tsv'
    known={} if discover else {(int(j),F(l),F(r)):tuple(map(int,vals)) for j,l,r,*vals in (z.split() for z in fname.read_text().splitlines())}
    won=[];unresolved=[]
    with TemporaryDirectory() as t:
        cmd=Path(t)/'rows';run(['c++','-O3','-std=c++17',str(HERE/'cell_witness.cpp'),'-o',cmd],check=True)
        worker=Popen([cmd],stdin=PIPE,stdout=PIPE,text=True)
        def check(n,p,t):
            worker.stdin.write(f'{n} {p} {t}\n');worker.stdin.flush();return tuple(map(int,worker.stdout.readline().split()))
        for j,l,r in cells:
            h,e,_=certificate((l+r)/2);expected=h+int(e)
            candidates=((j*p+f,p) for p in primes for f in range((l*p).__floor__()+1,(r*p).__ceil__())) if discover else [known[j,l,r][:2]]
            for n,p in candidates:
                if 50*n>=p*p or p**(expected+2)>=10**16:continue
                lev=expected+2-int(p<=12*n)-int(p<=13*n)
                a,b=check(n,p,lev+1)
                if not (min(a,b)>=0 and not a%p**lev and not b%p**lev):raise ArithmeticError((n,p,expected,a,b))
                if a or b:
                    if not discover: assert known[j,l,r]==(n,p,expected,a,b)
                    won.append((j,l,r,n,p,expected,a,b));break
            else: unresolved.append((j,l,r));continue
            assert j+l<F(n,p)<j+r and p>40 and n%p
        worker.stdin.close();assert worker.wait()==0
    if discover:
        fname.write_text(''.join(' '.join(map(str,row))+'\n' for row in won))
    assert not unresolved,unresolved
    print('exact sharpness witnesses in cycle-zero and first translated chamber cells:',len(won),'maximum n',max(ww[3] for ww in won))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--discover',action='store_true');run_all(p.parse_args().discover)
