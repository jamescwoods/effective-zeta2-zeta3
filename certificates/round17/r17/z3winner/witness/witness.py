"""All open Farey-40 cells of the winning Barnes row at periods 0, 1 and 2.
The rational row is Q ζ(3)-P, including (19n)!(20n)!/((13n)!)^3.
For each witness compute p^3 Q and 2 p^3 P mod p^(g+3) from stripped factorials.
"""
import argparse, csv
from fractions import Fraction
from itertools import pairwise
from math import isqrt,comb
from itertools import islice
from pathlib import Path

HERE=Path(__file__).resolve().parent
SMALL=40
def primes(maximum):
    valid=bytearray([1])*(maximum+1);valid[:2]=b'\0\0'
    for i in range(2,isqrt(maximum)+1):
        if valid[i]:
            valid[i*i::i]=b'\0'*((maximum-i*i)//i+1)
    return [i for i in range(SMALL+1,maximum+1) if valid[i]]
def choices(l,r,period,ps):
    for p in ps:
        n=int((period+l)*p)+1
        if n < (period+r)*p and 40*n<p*p and p<=25*n and n%p:
            yield n,p

def pair(n,p,precision):
    assert p>40 and p*p>40*n and p<=25*n
    md=p**precision;limit=40*n
    unit=[0]+[i//p if i%p==0 else i for i in range(1,limit+1)]
    fac=[1]; invfac=[0]*(limit+1)
    for i in unit[1:]:
        fac.append(fac[-1]*i%md)
    invfac[-1]=pow(fac[-1],-1,md)
    for i in range(limit,0,-1):
        invfac[i-1]=invfac[i]*unit[i]%md
    h1=[0];h2=[0];h3=[0]
    for i in range(1,limit+1):
        u=fac[i-1]*invfac[i]%md
        v=u if not i%p else u*p%md # p/i modulo md
        h1.append((h1[-1]+v)%md)
        if i<=25*n:
            v2=v*v%md
            h2.append((h2[-1]+v2)%md);h3.append((h3[-1]+v2*v)%md)
    A=B=res=0
    for j in range(2*n,23*n+1):
        ns=[19*n,20*n,j+13*n,j+15*n,j+17*n]
        ds=[13*n,13*n,13*n,j,j+2*n,j+4*n]
        parity=39*n;h=0;r=0
        for lo,hi in ((2*n,21*n),(3*n,23*n)):
            if j<lo:
                ns.append(lo-j-1);ds.append(hi-j)
            elif j>hi:
                ns.append(j-hi-1);ds.append(j-lo);parity+=hi-lo+1
            else:
                r+=1;ds.extend([j-lo,hi-j]);parity+=j-lo
                h+=h1[j-lo]-h1[hi-j]
        v=sum(i//p for i in ns)-sum(i//p for i in ds)
        x=(-1)**(parity%2)
        for i in ns:x=x*fac[i]%md
        for i in ds:x=x*invfac[i]%md
        if r==1:
            assert v+1>=0
            c=0;b=x*pow(p,v+1,md)%md
        else:
            assert r==2 and v>=0
            c=x*pow(p,v,md)%md
            h+=sum(h1[j+i*n]-h1[j+(i+13)*n] for i in (0,2,4))
            b=c*h%md
        A=(A+c)%md;res=(res+b)%md
        B=(B+2*c*h3[j+2*n]+b*h2[j+2*n])%md
    assert res==0
    return p**3*A%md,B

def disk_cells():
    return [(Fraction(l),Fraction(r),int(h),int(t)) for (l,r,h,t,*_) in
            (line.split() for line in (HERE.parent/'native'/'cells.tsv').read_text().splitlines())]

COLUMNS='period lo hi g n p mod_exponent p3Q_2p3P_unit1 p3Q_2p3P_unit2'.split()
def build():
    cells=disk_cells(); ps=primes(2200);ms=[]
    print('reconstructing witness table on',len(cells),'cells per period',flush=True)
    for s in range(3):
        for l,r,head,tail in cells:
            if s==0 and r<=Fraction(1,25): continue
            g=tail if s else head
            # Deterministically seek an exactly saturating prime. The first 32
            # candidates suffice for the announced table.
            for n,p in islice(choices(l,r,s,ps),32):
                h=g+3;v,w=pair(n,p,h);pg=p**g
                assert v%pg==w%pg==0,(l,r,s,n,p,g,v,w)
                if v%(pg*p) or w%(pg*p):
                    ms.append((s,l,r,g,n,p,h,v//pg,w//pg));break
            else:raise AssertionError(('no saturating example',s,l,r))
        print('completed period',s,flush=True)
    return ms

def verify(ms):
    cells=disk_cells();p_set=set(primes(max(m[5] for m in ms)));q=Fraction; checks=0
    for s in range(3):
        current=[z for z in ms if z[0]==s]
        eligible=[(l,r,t if s else h) for l,r,h,t in cells if s or r>q(1,25)]
        assert [(l,r,g) for ss,l,r,g,*_ in current]==eligible
        for ss,l,r,g,n,p,h,v,w in current:
            assert p in p_set and p*p>40*n and p<=25*n and l<q(n,p)-ss<r and h==g+3
            assert (v%p or w%p) and pair(n,p,h)==(v*p**g,w*p**g)
            checks+=1
        print('period, witnesses, min n, max n, max p, saturating',s,len(current),min(m[4] for m in current),max(m[4] for m in current),max(m[5] for m in current),sum((u%p!=0 or v%p!=0) for *_,p,h,u,v in current),flush=True)
    print('stripped-factorial prime-power checks',checks,flush=True)

def load():
    with (HERE/'witnesses.tsv').open() as f:
        rr=csv.reader(f,delimiter='\t'); assert next(rr)==COLUMNS
        return [(int(s),Fraction(l),Fraction(r),int(g),int(n),int(p),int(h),int(v),int(w)) for s,l,r,g,n,p,h,v,w in rr]

def exterior():
    # p>25n has no denominator cost. A single coefficient of the pair being a
    # unit rules out a new common factor. Q is a sum of five binomial factors.
    tail=[]
    for l,r,head,_ in disk_cells():
        if r>Fraction(1,25):continue
        assert head==0
        for p in primes(3000):
            n=int(l*p)+1
            if not l<Fraction(n,p)<r:continue
            def c(j):
                v=comb(19*n,j-2*n)*comb(20*n,j-3*n)
                for u in (0,2,4):v*=comb(j+(u+13)*n,13*n)
                return v
            z=sum(c(j) for j in range(3*n,21*n+1))%p
            if z:tail.append((l,r,n,p,z));break
        else:raise AssertionError(('exterior interval',l,r))
    return tail
def printable_outer(rows):
    return 'lo\thi\tn\tp\tQ_mod_p\n'+''.join('\t'.join(map(str,row))+'\n' for row in rows)

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--build',action='store_true');args=parser.parse_args()
    if args.build:
        ms=build()
        with (HERE/'witnesses.tsv').open('w') as out:
            wr=csv.writer(out,delimiter='\t',lineterminator='\n');wr.writerow(COLUMNS);wr.writerows(ms)
        (HERE/'exterior.tsv').write_text(printable_outer(exterior()))
    else:
        verify(load())
        extras=exterior()
        assert (HERE/'exterior.tsv').read_text()==printable_outer(extras)
        print('exterior head cells, raw Q unit',len(extras))
