"""Produce and verify the pointwise periodic mass obstruction, with independent direct integer rows."""
from collections import defaultdict, Counter
from fractions import Fraction as Q
from itertools import pairwise
from math import lcm
from pathlib import Path
import shutil, subprocess, tempfile
from shell_mesh import SHELL, carry, mass_upper
from mass_floor import run as ideal_mass
from whole_rows import exact_row


def interval_certificate(data):
    samples=[set() for _ in SHELL]
    hist=Counter()
    bonus=[]
    for line in data.splitlines():
        n,p,vA,vB=map(int,line.split())
        x=Q(n,p)
        j=next(j for j,(a,b) in enumerate(SHELL) if a<x<b)
        assert p*p>50*n and 0<n<p
        saved=min(vA,vB)-carry(x)-1
        assert saved>=0
        hist[saved]+=1
        if saved==0:samples[j].add(x)
        else:bonus.append((n,p,carry(x)+1,vA,vB))
    mass=sorted((mass_upper(a,b),a,b) for (l,r),s in zip(SHELL,samples)
                for a,b in pairwise(sorted([l,r]+list(s))))
    mass.reverse()
    cmin,cmax,required=ideal_mass()
    H=Q('24.46784213193003'); U=Q('38.16873290960620')
    goals={target:cmin-(H-(H+U)/target) for target in (Q('4.55'),Q('4.50'))}
    reached={}; cost=Q(0); quant={}
    for j,(v,a,b) in enumerate(mass,1):
        nxt=cost+v
        for t,target in goals.items():
            if cost<target<=nxt:reached[t]=(j-1,cost,target)
        cost=nxt
        if j in (1,10,25,50,90): quant[j]=cost
        if len(reached)==len(goals): break
    assert len(reached)==len(goals)
    print('exact test histogram (extra factors above the Round 17 law):',sorted(hist.items()))
    print('samples per shell:', [len(s) for s in samples])
    print('first saturated mass gap:',mass[0])
    print('first genuine whole-row extra-factor samples:',bonus[:12])
    for target,(cap,cost,needed) in reached.items():
        print('target',target,'saturated-gap component cap',cap,
              'ideal mass upper',1+cost.numerator*10**9//cost.denominator,'/10^9',
              'mass needed exceeds',needed.numerator*10**9//needed.denominator,'/10^9')
    print('mass upper by component cap:', {j:(1+v.numerator*10**9//v.denominator) for j,v in quant.items()},'unit 1e-9')
    return {t:row[0] for t,row in reached.items()}


def verify(max_n=280):
    from shutil import which
    with tempfile.TemporaryDirectory() as path:
        exe=Path(path)/'rows'
        src=Path(__file__).with_name('whole_rows.cpp')
        try:
            subprocess.run(['c++','-O3','-std=c++17',str(src),'-lgmpxx','-lgmp','-o',str(exe)],check=True)
        except (OSError,subprocess.CalledProcessError):
            from shell_mesh import primes, ordp
            print('Using pure-Python whole-row calculation')
            lines=[]
            for n in range(1,max_n+1):
                a,b=exact_row(n)
                d=lcm(*range(1,12*n+1))*lcm(*range(1,13*n+1))
                A=d*a; assert d%b.denominator==0; B=(d//b.denominator)*b.numerator
                for p in primes(8*n):
                    if p*p>50*n and p>n and any(l<Q(n,p)<r for l,r in SHELL):
                        lines.append(f'{n} {p} {ordp(A,p)} {ordp(B,p)}')
            return interval_certificate('\n'.join(lines))
        small=subprocess.check_output([str(exe),'1','6','raw'],text=True)
        for line in small.splitlines():
            n,A,B=map(int,line.split()); a,b=exact_row(n)
            d=lcm(*range(1,12*n+1))*lcm(*range(1,13*n+1))
            assert A==d*a and B==d*b
        data=subprocess.check_output([str(exe),'1',str(max_n)],text=True)
        cap=interval_certificate(data)
        assert max_n!=280 or list(cap.values())==[99,336]
        return cap


if __name__ == '__main__':
    import sys
    verify(int(sys.argv[1]) if len(sys.argv)>1 else 280)
