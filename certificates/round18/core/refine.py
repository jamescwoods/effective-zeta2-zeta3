"""Exact rational refinement of the inherited zeta(3) prime-sum join.
Same large-index start, prime inequalities, cells and prefactor as Round 17.
"""
from fractions import Fraction as F
from pathlib import Path

def pieces():
    rows=[line.split() for line in Path(__file__).with_name('r17_z3_cells.tsv').read_text().splitlines()]
    for tail in (0,1):
        table=[(F(a),F(b),int(row[tail])) for a,b,*row in rows]
        assert all(a<b and 0<=w<=4 for a,b,w in table)
        assert table[0][0]==0 and table[-1][1]==1 and all(u[1]==v[0] for u,v in zip(table,table[1:]))
        for level in range(1,5):
            arcs=[]
            for a,b,w in table:
                if w<level:continue
                if arcs and arcs[-1][1]==a:arcs[-1]=(arcs[-1][0],b)
                else:arcs.append((a,b))
            for a,b in arcs:yield a,b,tail

def ceilat(x,Q):
    return F(-(-x*Q//1),Q)

def cap(arcs=None,base=75,exception_charge=F(1,10**12)):
    N=2**192;J=10**10;T=16000;eps=F(246,10**14);sc=10**22
    assert N//(J+1)>3**100 and N>40*(J+1)**2
    c=base*(1+eps)+exception_charge
    for a,b,tail in (pieces() if arcs is None else arcs):
        if not tail:
            c-=(1-eps)/a-(1+eps)/b
            continue
        lo=hi=0
        for j in range(1,T):
            lo+=sc*a.denominator//(j*a.denominator+a.numerator)
            hi+=-(-sc*b.denominator//(j*b.denominator+b.numerator))
        mass=((1-eps)*lo-(1+eps)*hi)/sc
        center=(a+b)/2
        d0=1/(T+center); d1=1/(J+center)
        mass+=(b-a)*(d0-d1+(d0*d0-d1*d1)/2)
        # sum_{j=T}^{J-1}1/j < 1/T+log(J/T) <14, since e>8/3.
        assert F(8,3)**13<J//T and F(8,3)**14>F(J,T)*F(100,99)
        assert (1-F(1,T))*F(100,99)>1
        # More directly e^{14-1/T}>(8/3)^14*(1-1/T)>J/T.
        assert F(8,3)**14*(1-F(1,T))>F(J,T)
        mass-=28*eps
        c-=mass
    return c

def run():
    c=cap(); N=2**192
    # log(18N+1) < 198 since 18N+1<2^198, log 2 <1.
    assert 18*N+1<2**198
    u=F('87.053512862758')+F(198,N)
    h=F('63.247508980372')
    mu=1+(u+c)/(h-c)
    # All-q logarithmic loss < 2^200 log(2); log(12)<3, log 2>2/3.
    assert 3*mu+(u+c)*(N+5)<F(2,3)*2**200
    old_c=F('34.908510595529');old_mu=F('5.303681513442')
    assert c<old_c and mu<old_mu
    for name,value in [('c',c),('mu',mu)]:
        a=ceilat(value,10**15)
        print(name,'directed numerator/10^15',int(a*10**15),'exact numerator and denominator',value.numerator,value.denominator)
def z2pieces():
    here=Path(__file__).parent
    tables=[[(F(a),F(b),int(w)) for a,b,w in (line.split() for line in (here/file).read_text().splitlines())] for file in ('r17_z2_carry.tsv','r17_z2_shells.tsv')]
    grid=sorted({x for table in tables for a,b,w in table for x in (a,b)})
    arc=[(a,b,sum(w for table in tables for l,r,w in table if l<=(a+b)/2<r)) for a,b in zip(grid,grid[1:])]
    for level in range(1,1+max(w for a,b,w in arc)):
        layer=[]
        for a,b,w in arc:
            if w<level:continue
            if layer and layer[-1][1]==a:layer[-1]=(layer[-1][0],b)
            else:layer.append((a,b))
        for a,b in layer:
            yield a,b,0
            yield a,b,1

def run2():
    c=cap(z2pieces(),25,F(1,10**12))
    N=2**192
    h=F('24.46784213193003');u=F('38.16873290960620')
    mu=1+(u+c)/(h-c)
    assert mu<F('4.589896841394') and 2*mu+(u+c)*(N+5)<F(2,3)*2**199
    for name,value in [('z2-c',c),('z2-mu',mu)]:
        print(name,'directed numerator/10^15',int(ceilat(value,10**15)*10**15),'exact numerator and denominator',value.numerator,value.denominator)
if __name__=='__main__':run();run2()
