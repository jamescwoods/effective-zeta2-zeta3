"""Rigorous all-denominator joins and practical bridge on the asymmetric zeta(3) kernel."""
from fractions import Fraction as Q
from pathlib import Path
from math import isqrt
import sys,subprocess,tempfile
root=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(root/'r16/cmf'))
from coefficient import logs
def components():
    rows=[line.split() for line in (root/'r17/z3winner/native/cells.tsv').read_text().splitlines()]
    out=[]
    for tail in (0,1):
        weights=[(Q(a),Q(b),int(others[tail])) for a,b,*others in rows]
        assert max(w for _,_,w in weights)<=4
        for i in range(1,1+max(w for _,_,w in weights)):
            pieces=[]
            for a,b,w in weights:
                if w>=i:
                    if pieces and pieces[-1][1]==a:pieces[-1]=(pieces[-1][0],b,tail)
                    else:pieces.append((a,b,tail))
            out.extend(pieces)
    return out
def sqrtup(x):
    x=Q(x);d=10**12
    return Q(isqrt(x.numerator*d*d//x.denominator)+1,d)
def cap_large():
    N=2**192;J=10**10;T=16000;sc=10**18;eps=Q(246,10**14)
    assert N//(J+1)>3**100 and N>40*(1+J)**2
    c=75*(1+eps)+Q(1,10**12) # possible boundary p|n cost <=4log(n)/n
    assert 4*192*10**12<N
    for a,b,tail in components():
        if not tail:
            assert a>0
            c-= (1-eps)/a-(1+eps)/b
            continue
        m1=m2=0
        for j in range(1,T):
            m1+=sc*a.denominator//(j*a.denominator+a.numerator)
            m2+=-(-sc*b.denominator//(j*b.denominator+b.numerator))
        mass=(1-eps)*Q(m1,sc)-(1+eps)*Q(m2,sc)
        mass+=(b-a)*(Q(1,T+1)-Q(1,J+1))-2*eps*15
        c-=mass
    return c
def cap_practical(n,J):
    eps=Q(1,50_000_000)
    c=75*(1+eps)+3*(sqrtup(Q(25,n))+Q(12,n))+Q(4*(n.bit_length()+1),n)
    assert n>40*(J+1)**2 and n>40*(J+1)
    for a,b,tail in components():
        for j in (range(1,J) if tail else [0]):
            hi,lo=1/(a+j),1/(b+j)
            c-=max(0,(1-eps)*hi-(1+eps)*lo-Q(237,100)*sqrtup(hi/n)-Q(14,n))
    return c
def up(x,q):return Q(-(-x*q//1),q)
H=Q('63.247508980372');U=Q('87.053512862758')
def sharp():
    N=2**192;c=up(cap_large(),10**12)
    u=U+logs(Q(18*N+1))[1]/N
    z=(u+c)/(H-c)
    assert (1+z)*logs(12)[1]+(u+c)*(N+5)<2**200*logs(2)[0]
    print('sharp cost, mu ceilings x1e12',int(c*10**12),int(up(1+z,10**12)*10**12),'prefactor 2^(-2^200)')
    return 1+z
def practical(K,cap,start,end,mesh=True):
    ct=Q(cap,10000);s=cap_practical(end,K)
    print('analytic cap x1e9',int(up(s,10**9)*10**9),flush=True)
    assert s<ct
    if mesh:
        with tempfile.TemporaryDirectory() as t:
            exe=Path(t)/'mesh'
            subprocess.run(['g++','-std=c++17','-O3',str(root/'r17/join/winning_mesh.cpp'),'-o',str(exe)],check=True)
            data=''.join(f'{a.numerator} {a.denominator} {b.numerator} {b.denominator} {tail}\n' for a,b,tail in components())
            subprocess.run([exe,*map(str,(start,end,cap,K))],input=data,text=True,check=True)
    u=U+logs(Q(18*start+1))[1]/start
    L=2**24*logs(2)[0]
    assert L>(H-ct)*start
    z=(u+ct)/(H-ct)
    t=z+((1+z)*logs(12)[1]+5*(ct+u))/L
    print('optimal multiplier exponent ceiling x1e9',int(up(t,10**9)*10**9))
if __name__=='__main__':
    if len(sys.argv)==1:sharp()
    else:practical(*map(int,sys.argv[1:]))
