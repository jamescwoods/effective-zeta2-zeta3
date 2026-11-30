"""Independent finite-row audit of the asymmetric kernel and the moving-anchor high-pole packets."""
from bisect import bisect_right
from collections import Counter
from fractions import Fraction as Q
from math import comb, isqrt, lcm
from pathlib import Path

BASE=Path(__file__).resolve().parents[1]/'z3winner'/'native'/'cells.tsv'

def rational_row(n,eta):
    starts=(2*n,3*n); widths=(19*n,20*n)
    top=lambda z: (-1)**(z%2)
    u,v=({b+i: top(i)*comb(w,i) for i in range(w+1)} for b,w in zip(starts,widths))
    d=lcm(*range(1,25*n+1));dsmall=lcm(*range(1,21*n+1))
    H=[[Q(0)] for _ in range(4)]
    for t in range(1,40*n+1):
        for i in (1,2,3):H[i].append(H[i][-1]+Q(1,t**i))
    q,p=Q(),Q()
    for j in range(2*n,23*n+1):
        P=top(39*n)*comb(j+13*n,13*n)*comb(j+15*n,13*n)*comb(j+17*n,13*n)
        A=P*u.get(j,0)*v.get(j,0)
        Pder=sum(H[1][j+a*n]-H[1][j+(a+13)*n] for a in (0,2,4))
        B=A*Pder+P*(u.get(j,0)*sum(Q(w,i-j) for i,w in v.items() if i!=j)+v.get(j,0)*sum(Q(w,i-j) for i,w in u.items() if i!=j))
        assert (dsmall*B).denominator==1
        q+=A;p+=A*H[3][j+eta]+B*H[2][j+eta]/2
    assert q.denominator==1 and (2*d**3*p).denominator==1
    return q,p

def anchor(n,p):
    # The signed histogram in each actual low residue k uses high coordinates floor(t/p).
    packets=[Counter() for _ in range(p)]
    for L,R,z in ((1,13*n,1),(2*n+1,15*n,1),(4*n+1,17*n,1),(-21*n,-2*n,-1),(-23*n,-3*n,-1)):
        for t in range(L,R+1):packets[t%p][t//p]+=z
    lo=min(map(lambda d:sum(d.values()),packets))
    if lo!=-1:return 0
    def repr_packet(d,shift):return {i+shift:a for i,a in d.items() if a}
    data=[(sum(d.values()),repr_packet(d,0),repr_packet(d,1)) for d in packets]
    best=0
    for cut in set(t%p for t in range(2*n,15*n+1)):
        sigs=[(weight,nxt if k>cut else now) for k,(weight,now,nxt) in enumerate(data) if weight<1]
        base=next(sig for w,sig in sigs if w==-1)
        if any(sig!=base for w,sig in sigs if w==-1):continue
        linear=all(all(sig.get(i,0)>=base.get(i,0) for i in base.keys()|sig.keys()) for w,sig in sigs if w==0)
        best=max(best,1+int(linear))
    return best

def run():
    rows=[(Q(l),Q(r),*[int(v) for v in z]) for l,r,*z in (s.split() for s in BASE.read_text().splitlines())];ls=[r[0] for r in rows]
    nr=nl=tot=0
    for n in range(1,11):
        a,b=rational_row(n,2*n);assert (a,b)==rational_row(n,15*n);d=lcm(*range(1,25*n+1));a,b=(2*d**3*z for z in (a,b))
        for p in range(41,25*n+1):
            if p*p<=40*n or n%p==0 or any(p%j==0 for j in range(2,isqrt(p)+1)):continue
            i=bisect_right(ls,Q(n%p,p))-1;lvl=rows[i][2+int(n>=p)];assert not (a%p**lvl or b%p**lvl);nr+=1
    for p in (41,43,47,53,59,61,67,71,73,79,83,89,97,131):
        for n in range(2, min(160,(p*p-1)//40)+1):
            if p>25*n or not n%p:continue
            f=Q(n%p,p);i=bisect_right(ls,f)-1;lower=rows[i][-2+int(n>=p)] if n<p else rows[i][-1]
            if lower:
                assert anchor(n,p)>=lower,(n,p,rows[i]);nl+=1
            tot+=1
    print('independent partial-fraction rows n=1..10, two separated shifts; eligible prime checks',nr)
    print('actual high-coordinate packets checked on all flagged cases',nl,'of',tot,'index/prime pairs')
if __name__=='__main__':run()
