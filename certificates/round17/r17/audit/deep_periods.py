"""Exact p-adic audit of the winning row at five separate higher periods."""
from fractions import Fraction as F
from pathlib import Path
import sys
native=Path(__file__).resolve().parents[1]/'z3winner'
sys.path.insert(0,str(native/'witness'))
from witness import choices, primes, pair

def valuation(v,p,cap):
    if not v: return cap
    e=0
    while not v%p:
        v//=p; e+=1
    return e

def run():
    rows=[(F(a),F(b),int(tail),int(order)) for a,b,head,tail,q,b0,s0,order in
          (x.split() for x in (native/'native'/'cells.tsv').read_text().splitlines())]
    ps=primes(1800)
    print('period, order, cell, n, prime, predicted, v(p^3 Q), v(2 p^3 P)')
    for period,order in [(3,1),(5,2),(8,1),(12,2),(20,2)]:
        # The widest audited cell of each order makes the small-prime search cheap.
        l,r,g,_=max((row for row in rows if row[-1]==order),key=lambda z:z[1]-z[0])
        n,p=next(choices(l,r,period,ps))
        cap=g+5
        u,v=pair(n,p,cap)
        a,b=valuation(u,p,cap),valuation(v,p,cap)
        assert g==min(a,b) and max(a,b)<cap,(period,g,n,p,a,b)
        print(period,order,f'({l},{r})',n,p,g,a,b,flush=True)

if __name__=='__main__':run()
