"""Independent finite anchor test by expanding all physical roots with multiplicities."""
from fractions import Fraction as F
from collections import Counter
from pathlib import Path
from math import isqrt
from bisect import bisect
rows=[s.split() for s in (Path(__file__).resolve().parents[1]/'z3winner/native/cells.tsv').read_text().splitlines()]
cuts=[F(a[0]) for a in rows]
parts=[(0,13,1),(2,15,1),(4,17,1),(-21,-2,-1),(-23,-3,-1)]
def real(n,p):
 counts=[Counter() for i in range(p)]
 for l,r,h in parts:
  for i in range(l*n+(h>0),r*n+1):
   counts[i%p][i//p]+=h
 weights=[sum(v.values()) for v in counts]
 if min(weights)!=-1:return 0
 cap=0
 for eta in range(2*n,min(15*n,2*n+p-1)+1):
  common=None; ratios=[]; ok=True
  for i,h in enumerate(weights):
   if h>0: continue
   shift=int(i>eta%p)
   pat={j+shift:k for j,k in counts[i].items() if k}
   if h==0:ratios.append(pat)
   elif common is None:common=pat
   elif pat!=common:
    ok=False;break
  if not ok:continue
  cap=max(cap,1)
  if all(all(D.get(j,0)>=v for j,v in common.items()) and
         all(v>=common.get(j,0) for j,v in D.items()) for D in ratios):
   return 2
 return cap
cnt=0; hist=Counter()
for p in range(41,114):
 if any(p%d==0 for d in range(2,isqrt(p)+1)):continue
 for n in range(1,(p*p-1)//40+1):
  if n%p==0 or 25*n<p:continue
  i=bisect(cuts,F(n%p,p))-1
  predicted=int(rows[i][6+(n>=p)])
  if not predicted:continue
  got=real(n,p)
  assert got>=predicted, (n,p,predicted,got)
  cnt+=1;hist[n>=p,got]+=1
assert cnt==478 and sum(v for (tail,gain),v in hist.items() if gain==2)==66
print(cnt,hist)
