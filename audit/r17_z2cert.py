# Round 17 zeta(2): the two claims behind the extra factor on E, checked with my own code.
#   (i) all minimizing low digits share one signature (e, floors, deltas);  (ii) 3{8f} - {11f} < h  (deg Q < p-1).
# Part 1: exact rational f (open Farey gaps and Farey points inside E), all y-walls and gaps.
# Part 2: actual pairs (n,p), actual digits k = 0..p-1, including small primes and many periods.
import sys, time
from fractions import Fraction as Fr
from math import isqrt
from r16lib import primes_upto
t0 = time.time()
E = [(Fr(1, 8), Fr(2, 13)), (Fr(2, 9), Fr(3, 13)), (Fr(3, 10), Fr(4, 13)), (Fr(3, 8), Fr(5, 13)), (Fr(4, 9), Fr(6, 13)), (Fr(8, 9), Fr(12, 13))]
def frac(x): return x - (x.numerator//x.denominator)
def fl(x): return x.numerator//x.denominator
def info(y, f):
    e = int(y > frac(11*f)); dl = tuple(int(frac(y + u*f) < frac(8*f)) for u in (9, 10, 11)); lam = tuple(fl(y + u*f) for u in (9, 10, 11))
    return e + sum(dl), (e, lam, dl)
def analyse(f):
    walls = sorted({Fr(0), frac(11*f)} | {frac(-u*f) for u in (9, 10, 11, 1, 2, 3)})
    pts = sorted(set(walls) | {(a + b)/2 for a, b in zip(walls, walls[1:] + [Fr(1)])})
    data = [info(y, f) for y in pts]
    h = min(r for r, s in data); sigs = {s for r, s in data if r == h}
    return h, len(sigs), 3*frac(8*f) - frac(11*f) < h, sigs
ORDER = 120
F = sorted({Fr(a, b) for b in range(1, ORDER + 1) for a in range(b + 1)})
bad_gap = bad_pt = ngap = npt = 0; outside_gain = 0; nout = 0
for a, b in zip(F, F[1:]):
    m = (a + b)/2; inE = any(l < m < r for l, r in E)
    h, ns, deg, sigs = analyse(m)
    if inE:
        ngap += 1
        if ns != 1 or not deg: bad_gap += 1; print('   FAIL open gap', a, b, h, ns, deg)
    else:
        nout += 1; outside_gain += (ns == 1 and deg)
for x in F:
    if any(l < x < r for l, r in E):
        npt += 1; h, ns, deg, sigs = analyse(x)
        if ns != 1 or not deg: bad_pt += 1; print('   point f = %s: h = %d, distinct minimizing signatures %d, degree condition %s' % (x, h, ns, deg))
print('Part 1 (Farey order %d): open gaps inside E: %d, failures %d; Farey points inside E (singletons): %d, failures %d; open gaps outside E where both conditions happen to hold: %d of %d  [%.0f s]' % (ORDER, ngap, bad_gap, npt, bad_pt, outside_gain, nout, time.time() - t0), flush=True)
# where outside E do both conditions hold? (would be further gains by the same argument)
runs = []
for a, b in zip(F, F[1:]):
    m = (a + b)/2
    if not any(l < m < r for l, r in E):
        h, ns, deg, sigs = analyse(m)
        if ns == 1 and deg:
            if runs and runs[-1][1] == a: runs[-1] = (runs[-1][0], b)
            else: runs.append((a, b))
print('   maximal runs outside E where the same argument would apply: %s' % [(str(a), str(b)) for a, b in runs][:20])
# Part 2
PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 500
tests = fails = 0; maxper = 0; small = 0; hmis = 0
for p in primes_upto(PMAX):
    if p < 8: continue
    for n in range(1, (p*p - 1)//50 + 1):
        if p*p <= 50*n or n % p == 0: continue
        f = Fr(n % p, p)
        if not any(l < f < r for l, r in E): continue
        if p > 13*n: continue
        b = (8*n) % p; d0 = (11*n) % p
        rho = []; sg = []
        for k in range(p):
            e = int(k > d0); dl = tuple(int((k + u*n) % p < b) for u in (9, 10, 11)); lam = tuple((k + u*n)//p for u in (9, 10, 11))
            rho.append(e + sum(dl)); sg.append((e, lam, dl))
        hd = min(rho); hr = analyse(f)[0]
        if hd != hr: hmis += 1
        sigs = {s for r, s in zip(rho, sg) if r == hd}
        degQ = (1 - hr)*p + 3*b - d0 - 1
        tests += 1; maxper = max(maxper, n//p); small += p < 60
        if len(sigs) != 1 or not degQ < p - 1 or hd != hr: fails += 1; print('   FAIL n=%d p=%d f=%s h=%d/%d signatures %d degQ %d' % (n, p, f, hd, hr, len(sigs), degQ))
print('Part 2: all (n,p) with 8 <= p <= %d, p^2 > 50n, p <= 13n, {n/p} in E: %d pairs (of which %d with p < 60; largest period %d); failures %d; digit minimum differs from the real minimum in %d  [%.0f s]' % (PMAX, tests, small, maxper, fails, hmis, time.time() - t0))
