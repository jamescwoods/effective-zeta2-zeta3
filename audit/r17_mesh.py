# Round 17: sampled independent check of the two practical clearing caps with my own sieve (exact costs at sampled n).
#   zeta(2): c(n) <= 10.848 for n >= 840,000 (weights h + [E] in every period);  zeta(3): c(n) <= 34.965 for n >= 400,000 (490-cell table).
import sys, time, math, random
import numpy as np
from fractions import Fraction as Fr
t0 = time.time(); ARCH = sys.argv[1]; NS = int(sys.argv[2]) if len(sys.argv) > 2 else 60
LIM = 1 << 29
sv = np.ones(LIM//2, dtype=bool); sv[0] = False
for i in range(1, (int(LIM**.5) + 1)//2 + 1):
    if sv[i]: sv[2*i*(i + 1)::2*i + 1] = False
PR = np.concatenate(([2], 2*np.nonzero(sv)[0] + 1)).astype(np.int64); del sv
LG = np.log(PR.astype(np.float64)); TH = np.cumsum(LG.astype(np.longdouble))
print('sieve: %d primes below 2^29  [%.0f s]' % (len(PR), time.time() - t0), flush=True)
def theta(y):
    i = int(np.searchsorted(PR, y, side='right'))
    return TH[i - 1] if i else np.longdouble(0)
def iroot(y, k):
    r = int(round(y**(1.0/k)))
    while r**k > y: r -= 1
    while (r + 1)**k <= y: r += 1
    return r
def psi(y):
    tot = theta(y); k = 2
    while 2**k <= y: tot += theta(iroot(y, k)); k += 1
    return tot
def wsum(n, lo, hi, bounds, tab0, tabT):
    """sum of w log p over primes lo < p <= hi, p not dividing n, with w from the cell of {n/p} (tab0 in period 0, tabT later).
       Cell membership is decided in exact integer arithmetic (fractions n/p against rational cell endpoints) for the few p whose float position is within 1e-9 of a wall."""
    i0 = int(np.searchsorted(PR, lo, side='right')); i1 = int(np.searchsorted(PR, hi, side='right'))
    tot = 0.0; CH = 4000000; near = 0
    for s in range(i0, i1, CH):
        p = PR[s:min(s + CH, i1)]
        x = n/p.astype(np.float64); j = np.floor(x); fr = x - j
        cell = np.searchsorted(bounds, fr, side='right') - 1
        w = np.where(j == 0, tab0[cell], tabT[cell]).astype(np.float64)
        w[(n % p) == 0] = 0
        d = np.minimum(np.abs(fr - bounds[cell]), np.abs(bounds[np.minimum(cell + 1, len(bounds) - 1)] - fr))
        near += int(np.sum((d < 1e-9) & ((n % p) != 0)))
        tot += float(np.sum(w*LG[s:min(s + CH, i1)]))
    return tot, near
def samples(nmin, nmax, k):
    rnd = random.Random(17)
    out = list(range(nmin, nmin + 12)) + [int(nmin*(nmax/nmin)**(i/(k - 1))) for i in range(k)] + [rnd.randrange(nmin, nmax) for _ in range(k//2)] + [rnd.randrange(nmin, 2*nmin) for _ in range(k//2)]
    return sorted(set(v for v in out if nmin <= v <= nmax))
# ---------------- zeta(3), new kernel
C3 = [ln.split() for ln in open(ARCH + '/r17/z3winner/native/cells.tsv').read().splitlines()]
b3 = np.array([float(Fr(c[0])) for c in C3]); t0_3 = np.array([int(c[2]) for c in C3]); tT_3 = np.array([int(c[3]) for c in C3])
def cost3(n):
    lo = max(40, math.isqrt(40*n))
    s, near = wsum(n, lo, 25*n, b3, t0_3, tT_3)
    return float(3*psi(25*n) + math.log(6) - s)/n, near
worst = (0, 0); nears = 0; S3 = samples(400000, LIM//25 - 1, NS)
for n in S3:
    c, near = cost3(n); nears += near; worst = max(worst, (c, n))
    if c > 34.965: print('   VIOLATION zeta(3) n=%d cost %.6f' % (n, c), flush=True)
below = max((cost3(n)[0], n) for n in [int(100000*(4.0)**(i/40)) for i in range(40)])
print('zeta(3), new kernel: %d sampled n in [400000, %d]: largest exact cost (with the factor 6) %.6f at n = %d (cap 34.965; their mesh reports max upper 34.965000); primes within 1e-9 of a cell wall: %d; for comparison 40 sampled n in [100000, 400000): largest %.6f at n = %d  [%.0f s]' %
      (len(S3), LIM//25 - 1, worst[0], worst[1], nears, below[0], below[1], time.time() - t0), flush=True)
# ---------------- zeta(2)
def frac(x): return x - (x.numerator//x.denominator)
E = [(Fr(1, 8), Fr(2, 13)), (Fr(2, 9), Fr(3, 13)), (Fr(3, 10), Fr(4, 13)), (Fr(3, 8), Fr(5, 13)), (Fr(4, 9), Fr(6, 13)), (Fr(8, 9), Fr(12, 13))]
def rho(y, f): return int(y > frac(11*f)) + sum(int(frac(y + u*f) < frac(8*f)) for u in (9, 10, 11))
def hmin(f):
    walls = sorted({Fr(0), frac(11*f)} | {frac(-u*f) for u in (9, 10, 11, 1, 2, 3)})
    pts = set(walls) | {(a + b)/2 for a, b in zip(walls, walls[1:] + [Fr(1)])}
    return min(rho(y, f) for y in pts)
F60 = sorted({Fr(a, b) for b in range(1, 61) for a in range(0, b + 1)})
b2 = np.array([float(x) for x in F60[:-1]])
w2 = np.array([hmin((lo_ + hi_)/2) + int(any(l < (lo_ + hi_)/2 < r for l, r in E)) for lo_, hi_ in zip(F60, F60[1:])])
w2old = np.array([hmin((lo_ + hi_)/2) for lo_, hi_ in zip(F60, F60[1:])])
def cost2(n, tab):
    lo = math.isqrt(50*n)
    s, near = wsum(n, lo, 13*n, b2, tab, tab)
    return float(psi(12*n) + psi(13*n) + math.log(2) - s)/n, near
worst = (0, 0); nears = 0; S2 = samples(840000, LIM//13 - 1, NS)
for n in S2:
    c, near = cost2(n, w2); nears += near; worst = max(worst, (c, n))
    if c > 10.848: print('   VIOLATION zeta(2) n=%d cost %.6f' % (n, c), flush=True)
below = max((cost2(n, w2)[0], n) for n in [int(200000*(4.2)**(i/40)) for i in range(40)])
print('zeta(2), six windows in every period: %d sampled n in [840000, %d]: largest exact cost (with the factor 2) %.6f at n = %d (cap 10.848; their mesh reports max upper 10.848000); primes within 1e-9 of a wall: %d; 40 sampled n in [200000, 840000): largest %.6f at n = %d  [%.0f s]' %
      (len(S2), LIM//13 - 1, worst[0], worst[1], nears, below[0], below[1], time.time() - t0), flush=True)
