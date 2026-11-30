# Round 17: check the archive's witness tables against my own evaluators (their numbers are read as data only).
import sys, subprocess, time
from fractions import Fraction as Fr
from math import lcm
from r16lib import first_row, vp
t0 = time.time(); ARCH = sys.argv[1]
def frac(x): return x - (x.numerator//x.denominator)
E = [(Fr(1, 8), Fr(2, 13)), (Fr(2, 9), Fr(3, 13)), (Fr(3, 10), Fr(4, 13)), (Fr(3, 8), Fr(5, 13)), (Fr(4, 9), Fr(6, 13)), (Fr(8, 9), Fr(12, 13))]
def rho(y, f): return int(y > frac(11*f)) + sum(int(frac(y + u*f) < frac(8*f)) for u in (9, 10, 11))
def hmin(f):
    walls = sorted({Fr(0), frac(11*f)} | {frac(-u*f) for u in (9, 10, 11, 1, 2, 3)})
    pts = set(walls) | {(a + b)/2 for a, b in zip(walls, walls[1:] + [Fr(1)])}
    return min(rho(y, f) for y in pts)
# ---- zeta(3) witnesses
C3 = [ln.split() for ln in open(ARCH + '/r17/z3winner/native/cells.tsv').read().splitlines()]
cells = [(Fr(a), Fr(b), int(v0), int(v1)) for a, b, v0, v1, *_ in C3]
W = [ln.split('\t') for ln in open(ARCH + '/r17/z3winner/witness/witnesses.tsv').read().splitlines()[1:]]
inp = ''.join('%s %s\n' % (w[4], w[5]) for w in W)
out = subprocess.run(['./z3padic', '6', '2'], input=inp, capture_output=True, text=True).stdout.split('\n')
bad = 0; seen = set(); per = {0: 0, 1: 0, 2: 0}
for w, o in zip(W, out):
    j, lo, hi, g, n, p = int(w[0]), Fr(w[1]), Fr(w[2]), int(w[3]), int(w[4]), int(w[5])
    nn, pp, vq, vpp = map(int, o.split())
    assert (nn, pp) == (n, p)
    x = Fr(n, p); cell = [c for c in cells if c[0] < frac(x) < c[1]]
    ok = (len(cell) == 1 and cell[0][:2] == (lo, hi) and x.numerator//x.denominator == j and p > 40 and p*p > 40*n and n % p and p <= 25*n
          and all(p % q for q in range(2, int(p**.5) + 1)) and g == (cell[0][2] if j == 0 else cell[0][3]) and min(vq, vpp) == g)
    bad += not ok; seen.add((j, lo, hi)); per[j] += 1
print('zeta(3) witnesses.tsv: %d rows (%s by period), %d distinct cell-period pairs, %d distinct n, max n %d, max p %d: eligible, inside the stated cell, g = table weight and my p-adic minimum valuation = g exactly: failures %d  [%.0f s]' %
      (len(W), per, len(seen), len({w[4] for w in W}), max(int(w[4]) for w in W), max(int(w[5]) for w in W), bad, time.time() - t0), flush=True)
X = [ln.split('\t') for ln in open(ARCH + '/r17/z3winner/witness/exterior.tsv').read().splitlines()[1:]]
out = subprocess.run(['./z3padic', '6', '2'], input=''.join('%s %s\n' % (w[2], w[3]) for w in X), capture_output=True, text=True).stdout.split('\n')
bad = 0
for w, o in zip(X, out):
    lo, hi, n, p = Fr(w[0]), Fr(w[1]), int(w[2]), int(w[3]); vq = int(o.split()[2])
    bad += not (lo < Fr(n, p) < hi and hi <= Fr(1, 25) and p > 25*n and vq == 3)
missing = [(c[0], c[1]) for c in cells if (0, c[0], c[1]) not in seen]
print('   exterior.tsv: %d rows, all with p > 25n in cells below 1/25 and C*Q a p-unit: failures %d; cells without a period-0 witness: %d, all below 1/25: %s' %
      (len(X), bad, len(missing), all(b <= Fr(1, 25) for a, b in missing)))
# ---- zeta(2) witnesses
L = [ln.split() for ln in open(ARCH + '/r17/z2base/local_sharpness.tsv').read().splitlines()]
rows = {}; bad = 0; inE = 0; per = {0: 0, 1: 0}
for j, lo, hi, n, p, ex, a, b in L:
    j, n, p, ex = int(j), int(n), int(p), int(ex); lo, hi = Fr(lo), Fr(hi)
    if n not in rows:
        A, B = first_row(n, (10, 9, 8, 11), (2, 1, 0, 22)); D = lcm(*range(1, 12*n + 1))*lcm(*range(1, 13*n + 1)); rows[n] = (A*D, B*D)
    A, B = rows[n]; assert A.denominator == 1 and B.denominator == 1
    f = frac(Fr(n, p)); e = any(l < f < r for l, r in E); inE += e; per[j] += 1
    got = min(vp(A.numerator, p), vp(B.numerator, p))
    ok = (p*p > 50*n and n % p and j + lo < Fr(n, p) < j + hi and ex == hmin(f) + e and (got == ex if p <= 13*n else True))
    bad += not ok
print('zeta(2) local_sharpness.tsv: %d rows (%s by period), %d inside E, max n %d: p^2 > 50n, n/p in the stated cell, expected = my h + [E], and exact cleared valuation of my own row = expected: failures %d  [%.0f s]' %
      (len(L), per, inE, max(int(l[3]) for l in L), bad, time.time() - t0), flush=True)
big = [(int(l[3]), int(l[4])) for l in L if int(l[4]) > 13*int(l[3])]
print('   rows with p > 13n (no deletion claimed there): %d' % len(big))
