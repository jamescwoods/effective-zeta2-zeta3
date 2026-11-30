# Round 18 (d): my own census of the six-shell valuations for n <= 280 (first period), with my p-adic evaluator z2padic
# (validated against exact rows in Round 17), and my own exact gap masses via the digamma function.
import sys, subprocess, time
from fractions import Fraction as Fr
from flint import arb, ctx, fmpz
from r16lib import primes_upto
ctx.prec = 200
t0 = time.time(); NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 280
def A(q): return arb(fmpz(q.numerator))/arb(fmpz(q.denominator))
def frac(x): return x - (x.numerator//x.denominator)
E = [(Fr(1, 8), Fr(2, 13)), (Fr(2, 9), Fr(3, 13)), (Fr(3, 10), Fr(4, 13)), (Fr(3, 8), Fr(5, 13)), (Fr(4, 9), Fr(6, 13)), (Fr(8, 9), Fr(12, 13))]
def rho(y, f): return int(y > frac(11*f)) + sum(int(frac(y + u*f) < frac(8*f)) for u in (9, 10, 11))
def hmin(f):
    walls = sorted({Fr(0), frac(11*f)} | {frac(-u*f) for u in (9, 10, 11, 1, 2, 3)})
    pts = set(walls) | {(a + b)/2 for a, b in zip(walls, walls[1:] + [Fr(1)])}
    return min(rho(y, f) for y in pts)
PR = primes_upto(8*NMAX)
pairs = [(n, p) for n in range(1, NMAX + 1) for p in PR if n < p < 8*n and p*p > 50*n and any(l < Fr(n, p) < r for l, r in E)]
print('pairs: %d (claimed 10,877)' % len(pairs), flush=True)
def runp(prs, mm):
    return subprocess.run(['./z2padic', str(mm), '2'], input=''.join('%d %d\n' % pr for pr in prs), text=True, capture_output=True, check=True).stdout.split('\n')[:len(prs)]
small = [pr for pr in pairs if pr[1] <= 1300]; large = [pr for pr in pairs if pr[1] > 1300]
res_ = dict(zip(small, runp(small, 6))); res_.update(dict(zip(large, runp(large, 5))))
out = [res_[pr] for pr in pairs]
capped = sum(1 for pr in pairs if int(res_[pr].split()[3]) >= (6 if pr[1] <= 1300 else 5))
print('pairs with p <= 1300 (mod p^6): %d; p > 1300 (mod p^5): %d; results at the precision cap: %d' % (len(small), len(large), capped), flush=True)
hist = {}; forb = [set() for _ in E]; bonus = []
for (n, p), o in zip(pairs, out):
    nn, pp, va, vb = map(int, o.split()); assert (nn, pp) == (n, p)
    f = Fr(n, p); old = hmin(f) + 1
    ca, cb = va + 2, vb                      # cleared valuations: v_p(D_n A), v_p(D_n B), D_n = l(12n) l(13n) has p^2 for p < 8n
    extra = min(ca, cb) - old
    hist[extra] = hist.get(extra, 0) + 1
    j = next(j for j, (l, r) in enumerate(E) if l < f < r)
    if extra == 0: forb[j].add(f)
    else: bonus.append((n, p, old, ca, cb))
print('histogram of (actual minimum valuation) - (Round 17 guarantee): %s (claimed {0: 10855, 1: 22}); forbidden fractions per shell: %s (claimed [8147, 974, 502, 417, 534, 281])  [%.0f s]' %
      (sorted(hist.items()), [len(s) for s in forb], time.time() - t0), flush=True)
print('surplus cases (n, p, guarantee, v(A), v(B)): %s' % bonus)
gaps = []
for (l, r), s in zip(E, forb):
    pts = sorted([l, r] + list(s))
    for a, b in zip(pts, pts[1:]): gaps.append(((A(b).digamma() - A(a).digamma()), a, b))
gaps.sort(key=lambda g: -float(g[0].mid()))
cum = arb(0); res = {}
for k, (m, a, b) in enumerate(gaps, 1):
    cum += m
    if k in (1, 10, 50, 90, 99, 100, 336, 337): res[k] = cum
h = A(Fr('24.46784213193003')); u = A(Fr('38.16873290960620'))
ideal = 25 - sum(w*(A(b).digamma() - A(a).digamma()) for a, b, w in
                 [(a, b, hmin((a + b)/2) + int(any(l < (a + b)/2 < r for l, r in E))) for a, b in zip(*(lambda F: (F, F[1:]))(sorted({Fr(x, y) for y in range(1, 61) for x in range(y + 1)})))] if w and a > 0)
need = {T: ideal - (h - (h + u)/A(Fr(T))) for T in ('4.55', '4.50')}
print('exact old ideal cost %s (their enclosure [10.82122264951689, 10.82122289665637]); savings needed: 4.55 -> %s (their lower bound 0.119660746), 4.50 -> %s (0.272619415)' %
      (ideal.str(16, radius=False), need['4.55'].str(12, radius=False), need['4.50'].str(12, radius=False)))
print('gaps: %d; largest gap %s = (%s, %s)' % (len(gaps), gaps[0][0].str(12, radius=False), gaps[0][1], gaps[0][2]))
for k in sorted(res): print('   exact mass of the %d largest gaps: %s' % (k, res[k].str(12, radius=False)))
print('   99 gaps: %s < 0.119430671 (claimed bound): %s, and < needed %s: %s; 100 gaps below needed: %s' % (res[99].str(12, radius=False), res[99] < A(Fr('0.119430671')), need['4.55'].str(10, radius=False), res[99] < need['4.55'], res[100] < need['4.55']))
print('   336 gaps: %s < 0.272341625: %s, and < needed %s: %s; 337 gaps below needed: %s  [%.0f s]' % (res[336].str(12, radius=False), res[336] < A(Fr('0.272341625')), need['4.50'].str(10, radius=False), res[336] < need['4.50'], res[337] < need['4.50'], time.time() - t0))
