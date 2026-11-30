# Round 17 zeta(2): deep-period tests of the divisor h + [f in E] with my own p-adic evaluator (z2padic), validated against exact rows.
import sys, subprocess, time, random
from fractions import Fraction as Fr
from math import lcm
from r16lib import first_row, vp, primes_upto
t0 = time.time(); ARCH = sys.argv[1]; PLO, PHI, PER = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
def frac(x): return x - (x.numerator//x.denominator)
E = [(Fr(1, 8), Fr(2, 13)), (Fr(2, 9), Fr(3, 13)), (Fr(3, 10), Fr(4, 13)), (Fr(3, 8), Fr(5, 13)), (Fr(4, 9), Fr(6, 13)), (Fr(8, 9), Fr(12, 13))]
def rho(y, f): return int(y > frac(11*f)) + sum(int(frac(y + u*f) < frac(8*f)) for u in (9, 10, 11))
def hmin(f):
    walls = sorted({Fr(0), frac(11*f)} | {frac(-u*f) for u in (9, 10, 11, 1, 2, 3)})
    pts = set(walls) | {(a + b)/2 for a, b in zip(walls, walls[1:] + [Fr(1)])}
    return min(rho(y, f) for y in pts)
def padic(pairs, mm=6):
    out = subprocess.run(['./z2padic', str(mm), '2'], input=''.join('%d %d\n' % pr for pr in pairs), text=True, capture_output=True, check=True).stdout.split('\n')
    res = {}
    for o in out:
        if o.strip():
            n, p, a, b = map(int, o.split()); res[(n, p)] = (a, b)
    return res
def cleared(n, p, a, b):
    k = int(p <= 12*n) + int(p <= 13*n)
    return a + k, b - 2 + k
PR = primes_upto(max(PHI, 800))
# (1) validation against exact rows, all eligible pairs n <= 45
pairs = [(n, p) for n in range(1, 46) for p in PR if p*p > 50*n and p <= 13*n]
res = padic(pairs); bad = 0
for n in range(1, 46):
    A, B = first_row(n, (10, 9, 8, 11), (2, 1, 0, 22))
    for p in PR:
        if p*p > 50*n and p <= 13*n:
            a, b = res[(n, p)]
            ea = vp(A.numerator, p) - vp(A.denominator, p); eb = vp(B.numerator, p) - vp(B.denominator, p) + 2
            bad += (min(ea, 6), min(eb, 6)) != (a, b)
print('validation: my p-adic evaluator vs my exact rows on all %d eligible (n,p), n <= 45: disagreements %d  [%.0f s]' % (len(pairs), bad, time.time() - t0), flush=True)
# (2) the archive's 183 witnesses
L = [ln.split() for ln in open(ARCH + '/r17/z2base/local_sharpness.tsv').read().splitlines()]
res = padic([(int(l[3]), int(l[4])) for l in L]); bad = 0; inE = 0
for j, lo, hi, n, p, ex, a_, b_ in L:
    j, n, p, ex = int(j), int(n), int(p), int(ex); f = frac(Fr(n, p)); e = any(l < f < r for l, r in E); inE += e
    ca, cb = cleared(n, p, *res[(n, p)])
    bad += not (p*p > 50*n and n % p and j + Fr(lo) < Fr(n, p) < j + Fr(hi) and ex == hmin(f) + e and (min(ca, cb) == ex if p <= 13*n else True))
print('archive local_sharpness.tsv: %d rows, %d inside E, max n %d: inside the stated cell, expected = my h + [E], exact minimum cleared valuation = expected: failures %d  [%.0f s]' %
      (len(L), inE, max(int(l[3]) for l in L), bad, time.time() - t0), flush=True)
# (3) deep periods
random.seed(17)
pairs = []
for p in PR:
    if PLO < p <= PHI:
        ns = [n for n in range(2*p + 1, (p*p - 1)//50 + 1) if n % p]
        ine = [n for n in ns if any(l < frac(Fr(n, p)) < r for l, r in E)]
        out = [n for n in ns if n not in set(ine)]
        pairs += [(n, p) for n in random.sample(ine, min(PER, len(ine)))] + [(n, p) for n in random.sample(out, min(max(PER//2, 1), len(out)))]
res = padic(pairs)
stat = {}; viol = 0
for (n, p) in pairs:
    f = frac(Fr(n, p)); e = any(l < f < r for l, r in E); h = hmin(f); ca, cb = cleared(n, p, *res[(n, p)])
    key = (n//p, e); s = stat.setdefault(key, [0, 0]); s[0] += 1; s[1] += (min(ca, cb) == h + e)
    viol += min(ca, cb) < h + e
print('deep periods: %d sampled (n,p), %d < p <= %d, n >= 2p, p^2 > 50n (largest n %d, largest period %d): violations of v >= h + [E]: %d  [%.0f s]' %
      (len(pairs), PLO, PHI, max(n for n, p in pairs), max(n//p for n, p in pairs), viol, time.time() - t0))
for key in sorted(stat): print('   period %d, %s: %d tests, attained in %d' % (key[0], 'inside E' if key[1] else 'outside E', stat[key][0], stat[key][1]))
