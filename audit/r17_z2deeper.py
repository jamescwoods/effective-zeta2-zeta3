# Round 17 zeta(2): a few very deep periods (7..10) inside E with my p-adic evaluator.
import subprocess, random, time, sys
from fractions import Fraction as Fr
t0 = time.time()
def frac(x): return x - (x.numerator//x.denominator)
E = [(Fr(1, 8), Fr(2, 13)), (Fr(2, 9), Fr(3, 13)), (Fr(3, 10), Fr(4, 13)), (Fr(3, 8), Fr(5, 13)), (Fr(4, 9), Fr(6, 13)), (Fr(8, 9), Fr(12, 13))]
def rho(y, f): return int(y > frac(11*f)) + sum(int(frac(y + u*f) < frac(8*f)) for u in (9, 10, 11))
def hmin(f):
    walls = sorted({Fr(0), frac(11*f)} | {frac(-u*f) for u in (9, 10, 11, 1, 2, 3)})
    pts = set(walls) | {(a + b)/2 for a, b in zip(walls, walls[1:] + [Fr(1)])}
    return min(rho(y, f) for y in pts)
random.seed(170)
pairs = []
for p in (383, 419, 457, 491, 521):
    top = (p*p - 1)//50
    for (l, r) in E:
        cand = [n for n in range(top - 2*p, top + 1) if n % p and l < frac(Fr(n, p)) < r]
        if cand: pairs.append((random.choice(cand), p))
print('pairs:', pairs, flush=True)
viol = 0; att = 0
for n, p in pairs:
    o = subprocess.run(['./z2padic', '6', '2'], input='%d %d\n' % (n, p), text=True, capture_output=True, check=True).stdout.split()
    a, b = int(o[2]) + 2, int(o[3]); f = frac(Fr(n, p)); h = hmin(f)
    viol += min(a, b) < h + 1; att += min(a, b) == h + 1
    print('   n = %d, p = %d, period %d, f = %.4f: h = %d, cleared valuations (%d, %d), claimed >= %d  [%.0f s]' % (n, p, n//p, float(f), h, a, b, h + 1, time.time() - t0), flush=True)
print('deep E tests: %d pairs, periods %d..%d: violations %d, attained %d' % (len(pairs), min(n//p for n, p in pairs), max(n//p for n, p in pairs), viol, att))
