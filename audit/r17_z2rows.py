# Round 17, zeta(2): the row (A, B) defined from R(s) = (-1)^N N! F(s)/prod(s-j), my own implementation, compared with my Round 16
# Barnes row; eta-independence; baseline clearing by lcm(1..12n) lcm(1..13n) at every prime; the claimed exponent h + [f in E]
# for every prime p > sqrt(50n), p <= 13n, on exact rows.
import sys, time
from fractions import Fraction as Fr
from math import comb, lcm, factorial
from flint import fmpq_poly, fmpq
from r16lib import first_row, primes_upto
t0 = time.time(); NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 150
E = [(Fr(1, 8), Fr(2, 13)), (Fr(2, 9), Fr(3, 13)), (Fr(3, 10), Fr(4, 13)), (Fr(3, 8), Fr(5, 13)), (Fr(4, 9), Fr(6, 13)), (Fr(8, 9), Fr(12, 13))]
def frac(x): return x - (x.numerator//x.denominator)
def rho(y, f): return int(y > frac(11*f)) + sum(int(frac(y + u*f) < frac(8*f)) for u in (9, 10, 11))
def hmin(f):
    walls = sorted({Fr(0), frac(11*f)} | {frac(-u*f) for u in (9, 10, 11, 1, 2, 3)})
    pts = set(walls)
    for a, b in zip(walls, walls[1:] + [Fr(1)]): pts.add((a + b)/2)
    return min(rho(y, f) for y in pts)
def vp(x, p):
    x = Fr(x); e = 0; nu, de = x.numerator, x.denominator
    if nu == 0: return 10**9
    while nu % p == 0: nu //= p; e += 1
    while de % p == 0: de //= p; e -= 1
    return e
# ---- (1) direct definition for small n
def direct_row(n, eta):
    N = 11*n; x = fmpq_poly([0, 1])
    def binpoly(shift, L):                     # binom(s + shift, L) as a polynomial in s
        P = fmpq_poly([1])
        for i in range(L): P *= (x + shift - i)
        return P/fmpq(factorial(L))
    F = binpoly(9*n, 8*n)*binpoly(10*n, 8*n)*binpoly(11*n, 8*n)
    den = fmpq_poly([1])
    for j in range(N + 1): den *= (x - j)
    num = F*fmpq((-1)**N*factorial(N))
    W, rem = divmod(num, den)                  # R = W + rem/den ; residues c_j from rem
    c = [Fr(int(F(fmpq(j)).p), int(F(fmpq(j)).q))*(-1)**j*comb(N, j) for j in range(N + 1)]
    dden = den.derivative()
    assert all(Fr(int(rem(fmpq(j)).p), int(rem(fmpq(j)).q))/Fr(int(dden(fmpq(j)).p), int(dden(fmpq(j)).q)) == c[j] for j in range(N + 1))
    d = 13*n - 1; assert W.degree() <= d
    vals = [Fr(int(W(fmpq(-eta + i)).p), int(W(fmpq(-eta + i)).q)) for i in range(d + 1)]
    J = Fr(0); cur = vals[:]
    for v in range(d + 1):
        J += Fr((-1)**v, v + 1)*cur[0]
        cur = [cur[i + 1] - cur[i] for i in range(len(cur) - 1)]
    H2 = [Fr(0)]
    for i in range(1, N + eta + 1): H2.append(H2[-1] + Fr(1, i*i))
    return sum(c), sum(cj*H2[j + eta] for j, cj in enumerate(c)) + J
for n in (1, 2, 3):
    rows = [direct_row(n, eta) for eta in (2*n, 2*n + 1, 5*n, 9*n)]
    q, r = first_row(n, (10, 9, 8, 11), (2, 1, 0, 22))
    A, B = rows[0]
    out = [direct_row(n, eta) == rows[0] for eta in (2*n - 1, 9*n + 1)]
    print('n=%d: (A,B) from the Round 17 definition is the same for eta = 2n, 2n+1, 5n, 9n: %s; equals my Round 16 Barnes row up to sign: A = %+d q, B = %+d r; outside the window (eta = 2n-1, 9n+1) the value changes: %s  [%.0f s]' %
          (n, all(rw == rows[0] for rw in rows), (1 if A == q else (-1 if A == -q else 0)), (1 if B == r else (-1 if B == -r else 0)), [not o for o in out], time.time() - t0), flush=True)
# ---- (2) exact rows: baseline clearing and the claimed exponents
tests = viol = tight = 0; base_fail = 0; stat = {}; wit = {}
for n in range(1, NMAX + 1):
    q, r = first_row(n, (10, 9, 8, 11), (2, 1, 0, 22))
    L1 = lcm(*range(1, 12*n + 1)); L2 = lcm(*range(1, 13*n + 1))
    QA = L1*L2*q; QB = L1*L2*r
    if QA.denominator != 1 or QB.denominator != 1: base_fail += 1; print('BASELINE FAIL n=%d' % n)
    QA = int(QA); QB = int(QB)
    for p in primes_upto(13*n):
        if p*p <= 50*n: continue
        f = Fr(n % p, p); h = hmin(f); inE = any(a < f < b for a, b in E)
        va, vb = vp(QA, p), vp(QB, p); pred = h + int(inE); per = n//p
        tests += 1; key = (min(per, 2), inE); s = stat.setdefault(key, [0, 0, 0]); s[0] += 1
        if min(va, vb) < pred: viol += 1; s[1] += 1; print('VIOLATION n=%d p=%d f=%s h=%d E=%s valuations (%d,%d)' % (n, p, f, h, inE, va, vb), flush=True)
        if min(va, vb) == pred: tight += 1; s[2] += 1
        if (n, p) in ((82, 67), (95, 73), (98, 71), (115, 79)): wit[(n, p)] = (h, inE, va, vb)
    if n % 25 == 0: print('   n <= %d: tests %d, violations %d, attained %d, baseline failures %d  [%.0f s]' % (n, tests, viol, tight, base_fail, time.time() - t0), flush=True)
print('exact rows n = 1..%d: lcm(1..12n) lcm(1..13n) (A,B) integral in all but %d rows (no extra factor 2 used); primes p > sqrt(50n), p <= 13n: %d tests, %d violations of v_p >= h + [f in E], bound attained in %d' % (NMAX, base_fail, tests, viol, tight))
for key in sorted(stat): print('   period %s%s, f in E: %s -> tests %d, violations %d, attained %d' % (key[0], '+' if key[0] == 2 else '', key[1], *stat[key]))
print('witnesses (n,p) -> (h, in E, cleared valuations A, B): %s' % wit)
