# Round 17: prime masses, clearing costs and exponents for both kernels, my own accounting.
import sys, time
from fractions import Fraction as Fr
import mpmath as mp
mp.mp.dps = 40
t0 = time.time(); ARCH = sys.argv[1]
def frac(x): return x - (x.numerator//x.denominator)
def rigorous(head, tail, lcm_total, eps, T=16000, J=10**10, extra=Fr(1, 10**12)):
    """upper bound for (1/n) log(lcm product / deleted primes), n >= 2^192; head/tail = lists of (a, b, weight) on (0,1)"""
    def layers(cells):
        out = []
        for i in range(1, max(w for _, _, w in cells) + 1):
            cur = None
            for a, b, w in cells:
                if w >= i:
                    if cur and cur[1] == a: cur = (cur[0], b)
                    else:
                        if cur: out.append(cur)
                        cur = (a, b)
            if cur: out.append(cur)
        return out
    sc = 10**18; c = lcm_total*(1 + eps) + extra
    for a, b in layers(head):
        assert a > 0
        c -= (1 - eps)/a - (1 + eps)/b
    for a, b in layers(tail):
        m1 = sum(sc*a.denominator//(j*a.denominator + a.numerator) for j in range(1, T))
        m2 = sum(-(-sc*b.denominator//(j*b.denominator + b.numerator)) for j in range(1, T))
        c -= (1 - eps)*Fr(m1, sc) - (1 + eps)*Fr(m2, sc) + (b - a)*(Fr(1, T + 1) - Fr(1, J + 1)) - 2*eps*15
    return c
def ideal(head, tail, lcm_total):
    m0 = sum(w*(mp.mpf(a.denominator)/a.numerator - mp.mpf(b.denominator)/b.numerator) for a, b, w in head if w)
    m1 = sum(w*(mp.digamma(1 + mp.mpf(b.numerator)/b.denominator) - mp.digamma(1 + mp.mpf(a.numerator)/a.denominator)) for a, b, w in tail if w)
    return lcm_total - m0 - m1, m0, m1
eps = Fr(246, 10**14)
# ---------------- zeta(3)
C3 = [ln.split() for ln in open(ARCH + '/r17/z3winner/native/cells.tsv').read().splitlines()]
head3 = [(Fr(a), Fr(b), int(v0)) for a, b, v0, v1, *_ in C3]; tail3 = [(Fr(a), Fr(b), int(v1)) for a, b, v0, v1, *_ in C3]
assert all(w == 0 for a, b, w in head3 if b <= Fr(1, 25))
ci, m0, m1 = ideal(head3, tail3, 75)
c3 = rigorous(head3, tail3, 75, eps)
print('zeta(3): ideal prime mass period 0: %s, later periods: %s; ideal clearing %s; my rigorous bound (eps 2.46e-12, n >= 2^192): %.12f (claimed c <= 34.908510595529)  [%.0f s]' % (mp.nstr(m0, 14), mp.nstr(m1, 14), mp.nstr(ci, 14), float(c3), time.time() - t0), flush=True)
U = mp.mpf('87.053512862758'); H = mp.mpf('63.247508980372'); N = mp.mpf(2)**192
c3m = mp.mpf(c3.numerator)/c3.denominator
u = U + mp.log(18*N + 1)/N; z = (u + c3m)/(H - c3m)
print('   exponent (u+c)/(h-c) = %s (claimed ceiling 4.303681513442); with the ideal clearing it would be %s; prefactor: log2[((1+z) log 12 + (u+c)(N+5))/log 2] = %s (< 200)' %
      (mp.nstr(z, 15), mp.nstr((U + ci)/(H - ci), 12), mp.nstr(mp.log(((1 + z)*mp.log(12) + (u + c3m)*(N + 5))/mp.log(2), 2), 9)))
ct = mp.mpf('34.965'); st = 400000; up = U + mp.log(18*st + 1)/st; zp = (up + ct)/(H - ct); L = 2**24*mp.log(2)
print('   practical: c <= 34.965 from n = %d: exponent %s + bridge loss = %s (claimed 4.314329691); least n when q > 2^(2^24): %d (>= %d: %s)' %
      (st, mp.nstr(zp, 12), mp.nstr(zp + ((1 + zp)*mp.log(12) + 5*(ct + up))/L, 12), int(mp.ceil(L/(H - ct))), st, L/(H - ct) > st))
print('   Leibtag et al. limit for comparison 4.4197; Round 16 4.419648266699; improvement %s' % mp.nstr(mp.mpf('4.419648266699') - z, 6))
# ---------------- zeta(2)
E = [(Fr(1, 8), Fr(2, 13)), (Fr(2, 9), Fr(3, 13)), (Fr(3, 10), Fr(4, 13)), (Fr(3, 8), Fr(5, 13)), (Fr(4, 9), Fr(6, 13)), (Fr(8, 9), Fr(12, 13))]
def rho(y, f): return int(y > frac(11*f)) + sum(int(frac(y + u*f) < frac(8*f)) for u in (9, 10, 11))
def hmin(f):
    walls = sorted({Fr(0), frac(11*f)} | {frac(-u*f) for u in (9, 10, 11, 1, 2, 3)})
    pts = set(walls) | {(a + b)/2 for a, b in zip(walls, walls[1:] + [Fr(1)])}
    return min(rho(y, f) for y in pts)
F60 = sorted({Fr(a, b) for b in range(1, 61) for a in range(b + 1)})
cells2 = []
for a, b in zip(F60, F60[1:]):
    m = (a + b)/2; cells2.append((a, b, hmin(m) + int(any(l < m < r for l, r in E))))
assert all(w == 0 for a, b, w in cells2 if b <= Fr(1, 13))
head2 = cells2; tail2 = cells2
ci2, m0, m1 = ideal(head2, tail2, 25)
c2 = rigorous(head2, tail2, 25, eps)
print('zeta(2): weights h + [E] on %d Farey-60 cells (max %d); ideal mass period 0: %s, later: %s; ideal clearing %s; my rigorous bound: %.12f (claimed c <= 10.821222783833)  [%.0f s]' %
      (len(cells2), max(w for _, _, w in cells2), mp.nstr(m0, 14), mp.nstr(m1, 14), mp.nstr(ci2, 14), float(c2), time.time() - t0), flush=True)
u2 = mp.mpf('38.16873290960620'); h2 = mp.mpf('24.46784213193003')
for label, cc in (('claimed c 10.821222783833', mp.mpf('10.821222783833')), ('my rigorous c', mp.mpf(c2.numerator)/c2.denominator)):
    z2 = (u2 + cc)/(h2 - cc)
    print('   %s: exponent %s (claimed ceiling 3.589896841394); prefactor log2[((1+z) 2 + (u+c)(5 + 2^192))/.69] = %s (< 199)' % (label, mp.nstr(z2, 15), mp.nstr(mp.log(((1 + z2)*2 + (u2 + cc)*(5 + N))/mp.mpf('.69'), 2), 9)))
ct = mp.mpf('10.848'); st = 840000
zp = (u2 + ct)/(h2 - ct)
for kap in (2, 4):
    print('   practical: c <= 10.848 from n = %d: exponent %s; with bridge loss [(1+z) log %d + 5(u+c)]/(2^24 log 2): %s (claimed 3.598943); least n when q > 2^(2^24): %d' %
          (st, mp.nstr(zp, 12), kap, mp.nstr(zp + ((1 + zp)*mp.log(kap) + 5*(ct + u2))/L, 12), int(mp.ceil(L/(h2 - ct)))))
