# Round 17 zeta(3), new kernel F_n = (t-13n)_{13n}(t-15n)_{13n}(t-17n)_{13n}/[(t+2n)_{19n+1}(t+3n)_{20n+1}]:
# my own exact rows, baseline clearing, saddle constants, coefficient rate, quadrature, and a cross-check of my p-adic evaluator.
import sys, time, subprocess
from fractions import Fraction as Fr
from math import factorial as fac, lcm, prod, comb
import mpmath as mp
from r16lib import primes_upto
t0 = time.time(); NROW = int(sys.argv[1]) if len(sys.argv) > 1 else 40
ZS = (0, 2, 4); L = 13
def brute_row(n):
    zeros = [t for u in ZS for t in range(u*n + 1, (u + L)*n + 1)]
    p1 = list(range(2*n, 21*n + 1)); p2 = list(range(3*n, 23*n + 1))
    H2 = [Fr(0)]; H3 = [Fr(0)]
    for k in range(1, 25*n + 1): H2.append(H2[-1] + Fr(1, k*k)); H3.append(H3[-1] + Fr(1, k**3))
    Q = Fr(0); P = Fr(0); res = Fr(0)
    for j in sorted(set(p1) | set(p2)):
        t = -j
        num = prod(t - z for z in zeros)
        rest = prod(t + k for k in p1 if k != j)*prod(t + k for k in p2 if k != j)
        if j in p1 and j in p2:
            a = Fr(num, rest)
            b = a*(sum(Fr(1, t - z) for z in zeros) - sum(Fr(1, t + k) for k in p1 if k != j) - sum(Fr(1, t + k) for k in p2 if k != j))
        else: a = Fr(0); b = Fr(num, rest)
        Q += a; P += a*H3[j + 2*n] + b*H2[j + 2*n]/2; res += b
    assert res == 0
    return Q, P
def row(n, eta=None, want_parts=False):
    """C_n-normalised row: returns (A_n, B_n) with A = C Q, B = C P, exact"""
    eta = 2*n if eta is None else eta
    H1 = [Fr(0)]; H2 = [Fr(0)]; H3 = [Fr(0)]
    for k in range(1, 40*n + 2):
        H1.append(H1[-1] + Fr(1, k)); H2.append(H2[-1] + Fr(1, k*k)); H3.append(H3[-1] + Fr(1, k**3))
    A = Fr(0); B = Fr(0); res = Fr(0); parts = []
    for j in range(2*n, 23*n + 1):
        base = prod(comb(j + (L + u)*n, L*n) for u in ZS)
        if 3*n <= j <= 21*n:
            a = Fr(base*comb(19*n, j - 2*n)*comb(20*n, j - 3*n))
            b = a*(sum(H1[j + u*n] - H1[j + (L + u)*n] for u in ZS) + H1[j - 2*n] - H1[21*n - j] + H1[j - 3*n] - H1[23*n - j])
        elif j < 3*n:
            a = Fr(0); b = Fr((-1)**(j + n)*base*comb(19*n, j - 2*n)*fac(20*n)*fac(3*n - j - 1), fac(23*n - j))
        else:
            a = Fr(0); b = Fr(-(-1)**(j + n)*base*comb(20*n, j - 3*n)*fac(19*n)*fac(j - 21*n - 1), fac(j - 2*n))
        A += a; B += a*H3[j + eta] + b*H2[j + eta]/2; res += b
        if want_parts: parts.append((j, a, b))
    assert res == 0
    return (A, B, parts) if want_parts else (A, B)
for n in (1, 2):
    Q, P = brute_row(n); C = Fr(fac(19*n)*fac(20*n), fac(13*n)**3)
    assert (C*Q, C*P) == row(n)
    assert row(n, 15*n) == row(n) and row(n, 9*n) == row(n) and row(n, 2*n - 1) != row(n) and row(n, 15*n + 1) != row(n)
print('exact rows: brute-force partial fractions of C_n F_n equal my closed forms at n = 1, 2; the row is the same for eta = 2n, 9n, 15n and changes at eta = 2n-1 and 15n+1  [%.0f s]' % (time.time() - t0), flush=True)
# ---------- saddle
mp.mp.dps = 40
co = [810, -4470, -178185, 1601145]
import sympy as sp
v = sp.symbols('v')
assert sp.expand(v*(v - 2)*(v - 4)*(v + 2)*(v + 3) - (v - 13)*(v - 15)*(v - 17)*(v + 21)*(v + 23) - sum(c*v**(3 - i) for i, c in enumerate(co))) == 0
tau = [r for r in mp.polyroots(co, maxsteps=400, extraprec=400) if mp.im(r) > 0][0]
RS = (13, 15, 17)
def F(t): return (sum((t - e)*mp.log(t - e) for e in ZS) + sum((s - t)*mp.log(s - t) for s in RS) + (t + 2)*mp.log(t + 2) + (t + 3)*mp.log(t + 3) - (t + 21)*mp.log(t + 21) - (t + 23)*mp.log(t + 23)
                  + 19*mp.log(19) + 20*mp.log(20) - 39*mp.log(13) - 1j*mp.pi*t)
def F1(t): return sum(mp.log(t - e) for e in ZS) - sum(mp.log(s - t) for s in RS) + mp.log(t + 2) + mp.log(t + 3) - mp.log(t + 21) - mp.log(t + 23) - 1j*mp.pi
def F2(t): return sum(1/(t - e) for e in ZS) + sum(1/(s - t) for s in RS) + 1/(t + 2) + 1/(t + 3) - 1/(t + 21) - 1/(t + 23)
def F3(t): return -sum(1/(t - e)**2 for e in ZS) + sum(1/(s - t)**2 for s in RS) - 1/(t + 2)**2 - 1/(t + 3)**2 + 1/(t + 21)**2 + 1/(t + 23)**2
def logA(t): return (mp.log(mp.mpf(380)/2197)/2 - sum(mp.log(t - e) for e in ZS)/2 + sum(mp.log(s - t) for s in RS)/2 - (mp.log(t + 2) + mp.log(t + 3) + mp.log(t + 21) + mp.log(t + 23))/2)
def dlogA(t): return -sum(1/(t - e) for e in ZS)/2 - sum(1/(s - t) for s in RS)/2 - (1/(t + 2) + 1/(t + 3) + 1/(t + 21) + 1/(t + 23))/2
Fs = F(tau); C2 = F2(tau); sig = mp.re(tau); eta_ = mp.im(tau)
ys = [mp.mpf(i)/50 for i in range(-25000, 25001)]
print('cubic identity checked; tau* = %s; |F\'(tau*)| = %s; Re F* = %s (claimed in (-63.247508980373, -63.247508980372)); Re C = %s (> .86), |C| = %s (< .91); log|A*| = %s (in (-8,-7))' %
      (mp.nstr(tau, 15), mp.nstr(abs(F1(tau)), 3), mp.nstr(mp.re(Fs), 19), mp.nstr(mp.re(C2), 9), mp.nstr(abs(C2), 9), mp.nstr(mp.re(logA(tau)), 9)))
print('   on the vertical (|y| <= 500): sup |F\'\'\'| = %s (claimed < .34 via sum 1/x^2 = .3356); sup |(log A)\'| = %s (claimed < .71 via sum 1/(2x) = .70382); min Re F\'\' = %s (> 0); min Re F\'\' on |y - eta| <= 1/2: %s (> .69)' %
      (mp.nstr(max(abs(F3(mp.mpc(sig, y))) for y in ys), 6), mp.nstr(max(abs(dlogA(mp.mpc(sig, y))) for y in ys), 6), mp.nstr(min(mp.re(F2(mp.mpc(sig, y))) for y in ys), 4),
       mp.nstr(min(mp.re(F2(mp.mpc(sig, eta_ + mp.mpf(i)/200))) for i in range(-100, 101)), 6)))
xs = [sig - e for e in ZS] + [s - sig for s in RS] + [sig + 2, sig + 3, sig + 21, sig + 23]
print('   real parts of the ten gamma arguments: %s (all in (2,34)); sum 1/x^2 = %s, sum 1/(2x) = %s' % ([mp.nstr(x, 5) for x in xs], mp.nstr(sum(1/x**2 for x in xs), 9), mp.nstr(sum(1/(2*x) for x in xs), 9)))
step = 2*mp.im(Fs) + 20*mp.pi
print('   Im F* = %s; step 2 Im F* + 20 pi = %s (claimed in (-2.84,-2.80)); cyclic gaps %s, %s, %s (all < 2.84); cos(1.42) = %s; sqrt(2 pi/.91) cos(1.42) = %s (> .12); Gaussian error 3.2/sqrt(1000) + 4.3/1000 + .001 = %.4f (< .12)' %
      (mp.nstr(mp.im(Fs), 12), mp.nstr(step, 10), mp.nstr(abs(step), 7), mp.nstr(abs(step), 7), mp.nstr(2*mp.pi - 2*abs(step), 7), mp.nstr(mp.cos(1.42), 6), mp.nstr(mp.sqrt(2*mp.pi/.91)*mp.cos(1.42), 6), 3.2/1000**.5 + 4.3/1000 + .001))
print('   Gaussian constants: 1.5 int exp(-.4u^2)(.71|u| + .34|u|^3/6) du = %s (claimed < 3.2); 1.5 sqrt(pi/.4) = %s (< 4.3)' %
      (mp.nstr(1.5*mp.quad(lambda u: mp.exp(-.4*u*u)*(.71*abs(u) + .34*abs(u)**3/6), [-mp.inf, 0, mp.inf]), 6), mp.nstr(1.5*mp.sqrt(mp.pi/.4), 6)))
# ---------- coefficient rate
f_ = lambda w: w*mp.log(w) if w > 0 else mp.mpf(0)
G = lambda t: f_(19) + f_(20) - 3*f_(13) + sum(f_(t + s) for s in RS) - sum(f_(t + e) for e in ZS) - f_(t - 2) - f_(t - 3) - f_(21 - t) - f_(23 - t)
lo, hi = mp.mpf(3), mp.mpf(21)
for _ in range(300):
    m1, m2 = lo + (hi - lo)/3, hi - (hi - lo)/3
    if G(m1) > G(m2): hi = m2
    else: lo = m1
print('coefficient rate: max of G on [3,21] = %s at v = %s (claimed bound 87.053512862758)' % (mp.nstr(G((lo + hi)/2), 16), mp.nstr((lo + hi)/2, 10)), flush=True)
# ---------- exact rows: integrality, sizes, saddle prediction, valuations vs my p-adic evaluator
pairs = []; exact = {}; ratios = []; okint = 0; okterm = 0
for n in range(1, NROW + 1):
    A, B, parts = row(n, want_parts=True)
    d = lcm(*range(1, 25*n + 1))
    X = 2*d**3*A; Y = 2*d**3*B
    okint += (X.denominator == 1 and Y.denominator == 1)
    okterm += all(a.denominator == 1 and (d*b).denominator == 1 for j, a, b in parts)
    assert A > 0 and 18*n + 1 >= 1
    for p in primes_upto(25*n):
        if p > 40 and p*p > 40*n and n % p:
            va = 0; t_ = int(X)
            while t_ % p == 0: t_ //= p; va += 1
            vb = 0; t_ = int(Y)
            while t_ % p == 0: t_ //= p; vb += 1
            exact[(n, p)] = (va, vb); pairs.append((n, p))
    mp.mp.dps = int((87.1 + 63.3)*n/2.302) + 60
    Un = A*mp.zeta(3) - mp.mpf(B.numerator)/B.denominator
    pred = mp.sqrt(2*mp.pi)*mp.mpf(n)**-1.5*mp.im(mp.exp(logA(tau) + n*Fs)*mp.sqrt(2*mp.pi/(n*C2)))
    ratios.append((n, mp.nstr(abs(Un/pred), 7), mp.nstr(mp.log(abs(Un))/n, 10), mp.nstr(mp.log(A)/n, 10), '+' if Un > 0 else '-'))
    if n % 10 == 0: print('   rows n <= %d  [%.0f s]' % (n, time.time() - t0), flush=True)
print('exact rows n = 1..%d: 2 d_{25n}^3 (A_n, B_n) integral in %d rows; every C A_j integral and every d C B_j integral in %d rows; A_n > 0 always' % (NROW, okint, okterm))
print('|U_n| exact / saddle prediction, log|U_n|/n (limit -63.2475), log A_n/n (bound 87.0535), sign of U_n:')
for r in ratios:
    if r[0] <= 6 or r[0] % 5 == 0 or r[0] == NROW: print('   n=%d: %s  %s  %s  %s' % r)
out = subprocess.run(['./z3padic', '6', '2'], input=''.join('%d %d\n' % pr for pr in pairs), text=True, capture_output=True, check=True).stdout.split()
got = {(int(out[i]), int(out[i + 1])): (int(out[i + 2]), int(out[i + 3])) for i in range(0, len(out), 4)}
bad = [(k, exact[k], got[k]) for k in pairs if (min(exact[k][0], 6 + 3), min(exact[k][1], 6)) != got[k]]
print('my p-adic evaluator versus exact rows at all %d eligible (n,p) with n <= %d: %d disagreements %s' % (len(pairs), NROW, len(bad), bad[:5]))
print('   (3,43) exact cleared valuations: %s' % (exact.get((3, 43)),))
