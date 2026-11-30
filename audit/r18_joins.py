# Round 18 (b), (c): my own recomputation of the polynomial prefactor constants, the two optimal-prefactor joins and the pi^2 corollary.
import time
from fractions import Fraction as Fr
from math import isqrt
from flint import arb, ctx, fmpz
ctx.prec = 300
t0 = time.time()
def A(q):
    q = Fr(q); return arb(fmpz(q.numerator))/arb(fmpz(q.denominator))
def up(x, d=15): return x.upper().str(d, radius=False)
def lo(x, d=15): return x.lower().str(d, radius=False)
PI = arb.pi(); L = 2**24*arb(2).log()
z2 = PI*PI/6; z3 = arb(3).zeta()
# ------------------------------------------------ zeta(2)
d = Fr('16.77620639524419'); h = A('24.46784213193003'); c = A('10.848')
ps = [(i, Fr(8)/(i + d)) for i in (9, 10, 11)]
zs = [p/(1 - p) for i, p in ps]
T = Fr(1)
for z in zs: T *= (1 + z)
logG = 11*A(T - 1).log() + sum(i*A(1 + z).log() - 8*A(z).log() for (i, p), z in zip(ps, zs))
u = A('38.168732909607')
a0 = arb(1)
for i, p in ps: a0 *= (PI/(8*i*A(p)*(1 - A(p)))).sqrt()
print('zeta(2): log G(z) at the rational point = %s (bound used u = 38.168732909607: %s); product of the three Fourier-Gauss factors = %s (a0 = 0.082: %s)' % (up(logG, 17), logG < u, up(a0, 8), a0 < A('0.082')))
e0 = 2*arb(-4).exp()*((2*PI/A('1.28')).sqrt() + A('0.2'))
print('   remainder constant 2 e^-4 (sqrt(2 pi/1.28) + .2) = %s (e0 = 0.09: %s)' % (up(e0, 8), e0 < A('0.09')))
kap = 2; n0 = 853000; M = n0*isqrt(n0); lam = A(Fr(25, 32)); C = A('0.36'); E = kap*A('0.09'); P = kap*A('0.082')
g = h - c; v = u + c; tau = v/g
nmin = (L + (E/(M*lam)).log())/g
loss = 5*v + tau*(E/(M*lam)).log() + (C*P/(M*(1 - lam))).log()
t2 = tau + loss/L
print('   M = %d; least n for q > 2^(2^24): > %s (needs > 853000 and >= 840000: %s); tau = %s; loss L = %s (claimed < 144.28600053); exponent tau + L/(2^24 log 2) <= %s (claimed 3.598933190332: %s); C = .36 > 2 - zeta(2) = %s: %s' %
      (M, lo(nmin, 10), nmin > n0, up(tau, 14), up(loss, 12), up(t2, 15), t2 < A('3.598933190332'), up(2 - z2, 8), C > 2 - z2))
best = min((float(((5*v + tau*(E/(M*A(Fr(k, 1000)))).log() + (C*P/(M*(1 - A(Fr(k, 1000))))).log())/L + tau).mid()), k) for k in range(500, 990, 1))
print('   (their lambda = 25/32 = .78125; best lambda on a grid of 1/1000: %.3f giving %.12f)' % (best[1]/1000, best[0]))
# ------------------------------------------------ zeta(3)
H = A('63.247508980372'); U = A('87.053512862758'); c3 = A('34.965'); kap = 6; e3 = A(Fr(1, 100)); A3 = 8; a = A(Fr(203, 250)); beta = A(Fr(203, 1000)); N = 411170
D = H - c3; v3 = U + c3; tau3 = v3/D
print('zeta(3): sqrt(2 pi) (3 + .12) e^-7 = %s (e0 = 0.01: %s); 2 + sqrt(10 pi j) <= 8 sqrt(j) for j >= 1: %s; G\'\' bound 4/19 + 4/20 = %.6f > 2/5; exp(-2j/5) <= j^(-5/2) at j = 400000: %s' %
      (up((2*PI).sqrt()*A('3.12')*arb(-7).exp(), 8), (2*PI).sqrt()*A('3.12')*arb(-7).exp() < e3, 2 + (10*PI).sqrt() < 8, 4/19 + 4/20, arb(-160000).exp() < arb(400000)**(-2.5)))
odds = lambda x: Fr((x + 13)*(x + 15)*(x + 17)*(21 - x)*(23 - x), x*(x + 2)*(x + 4)*(x - 2)*(x - 3))
print('   odds(6) = %.4f > 1 > odds(18) = %.4f' % (float(odds(Fr(6))), float(odds(Fr(18)))))
nmin3 = (L + (kap*e3/a).log() - 2*arb(N).log())/D
loss3 = 5*v3 + (beta*kap*A3/(1 - a)).log() - 2*arb(N).log() + tau3*((kap*e3/a).log() - 2*arb(N).log())
t3 = tau3 + loss3/L
print('   least n for q > 2^(2^24): > %s (needs > 411170 and >= 400000: %s); tau = %s; bracket = %s (claimed < 465.408443); exponent <= %s (claimed 4.314314718127: %s); beta = .203 > zeta(3) - 1 = %s: %s' %
      (lo(nmin3, 10), nmin3 > N, up(tau3, 14), up(loss3, 12), up(t3, 15), t3 < A('4.314314718127'), up(z3 - 1, 8), beta > z3 - 1))
# ------------------------------------------------ pi^2 corollary
Tt = A('3.5989337'); t = A('3.598933190332'); cc = 10 - PI*PI
print('pi^2: T - t = %s > 1/2000000 = 5e-7: %s (and not > 1/200000 = 5e-6: %s); (2^24 - 3)/2000000 = %.7f > 8; 6^t = %s < 640: %s; 256 (2 - zeta(2)) = %s > 640 (10 - pi^2) = %s: %s; 2 c 6^(5/2) = %s < 32: %s' %
      (lo(Tt - t, 8), Tt - t > A(Fr(1, 2000000)), Tt - t > A(Fr(1, 200000)), (2**24 - 3)/2000000, up(arb(6)**t, 9), arb(6)**t < 640, lo(256*(2 - z2), 9), up(640*cc, 9), 256*(2 - z2) > 640*cc, up(2*cc*arb(6)**2.5, 9), 2*cc*arb(6)**2.5 < 32))
worst = None
for q in range(1, 200001):
    x = q*PI*PI; r = (x - (x + A(Fr(1, 2))).floor()); dist = abs(r)
    val = dist*arb(q)**3
    if q >= 2 and (worst is None or val.lower() < worst[0].lower()): worst = (val, q)
    if q == 1: print('   q = 1: dist = %s = 10 - pi^2 = %s' % (dist.str(12, radius=False), cc.str(12, radius=False)))
    if q in (2, 31): pass
print('   2 <= q <= 200000: min of dist(q pi^2, Z) q^3 = %s at q = %d (needs > 10 - pi^2 = .1304 on 2 <= q < 32; min on that range: %s)' %
      (worst[0].str(8, radius=False), worst[1], min(((abs(q*PI*PI - (q*PI*PI + A(Fr(1, 2))).floor())*arb(q)**3).lower() for q in range(2, 32)), key=lambda v: float(v.mid())).str(8, radius=False)))
print('   direct check of the full statement dist(q pi^2, Z) >= (10 - pi^2) q^(-3.5989337) for 2 <= q <= 200000: %s' %
      all(abs(q*PI*PI - (q*PI*PI + A(Fr(1, 2))).floor()) > cc*arb(q)**(-Tt) for q in range(2, 200001)))
tau_s = A('3.589896838948116'); print('   2 mu(zeta(2)) = %s (claimed 9.179793677896232)' % (2*(1 + tau_s)).str(17, radius=False))
print('[%.0f s]' % (time.time() - t0))
