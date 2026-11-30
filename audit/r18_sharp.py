# Round 18 (a): my own rigorous recomputation of the two sharp clearing costs, with exact period sums via the digamma function
# in Arb ball arithmetic:   sum_{j=j0}^{L-1} 1/(j+x) = psi(L+x) - psi(j0+x).
# Rigorous lower bound for the deleted prime mass of an arc (a,b), periods j0 <= j < L (all endpoints above e^100, primes above the cutoff):
#     (1-eps) [psi(L+a) - psi(j0+a)]  -  (1+eps) [psi(L+b) - psi(j0+b)].
import sys, time
from fractions import Fraction as Fr
from flint import arb, ctx, fmpz, fmpq
ctx.prec = 400
t0 = time.time(); ARCH = sys.argv[1]
def A(q): return arb(fmpz(q.numerator))/arb(fmpz(q.denominator))
def frac(x): return x - (x.numerator//x.denominator)
eps = Fr(246, 10**14); EPS = A(eps); N = 2**192; J = 10**10
def S(x, j0, L):                       # sum_{j=j0}^{L-1} 1/(j+x), rigorous ball
    return (A(x) + L).digamma() - (A(x) + j0).digamma()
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
def up(x, d=18): return (x.upper()).str(d, radius=False)       # decimal string of an upper bound
def exponent(u, h, c): return 1 + (u + c)/(h - c)
# admissibility of the cutoffs: every endpoint n/(j+b), j < J, is above e^100 and above sqrt(50 n) for n >= N
assert N > (J + 1)*3**100 and N > 50*(J + 1)**2 and arb(3)**100 > arb(100).exp()
# ------------------------------------------------ zeta(2)
E = [(Fr(1, 8), Fr(2, 13)), (Fr(2, 9), Fr(3, 13)), (Fr(3, 10), Fr(4, 13)), (Fr(3, 8), Fr(5, 13)), (Fr(4, 9), Fr(6, 13)), (Fr(8, 9), Fr(12, 13))]
def rho(y, f): return int(y > frac(11*f)) + sum(int(frac(y + u*f) < frac(8*f)) for u in (9, 10, 11))
def hmin(f):
    walls = sorted({Fr(0), frac(11*f)} | {frac(-u*f) for u in (9, 10, 11, 1, 2, 3)})
    pts = set(walls) | {(a + b)/2 for a, b in zip(walls, walls[1:] + [Fr(1)])}
    return min(rho(y, f) for y in pts)
F60 = sorted({Fr(a, b) for b in range(1, 61) for a in range(b + 1)})
cells2 = [(a, b, hmin((a + b)/2) + int(any(l < (a + b)/2 < r for l, r in E))) for a, b in zip(F60, F60[1:])]
arcs2 = layers(cells2)
print('zeta(2): my weights h + [E] give %d superlevel arcs, total length %s (claimed 26 and 439/455), smallest left endpoint %s' % (len(arcs2), sum(b - a for a, b in arcs2), min(a for a, b in arcs2)))
U2 = A(Fr('38.16873290960620')); H2 = A(Fr('24.46784213193003'))
def cost2(rule):
    c = 25*(1 + EPS)
    for a, b in arcs2:
        d = (a + b)/2
        L = rule(a, b, d)
        c -= (1 - EPS)*S(a, 0, L) - (1 + EPS)*S(b, 0, L)
    return c
theirL = lambda a, b, d: min(J, int(((b - a)/(2*eps) - d)//1))
c2 = cost2(theirL)
c2J = cost2(lambda a, b, d: J)
print('   exact period sums with their cutoffs L = min(J, floor((b-a)/(2 eps) - d)): c <= %s   (claimed ceiling 10.821222776561056: %s)' % (up(c2), c2 < A(Fr('10.821222776561056'))))
print('   with L = J = 10^10 for every arc: c <= %s' % up(c2J))
mu2 = exponent(U2, H2, A(Fr('10.821222776561056')))
print('   exponent from the claimed c: 1 + (u+c)/(h-c) <= %s (claimed ceiling 4.589896838948116: %s); from my c: %s' % (up(mu2), mu2 < A(Fr('4.589896838948116')), up(exponent(U2, H2, c2))))
loss2 = (mu2*arb(4).log() + (U2 + A(Fr('10.821222776561056')))*(N + 5))/arb(2).log()
print('   log2 of the additive loss: %s (< 199)' % up(loss2.log()/arb(2).log(), 9))
ideal2 = 25 - sum((A(b).digamma() - A(a).digamma()) for a, b in arcs2)
print('   ideal cost (eps = 0, all periods): %s' % ideal2.str(16, radius=False))
# ------------------------------------------------ zeta(3)
rows = [ln.split() for ln in open(ARCH + '/core/r17_z3_cells.tsv').read().splitlines()]
head = layers([(Fr(r[0]), Fr(r[1]), int(r[2])) for r in rows]); tail = layers([(Fr(r[0]), Fr(r[1]), int(r[3])) for r in rows])
assert min(a for a, b in head) >= Fr(1, 25) and N > 40*(J + 1)**2
U3 = A(Fr('87.053512862758')) + arb(18*N + 1).log()/N; H3 = A(Fr('63.247508980372'))
def cost3(exc):
    c = 75*(1 + EPS) + exc
    for a, b in head: c -= (1 - EPS)/A(a) - (1 + EPS)/A(b)
    for a, b in tail: c -= (1 - EPS)*S(a, 1, J) - (1 + EPS)*S(b, 1, J)
    return c
c3 = cost3(A(Fr(1, 10**12))); c3b = cost3(4*arb(N).log()/N)
print('zeta(3): %d head arcs, %d tail arcs; exact period sums 1 <= j < 10^10 with their 10^-12 allowance for p | n: c <= %s   (claimed ceiling 34.908510589923184: %s)' % (len(head), len(tail), up(c3), c3 < A(Fr('34.908510589923184'))))
print('   with the actual p | n charge 4 log(n)/n at n = 2^192: c <= %s' % up(c3b))
mu3 = exponent(U3, H3, A(Fr('34.908510589923184')))
print('   exponent from the claimed c: <= %s (claimed ceiling 5.303681512391999: %s); from my c: %s' % (up(mu3), mu3 < A(Fr('5.303681512391999')), up(exponent(U3, H3, c3))))
loss3 = (mu3*arb(12).log() + (U3 + A(Fr('34.908510589923184')))*(N + 5))/arb(2).log()
print('   log2 of the additive loss: %s (< 200)' % up(loss3.log()/arb(2).log(), 9))
ideal3 = 75 - sum(1/A(a) - 1/A(b) for a, b in head) - sum((A(b) + 1).digamma() - (A(a) + 1).digamma() for a, b in tail)
print('   ideal cost (eps = 0, all periods): %s' % ideal3.str(16, radius=False))
# what an optimal per-arc cutoff would give for zeta(3)
c = 75*(1 + EPS) + A(Fr(1, 10**12))
for a, b in head: c -= (1 - EPS)/A(a) - (1 + EPS)/A(b)
for a, b in tail:
    L = max(2, min(J, int(((b - a)/(2*eps) - (a + b)/2)//1)))
    c -= (1 - EPS)*S(a, 1, L) - (1 + EPS)*S(b, 1, L)
print('   (not claimed) per-arc cutoffs as in the zeta(2) file would give c <= %s, exponent %s  [%.0f s]' % (up(c), up(exponent(U3, H3, c)), time.time() - t0))
