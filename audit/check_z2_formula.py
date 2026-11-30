# Check of Proposition 2.1 as printed in the paper: row (a_n, b_n) from formula (2.1) and the Barnes integral, with sign, n = 1, 2.
import sys, time
from fractions import Fraction as Fr
from math import comb, factorial
from flint import fmpq_poly, fmpq, acb, arb, ctx, fmpz
t0 = time.time()
def direct_row(n, eta):
    N = 11*n; x = fmpq_poly([0, 1])
    def binpoly(shift, L):
        P = fmpq_poly([1])
        for i in range(L): P *= (x + shift - i)
        return P/fmpq(factorial(L))
    F = binpoly(9*n, 8*n)*binpoly(10*n, 8*n)*binpoly(11*n, 8*n)
    den = fmpq_poly([1])
    for j in range(N + 1): den *= (x - j)
    W, rem = divmod(F*fmpq((-1)**N*factorial(N)), den)
    ev = lambda P, v: Fr(int(P(fmpq(v)).p), int(P(fmpq(v)).q))
    c = [ev(F, j)*(-1)**j*comb(N, j) for j in range(N + 1)]
    d = 13*n - 1; assert W.degree() <= d
    vals = [ev(W, -eta + i) for i in range(d + 1)]
    J = Fr(0)
    for v in range(d + 1):
        J += Fr((-1)**v, v + 1)*vals[0]
        vals = [vals[i + 1] - vals[i] for i in range(len(vals) - 1)]
    H2 = [Fr(0)]
    for k in range(1, N + eta + 1): H2.append(H2[-1] + Fr(1, k*k))
    return sum(c), sum(c[j]*H2[j + eta] for j in range(N + 1)) + J
ctx.prec = 1200
def toarb(q): return arb(fmpz(q.numerator))/arb(fmpz(q.denominator))
I = acb(0, 1); PI = acb.pi()
for n in (1, 2):
    a, b = direct_row(n, 2*n)
    assert direct_row(n, 9*n) == (a, b) and direct_row(n, 5*n) == (a, b) and direct_row(n, 2*n - 1) != (a, b)
    r = toarb(a)*arb.pi()**2/6 - toarb(b)
    pref = arb(fmpz(factorial(11*n)))/arb(fmpz(factorial(8*n)))**3
    def f(t):
        num = acb(1)
        for v in (0, 1, 2):
            for i in range(8*n): num *= (t + v*n + 1 + i)
        den = acb(1)
        for i in range(11*n + 1): den *= (t + 11*n + 1 + i)
        s = (PI*t).sin()
        return PI*PI*num/(den*s*s)
    res = []
    for c in (Fr(-5*n) - Fr(1, 4), Fr(-3*n) - Fr(1, 2)):
        cc = acb(toarb(c)); m = 16; T = 90; s = acb(0)
        for k in range(-T*m, T*m + 1): s += f(cc + I*(arb(k)/m))
        val = pref*(s.real/m)/(2*arb.pi())                    # (1/(2 pi i)) int f dt with dt = i dy
        res.append(val)
    import math
    def digs(x):
        m_ = abs(x).upper().mid(); man, ex = m_.man_exp(); return int(math.floor(-(math.log10(float(int(man))) + int(ex)*math.log10(2.0))))
    print('n = %d: a_n = %d (sign (-1)^n a_n > 0: %s); r_n = a_n zeta(2) - b_n = %s; integral on Re t = %s and %s agrees with r_n (sign included) to %d and %d relative digits  [%.0f s]' %
          (n, a, (-1)**n*a > 0, r.str(25, radius=False), -5*n - Fr(1, 4), -3*n - Fr(1, 2), digs((res[0] - r)/r), digs((res[1] - r)/r), time.time() - t0), flush=True)
