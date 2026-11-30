# Round 17 zeta(3): my own quadrature of
#   U_n = (C_n/(4 pi i)) int_{Re t = c} (pi/sin pi t)^2 F_n(t) dt     at n = 1, 2, on two different lines, against my exact rows.
# Trapezoidal rule on the vertical line (the integrand is analytic in a strip of half-width >= 4n and decays like exp(-2 pi |y|)),
# evaluated in Arb ball arithmetic (rounding errors enclosed; the discretisation error is not, it is judged by the agreement itself and by halving the step).
import sys, time
from fractions import Fraction as Fr
from math import factorial as fac, comb, prod
from flint import acb, arb, ctx, fmpz
t0 = time.time()
ZS = (0, 2, 4); L = 13
def row(n, eta=None):
    eta = 2*n if eta is None else eta
    H1 = [Fr(0)]; H2 = [Fr(0)]; H3 = [Fr(0)]
    for k in range(1, 40*n + 2):
        H1.append(H1[-1] + Fr(1, k)); H2.append(H2[-1] + Fr(1, k*k)); H3.append(H3[-1] + Fr(1, k**3))
    A = Fr(0); B = Fr(0)
    for j in range(2*n, 23*n + 1):
        base = prod(comb(j + (L + u)*n, L*n) for u in ZS)
        if 3*n <= j <= 21*n:
            a = Fr(base*comb(19*n, j - 2*n)*comb(20*n, j - 3*n))
            b = a*(sum(H1[j + u*n] - H1[j + (L + u)*n] for u in ZS) + H1[j - 2*n] - H1[21*n - j] + H1[j - 3*n] - H1[23*n - j])
        elif j < 3*n:
            a = Fr(0); b = Fr((-1)**(j + n)*base*comb(19*n, j - 2*n)*fac(20*n)*fac(3*n - j - 1), fac(23*n - j))
        else:
            a = Fr(0); b = Fr(-(-1)**(j + n)*base*comb(20*n, j - 3*n)*fac(19*n)*fac(j - 21*n - 1), fac(j - 2*n))
        A += a; B += a*H3[j + eta] + b*H2[j + eta]/2
    return A, B
def toarb(q): return arb(fmpz(q.numerator))/arb(fmpz(q.denominator))
def digits(x):
    import math
    u = abs(x).upper(); m = u.mid()
    if not (m > 0): return 10**6
    man, ex = m.man_exp()
    return int(math.floor(-(math.log10(float(int(man))) + int(ex)*math.log10(2.0))))
ctx.prec = 1400
I = acb(0, 1); PI = acb.pi(); T = 96
for n in (1, 2):
    A, B = row(n)
    U = toarb(A)*arb(3).zeta() - toarb(B)
    C = arb(fmpz(fac(19*n)*fac(20*n)))/arb(fmpz(fac(13*n)))**3
    zeros = [t for u in ZS for t in range(u*n + 1, (u + L)*n + 1)]
    poles = list(range(2*n, 21*n + 1)) + list(range(3*n, 23*n + 1))
    def f(t):
        num = acb(1)
        for z in zeros: num *= (t - z)
        den = acb(1)
        for q in poles: den *= (t + q)
        s = (PI*t).sin()
        return PI*PI*num/(den*s*s)
    print('n = %d: exact U_n = A_n zeta(3) - B_n = %s' % (n, U.str(45, radius=False)), flush=True)
    for c in (Fr(17*n, 2) + Fr(1, 4), Fr(11*n) + Fr(1, 2)):
        cc = acb(toarb(c)); res = []
        for m in (8, 16):                         # step 1/m
            s = acb(0)
            for k in range(-T*m, T*m + 1): s += f(cc + I*(arb(k)/m))
            val = C*(s.real/m)/(4*arb.pi())       # dt = i dy
            res.append(val)
        d8 = digits((res[0] - U)/U); d16 = digits((res[1] - U)/U)
        print('   line Re t = %s: trapezoid step 1/8 agrees with the exact row to %d relative decimal digits, step 1/16 to %d (ball radius/|U| %s)  [%.0f s]' %
              (c, d8, d16, (arb(res[1].rad())/abs(U)).str(3, radius=False), time.time() - t0), flush=True)
