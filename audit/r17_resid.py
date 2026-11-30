import sys, time
sys.argv = sys.argv[:1]
from fractions import Fraction as Fr
from math import factorial as fac, comb, prod
ZS = (0, 2, 4); L = 13
def row(n):
    eta = 2*n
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
p = 43
for n in (3, 46):
    t0 = time.time(); A, B = row(n)
    x = 2*p**3*B; y = p**3*A
    def v(q):
        k = 0; num, den = q.numerator, q.denominator
        while num % p == 0: num //= p; k += 1
        while den % p == 0: den //= p; k -= 1
        return k, num*pow(den, -1, p) % p
    print('n = %d, p = 43: v_p(p^3 A_n) = %d; v_p(2 p^3 B_n) = %d, unit residue of 2 p^3 B_n / p^4 mod p = %d  [%.0f s]' % (n, v(y)[0], v(x)[0], v(x)[1], time.time() - t0), flush=True)
