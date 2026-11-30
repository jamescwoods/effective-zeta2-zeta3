#!/usr/bin/env python3
"""Direct test of Lemma A.5 and Corollary A.6 of the appendix (local factorization for zeta(2)).

For every n <= NMAX and every prime p with p^2 > 50 n, p <= 13 n, and every residue k mod p, the raw
linear factors of R(k + pY) are sorted into multiples of p and units.  The script checks
  * the Gauss valuation rho(k) - 1,
  * that the roots in Y are exactly those of A_sigma(Y),
  * that the leading unit equals kappa * Q(k) mod p with kappa = kappa0 * (-1)^(N+3a+M+h-1),
    where Q is computed from its definition as a polynomial over F_p,
  * deg Q = (1-h)p + 3b - d0 - 1, and on E: deg Q < p-1 and sum_k Q(k) = 0, one signature,
  * rho(k) >= h(f), with h evaluated from its definition on the walls and gaps in y.
Standard library only.  Usage: python3 audit/appendix_lemma_A5.py [NMAX]
"""
import sys
from fractions import Fraction as Fr
from math import factorial

E = [(Fr(1, 8), Fr(2, 13)), (Fr(2, 9), Fr(3, 13)), (Fr(3, 10), Fr(4, 13)),
     (Fr(3, 8), Fr(5, 13)), (Fr(4, 9), Fr(6, 13)), (Fr(8, 9), Fr(12, 13))]


def frac(x):
    return x - (x.numerator // x.denominator)


def h_of(f):
    f8, f11 = frac(8 * f), frac(11 * f)
    def val(y):
        return int(y > f11) + sum(int(frac(y + u * f) < f8) for u in (9, 10, 11))
    walls = sorted({Fr(0), f11} | {frac(-u * f) for u in (9, 10, 11)} | {frac(f8 - u * f) for u in (9, 10, 11)})
    pts = list(walls) + [(walls[i] + walls[i + 1]) / 2 for i in range(len(walls) - 1)] + [(walls[-1] + 1) / 2]
    return min(val(y) for y in pts)


def vp(x, p):
    v = 0
    while x % p == 0:
        x //= p
        v += 1
    return v


def polymul(a, b, p):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                r[i + j] = (r[i + j] + x * y) % p
    return r


def polydiv_exact(a, b, p):
    a = a[:]
    inv = pow(b[-1], p - 2, p)
    q = [0] * (len(a) - len(b) + 1)
    for i in range(len(q) - 1, -1, -1):
        c = a[i + len(b) - 1] * inv % p
        q[i] = c
        for j, y in enumerate(b):
            a[i + j] = (a[i + j] - c * y) % p
    assert not any(a), "division not exact"
    return q


def Qpoly(n, p, h):
    b, d0 = (8 * n) % p, (11 * n) % p
    num = [1]
    for u in (9, 10, 11):
        for v in range(b):
            num = polymul(num, [(u * n - v) % p, 1], p)
    den = [1]
    for v in range(d0 + 1):
        den = polymul(den, [(-v) % p, 1], p)
    U = [0] * (p + 1)
    U[p] = 1
    U[1] = p - 1
    for _ in range(max(0, 1 - h)):
        num = polymul(num, U, p)
    for _ in range(max(0, h - 1)):
        den = polymul(den, U, p)
    return polydiv_exact(num, den, p)


def primes(lo, hi):
    return [q for q in range(max(2, lo), hi + 1) if all(q % r for r in range(2, int(q ** 0.5) + 1))]


def main(nmax):
    tests = shells = 0
    for n in range(1, nmax + 1):
        N = 11 * n
        for p in primes(1, 13 * n):
            if p * p <= 50 * n:
                continue
            f = frac(Fr(n, p))
            h = h_of(f)
            a, b = divmod(8 * n, p)
            M, d0 = divmod(11 * n, p)
            inE = any(l < f < r for l, r in E)
            Q = Qpoly(n, p, h)
            assert len(Q) - 1 == (1 - h) * p + 3 * b - d0 - 1
            const = Fr(factorial(N), factorial(8 * n) ** 3)
            vc = vp(const.numerator, p) - vp(const.denominator, p)
            assert vc == M - 3 * a
            kappa0 = (const / Fr(p) ** vc)
            kappa0 = kappa0.numerator * pow(kappa0.denominator, p - 2, p) % p
            kappa = kappa0 * (-1) ** (N + 3 * a + M + h - 1) % p
            sigs = set()
            total = 0
            for k in range(p):
                e = int(k > d0)
                lam = {u: (k + u * n) // p for u in (9, 10, 11)}
                dl = {u: int((k + u * n) % p < b) for u in (9, 10, 11)}
                rho = e + sum(dl.values())
                assert rho >= h
                # raw factors of R(k + pY) = (-1)^N N!/(8n)!^3 prod_u prod_i (k+un-i+pY) / prod_j (k-j+pY)
                nroots, nunit = [], 1
                for u in (9, 10, 11):
                    for i in range(8 * n):
                        c = k + u * n - i
                        if c % p == 0:
                            nroots.append(-c // p)
                        else:
                            nunit = nunit * c % p
                droots, dunit = [], 1
                for j in range(N + 1):
                    c = k - j
                    if c % p == 0:
                        droots.append(-c // p)
                    else:
                        dunit = dunit * c % p
                gauss = vc + len(nroots) - len(droots)
                assert gauss == rho - 1, (n, p, k)
                expect_n = sorted(i - lam[u] for u in (9, 10, 11) for i in range(a + dl[u]))
                expect_d = sorted(range(M - e + 1))
                assert sorted(nroots) == expect_n and sorted(droots) == expect_d, (n, p, k)
                Qk = sum(cf * pow(k, i, p) for i, cf in enumerate(Q)) % p
                assert (Qk != 0) == (rho == h), (n, p, k)
                total = (total + Qk) % p
                if rho == h:
                    lead = (-1) ** N * kappa0 * nunit * pow(dunit, p - 2, p) % p
                    assert lead == kappa * Qk % p, (n, p, k, lead, kappa * Qk % p)
                    sigs.add((e, tuple(lam.values()), tuple(dl.values())))
                tests += 1
            if inE:
                shells += 1
                assert len(Q) - 1 < p - 1 and total == 0 and len(sigs) <= 1, (n, p)
                assert 3 * frac(8 * f) - frac(11 * f) < h
    print(f"Lemma A.5: {tests} residue classes checked for n <= {nmax}; {shells} pairs (n, p) inside E "
          f"with deg Q < p-1, sum Q(k) = 0 and a single signature.  ALL PASSED")


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 40)
