#!/usr/bin/env python3
"""Numerical cross-check of the contour formulas of Appendix C (not part of any proof).

For both kernels this script evaluates the exact Gamma quotient on the saddle line and checks
  (1) the identities  r_n = (-1)^n (2/n) Im J_n   and   R_n = -(-1)^(45n) sqrt(2 pi) n^(-3/2) Im J_n
      against the exact rows at n = 1, 2 (values from the exact rational rows);
  (2) the Stirling form  integrand = A(tau) exp(n Phi(tau) + E_n)  with |E_n| < 1/n  at sample points;
  (3) the Gaussian comparison  | sqrt(n) exp(-n Phi*) J_n / A* - sqrt(2 pi / C) | < 0.2 (zeta(2)), 0.12 (zeta(3))
      and the bounds |r_n| < 0.09 n^(-3/2) exp(-h2 n), |R_n| < 0.01 n^(-2) exp(-h3 n) at several n >= 1000;
  (4) the maximizer of the entropy function G for zeta(3).

Requires mpmath.  Usage: python3 audit/contour_numeric.py
"""
from mpmath import mp, mpf, mpc, pi, log, exp, sqrt, loggamma, quad, polyroots, im, re, fabs, findroot, cos

mp.dps = 40

KERNELS = {
    "zeta2": dict(
        rows=[(+1, 1, a, 1) for a in (8, 9, 10, 11)] + [(+1, -1, -b, 0) for b in (0, 1, 2)] + [(-1, 1, 22, 2)],
        facts=[(+1, 11), (-1, 8), (-1, 8), (-1, 8)],
        cubic=[13, 471, 3338, 7920],
        npow=2, twopi=2,            # integrand = (2 pi)^twopi n^(-npow) A exp(n Phi + E)
        h=mpf("24.46784213193003"), err=mpf("0.2"), pref=mpf("0.09"), rpow=mpf(3) / 2,
        exact={1: mpf("-5.079884148715153e-13"), 2: mpf("-2.194440033430245e-24")},
    ),
    "zeta3": dict(
        rows=[(+1, 1, -e, 0) for e in (0, 2, 4)] + [(+1, -1, s, 1) for s in (13, 15, 17)]
             + [(+1, 1, 2, 0), (+1, 1, 3, 0), (-1, 1, 21, 1), (-1, 1, 23, 1)],
        facts=[(+1, 19), (+1, 20), (-1, 13), (-1, 13), (-1, 13)],
        cubic=[810, -4470, -178185, 1601145],
        npow=mpf(5) / 2, twopi=mpf(5) / 2,
        h=mpf("63.247508980372"), err=mpf("0.12"), pref=mpf("0.01"), rpow=mpf(2),
        exact={1: mpf("1.2874075201406582300123911207402656438558616e-31"),
               2: mpf("-7.1010475842480672492141393794175210380482766e-59")},
    ),
}


def Phi(K, tau):
    s = -1j * pi * tau
    for eps, k, c, _ in K["rows"]:
        w = k * tau + c
        s += eps * w * log(w)
    for eps, a in K["facts"]:
        s += eps * a * log(a)
    return s


def Amp(K, tau):
    v = mpf(1)
    for eps, k, c, sh in K["rows"]:
        v *= (k * tau + c) ** (eps * (sh - mpf(1) / 2))
    for eps, a in K["facts"]:
        v *= mpf(a) ** (mpf(eps) / 2)
    return v


def d2Phi(K, tau):
    return sum(eps * k * k / (k * tau + c) for eps, k, c, _ in K["rows"])


def log_integrand(K, n, tau):
    """log of  exp(-i pi n tau) * (factorials) * prod Gamma(n w + s)^eps * n^npow / (2 pi)^twopi."""
    s = -1j * pi * n * tau
    for eps, k, c, sh in K["rows"]:
        s += eps * loggamma(n * (k * tau + c) + sh)
    for eps, a in K["facts"]:
        s += eps * loggamma(a * n + 1)
    return s + K["npow"] * log(n) - K["twopi"] * log(2 * pi)


def saddle(K):
    roots = polyroots(K["cubic"], maxsteps=200, extraprec=200)
    return [r for r in roots if im(r) > mpf("1e-10")][0]


def J_full(K, n, sigma):
    """J_n by quadrature over the whole line (small n)."""
    f = lambda y: exp(log_integrand(K, n, mpc(sigma, y)))
    pts = [mpf(i) / 2 for i in range(-60, 61)]
    return quad(f, pts)


def J_local(K, n, ts, F, A):
    """sqrt(n) exp(-n Phi*) J_n / A*  by quadrature in u = sqrt(n)(y - eta*)."""
    sig, eta = re(ts), im(ts)
    def f(u):
        tau = mpc(sig, eta + u / sqrt(n))
        return exp(log_integrand(K, n, tau) - n * F) / A
    return quad(f, list(range(-14, 15)))


def main():
    ok = True
    for name, K in KERNELS.items():
        ts = saddle(K)
        F, A, C = Phi(K, ts), Amp(K, ts), d2Phi(K, ts)
        sign = (lambda n: (-1) ** n) if name == "zeta2" else (lambda n: -((-1) ** (45 * n)))
        outer = (lambda n: 2 / mpf(n)) if name == "zeta2" else (lambda n: sqrt(2 * pi) * mpf(n) ** (-mpf(3) / 2))
        print(f"== {name}: saddle {mp.nstr(ts, 16)}  Re Phi* {mp.nstr(re(F), 19)}  C {mp.nstr(C, 9)}  log|A*| {mp.nstr(log(abs(A)), 8)}")
        print(f"   2 Im Phi* mod 2 pi = {mp.nstr((2 * im(F)) % (2 * pi), 10)}")
        # (1) identity at n = 1, 2
        for n, val in K["exact"].items():
            J = J_full(K, n, re(ts))
            mine = sign(n) * outer(n) * im(J)
            rel = abs(mine / val - 1)
            print(f"   n={n}: formula {mp.nstr(mine, 15)}  exact row {mp.nstr(val, 15)}  rel.diff {mp.nstr(rel, 3)}")
            ok &= rel < mpf("1e-10")      # limited by the quadrature, not by the identity
        # (2) Stirling form
        worst = 0
        for n in (1, 2, 10, 1000):
            for y in (-3, -1, 0, mpf("0.5"), 2, im(ts), 5, 9):
                tau = mpc(re(ts), y)
                E = log_integrand(K, n, tau) - n * Phi(K, tau) - log(Amp(K, tau))
                E = mpc(re(E), ((im(E) + pi) % (2 * pi)) - pi)
                worst = max(worst, abs(E) * n)
        print(f"   max n|E_n| over samples: {mp.nstr(worst, 6)}  (claimed < 1)")
        ok &= worst < 1
        # (3) Gaussian comparison and the refined bound
        main_term = sqrt(2 * pi / C)
        vals = {}
        for n in (1000, 1001, 1002, 1003, 1004, 2000, 5000, 20000):
            g = J_local(K, n, ts, F, A)
            dev = abs(g - main_term)
            Jn_log = n * F + log(A) + log(g) - log(sqrt(n))     # log J_n
            # Im J_n = |J_n| sin(arg J_n)
            imJ = exp(re(Jn_log) + n * K["h"]) * mp.sin(im(Jn_log))   # times exp(h n)
            r_scaled = sign(n) * outer(n) * imJ * mpf(n) ** K["rpow"]   # r_n * exp(h n) * n^rpow
            vals[n] = r_scaled
            print(f"   n={n}: |normalized J - sqrt(2pi/C)| = {mp.nstr(dev, 6)} (< {K['err']})   "
                  f"r_n e^(hn) n^{mp.nstr(K['rpow'],3)} = {mp.nstr(r_scaled, 8)} (|.| < {K['pref']})")
            ok &= dev < K["err"] and abs(r_scaled) < K["pref"]
        for n in (1000, 1001):
            trio = [vals[n], vals[n + 2], vals[n + 4]] if n + 4 in vals else None
            if trio:
                ok &= (min(trio) < 0 < max(trio))
                print(f"   signs of r at {n},{n+2},{n+4}: {[int(mp.sign(x)) for x in trio]}")
    # (4) entropy function for zeta(3)
    phi = lambda w: w * log(w) if w > 0 else mpf(0)
    def G(x):
        return (phi(19) + phi(20) - 3 * phi(13) + sum(phi(x + s) for s in (13, 15, 17))
                - sum(phi(x + e) for e in (0, 2, 4)) - phi(x - 2) - phi(x - 3) - phi(21 - x) - phi(23 - x))
    dG = lambda x: (sum(log(x + s) for s in (13, 15, 17)) - sum(log(x + e) for e in (0, 2, 4))
                    - log(x - 2) - log(x - 3) + log(21 - x) + log(23 - x))
    xs = findroot(dG, 16)
    print(f"== zeta3 coefficient: maximizer x* = {mp.nstr(xs, 12)}, max G = {mp.nstr(G(xs), 18)} (u3 = 87.053512862758)")
    ok &= G(xs) < mpf("87.053512862758") and 6 < xs < 18
    # pi^2 small denominators
    best = min(((abs(q * pi ** 2 - mp.nint(q * pi ** 2)) * q ** 3), q) for q in range(2, 32))
    print(f"== pi^2: min over 2<=q<32 of dist(q pi^2, Z) q^3 = {mp.nstr(best[0], 8)} at q = {best[1]}  (10 - pi^2 = {mp.nstr(10 - pi**2, 8)})")
    ok &= best[0] > 10 - pi ** 2
    print("ALL CHECKS PASSED" if ok else "SOME CHECK FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
