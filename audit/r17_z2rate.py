# Round 17 zeta(2): growth and decay of my exact rows against the inherited analytic bounds.
import mpmath as mp, time
from r16lib import first_row
t0 = time.time()
for n in (1, 2, 5, 20, 60, 120):
    A, B = first_row(n, (10, 9, 8, 11), (2, 1, 0, 22))
    mp.mp.dps = 60*n + 60
    a = mp.mpf(A.numerator)/A.denominator; b = mp.mpf(B.numerator)/B.denominator
    U = a*mp.zeta(2) - b
    print('n = %3d: log|A_n|/n = %s (bound 38.16873290960620); log|A_n zeta(2) - B_n|/n = %s (bound for n >= 1000: -24.46784213193003); A_n integer: %s  [%.0f s]' %
          (n, mp.nstr(mp.log(abs(a))/n, 12), mp.nstr(mp.log(abs(U))/n, 12), A.denominator == 1, time.time() - t0), flush=True)
