# My own exact rows for the Zudilin-type zeta(2) kernels used in Round 16 (first/Barnes kernel, hatted/Whipple kernel)
# and a transcription of the native CMF matrix walk.  Exact integer / rational arithmetic (python-flint for size).
from fractions import Fraction as Fr
from math import comb, factorial, prod, lcm, isqrt
from itertools import combinations
from flint import fmpz, fmpq, fmpz_poly
def sgn(i): return -1 if i % 2 else 1
def first_row(n, alpha, beta):
    """Barnes kernel R(t) = prod_{j<=3} (t+b_j)_{a_j-b_j}/(a_j-b_j)! * (b_4-a_4-1)!/(t+a_4)_{b_4-a_4};
    returns (q, p) with (1/2 pi i) int (pi/sin pi t)^2 R(t) dt = sign(d) (q zeta(2) - p)."""
    a = [v*n + 1 for v in alpha]; b = [v*n + 1 for v in beta[:3]] + [beta[3]*n + 2]
    pivot = sorted(b[:3])[1]; d = sum(a) - sum(b); N = b[3] - a[3]
    ks = list(range(a[3], b[3]))
    C = [sgn(k - a[3] + sum(aj - bj for aj, bj in zip(a[:3], b[:3])))*comb(N - 1, k - a[3])*prod((comb(k - bj, k - aj) if k >= aj else 0) for aj, bj in zip(a[:3], b[:3])) for k in ks]
    q = sum(C)
    scale = prod(factorial(aj - bj) for aj, bj in zip(a[:3], b[:3]))
    # polynomial part at z = 1..d+1 (t = z - pivot): P(z) = R(t) - sum_k C_k/(t+k)
    m0 = 1 - pivot + a[3]; m1 = d + 1 - pivot + b[3] - 1
    assert m0 >= 1
    L = lcm(*range(m0, m1 + 1))
    G = [L//m for m in range(m0, m1 + 1)]
    corr = fmpz_poly([fmpz(c) for c in C[::-1]])*fmpz_poly([fmpz(g) for g in G])     # coefficient (len(C)-1+i): sum_k C_k G[i+k]
    cc = corr.coeffs(); off = len(C) - 1
    ords = []
    for z in range(1, d + 2):
        t = z - pivot
        num = 1
        for aj, bj in zip(a[:3], b[:3]):
            x = t + aj - 1; kk = aj - bj
            num *= (sgn(kk)*comb(kk - 1 - x, kk) if x < 0 else comb(x, kk))*factorial(kk)      # (t+b_j)_{a_j-b_j}
        den = N*comb(t + b[3] - 1, N)
        sL = int(cc[off + (z - 1)]) if off + (z - 1) < len(cc) else 0
        val_num = num*L - sL*scale*den                     # P(z)*scale = (num/den - sL*scale/L)
        dd = den*L
        assert val_num % dd == 0
        ords.append(fmpz(val_num//dd))
    acc_num = fmpq(0)
    # Newton forward differences at z = 1
    cur = ords; parts = []
    for l in range(d + 1):
        parts.append((l, cur[0])); cur = [v - u for u, v in zip(cur, cur[1:])]
    Ld = lcm(*range(1, d + 2)); tot = sum(sgn(l)*int(v)*(Ld//(l + 1)) for l, v in parts)
    poly_int = Fr(tot, Ld*scale)
    Lh = lcm(*range(1, b[3] - pivot + 1))**2 if b[3] - pivot >= 1 else 1
    H2 = [0]
    for i in range(1, b[3] - pivot + 1): H2.append(H2[-1] + Lh//(i*i))
    h2sum = Fr(sum(c*H2[k - pivot] for k, c in zip(ks, C)), Lh)
    return sgn(d)*q, sgn(d)*(h2sum - poly_int)
def hat_row(n, alpha, beta):
    """hatted kernel pref*(2t+b0)_{a0-b0}(t+b1)_{a1-b1}/[(t+a2)_{b2-a2}(t+a3)_{b3-a3}] with the alternating-harmonic readout"""
    a = [v*n + dlt for v, dlt in zip(alpha, (2, 1, 1, 1))]; b = [v*n + dlt for v, dlt in zip(beta, (2, 1, 2, 2))]
    cut = min(a[0], 2*a[2])
    pref = Fr(factorial(b[2] - a[2] - 1)*factorial(b[3] - a[3] - 1), factorial(a[0] - b[0])*factorial(a[1] - b[1]))
    top = 2*b[3] - cut
    A1 = [Fr(0)]; A2 = [Fr(0)]
    for i in range(1, top + 1): A1.append(A1[-1] + Fr(sgn(i - 1), i)); A2.append(A2[-1] + Fr(sgn(i - 1), i*i))
    def Hs(u):                                             # sum over nonzero j in a range, via H(v) - H(u)
        i = u - 1 if u > 0 else -u
        return HT[i]
    HT = [Fr(0)]
    for i in range(1, 4*b[3] + 10): HT.append(HT[-1] + Fr(1, i))
    q = Fr(0); p = Fr(0); allB = Fr(0)
    specs = ((1, 2, b[0], a[0]), (1, 1, b[1], a[1]), (-1, 1, a[2], b[2]), (-1, 1, a[3], b[3]))
    for k in range(a[2], b[3]):
        order = 0; coeff = pref; der = Fr(0)
        for direction, slope, i0, i1 in specs:
            lo, hi = i0 - slope*k, i1 - slope*k            # factors lo .. hi-1
            haszero = lo <= 0 < hi
            order += direction*int(haszero)
            # product of the nonzero integers in [lo, hi)
            if hi <= 0: mult = sgn(hi - lo)*factorial(-lo)//factorial(-hi)
            elif lo > 0: mult = factorial(hi - 1)//factorial(lo - 1)
            else: mult = sgn(-lo)*factorial(-lo)*factorial(hi - 1)
            if haszero: mult *= slope
            coeff = coeff*mult if direction == 1 else coeff/mult
        if order < -1:
            for direction, slope, i0, i1 in specs:
                der += direction*slope*(Hs(i1 - slope*k) - Hs(i0 - slope*k))
        A = coeff if order == -2 else Fr(0)
        B = coeff if order == -1 else A*der
        assert order >= -2
        allB += B; q += A; p += 2*A*A2[2*k - cut] + B*A1[2*k - cut]
    assert allB == 0 and q.denominator == 1
    return sgn(b[2] + b[3])*int(q), sgn(b[2] + b[3])*p
def native_row(n):
    def el(z, k): return sum(prod(t) for t in combinations(z, k))
    def matrix(w):
        x = w[:4]; y = tuple(t - 1 for t in w[4:])
        a = (-prod(x), prod(y) - el(x, 3), el(y, 2) - el(x, 2), sum(y) - sum(x))
        return [[Fr(0), Fr(0), Fr(-a[0], a[3])], [Fr(1), Fr(0), Fr(-a[1], a[3])], [Fr(0), Fr(1), Fr(-a[2], a[3])]]
    def mul23(Sx, E): return [[sum(Sx[i][k]*E[k][j] for k in range(3)) for j in range(3)] for i in range(len(Sx))]
    def inv3(Mx):
        (a, b, c), (d, e, f), (g, h, i) = Mx
        det = a*(e*i - f*h) - b*(d*i - f*g) + c*(d*h - e*g)
        return [[(e*i - f*h)/det, (c*h - b*i)/det, (b*f - c*e)/det], [(f*g - d*i)/det, (a*i - c*g)/det, (c*d - a*f)/det], [(d*h - e*g)/det, (b*g - a*h)/det, (a*e - b*d)/det]]
    w = [1, 1, 1, 0, 1, 1, 1]; state = [[Fr(0), Fr(2), Fr(-1)], [Fr(2), Fr(0), Fr(0)]]
    counts = (10, 9, 11, -11, 2, 1, 3); I3 = [[Fr(int(i == j)) for j in range(3)] for i in range(3)]
    for axis in (0, 1, 2, 4, 5, 6, 3):
        s_ = 1 if counts[axis] > 0 else -1
        for _ in range(n*abs(counts[axis])):
            new = list(w); new[axis] += s_
            if axis < 3:
                Mx = matrix(w); E = [[I3[i][j] + Mx[i][j]/w[axis] for j in range(3)] for i in range(3)]
            else:
                Mx = matrix(new); dv = new[axis] if axis < 4 else w[axis]
                E = inv3([[I3[i][j] + Mx[i][j]/dv for j in range(3)] for i in range(3)])
            state = mul23(state, E); w = new
    return state[1][0], state[0][0]
def vp(x, p):
    """p-adic valuation of a nonzero integer or Fraction"""
    x = Fr(x); assert x != 0
    e = 0; nu, de = x.numerator, x.denominator
    while nu % p == 0: nu //= p; e += 1
    while de % p == 0: de //= p; e -= 1
    return e
def primes_upto(n):
    s = bytearray([1])*(n + 1); s[:2] = b'\0\0'
    for i in range(2, isqrt(n) + 1):
        if s[i]: s[i*i::i] = bytearray(len(s[i*i::i]))
    return [i for i in range(n + 1) if s[i]]
