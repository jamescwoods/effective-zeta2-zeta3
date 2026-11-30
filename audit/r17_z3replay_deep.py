# Round 17 zeta(3): pointwise replay of the divisibility proof for actual (n,p), with my own brute-force bookkeeping,
# compared with the 490-cell table and with my p-adic valuations.
#   b   = c + 2 + min_k h_k                      (termwise, any period)
#   q   = first-period termwise bound with the leading harmonic readout (eta = 2n)
#   f,t = trace gain: 1 if all classes with h_k = -1 share one high-root function U for some cutoff eta in [2n,15n],
#         2 if in addition every class with h_k = 0 has U_k/U monic linear.   (I try EVERY eta, not only wall cuts.)
import sys, time, bisect, subprocess
from fractions import Fraction as Fr
from collections import Counter
from r16lib import primes_upto
t0 = time.time(); ARCH = sys.argv[1]; PMAX = int(sys.argv[2]); NCAP = int(sys.argv[3]) if len(sys.argv) > 3 else 10**9
CELLS = [ln.split() for ln in open(ARCH + '/r17/z3winner/native/cells.tsv').read().splitlines()]
CELLS = [(Fr(a), Fr(b), int(v0), int(v1), int(q), int(bb), int(f), int(t)) for a, b, v0, v1, q, bb, f, t in CELLS]
ends = [c[1] for c in CELLS]
Hc = {}
def H(k, s=1):
    if (k, s) not in Hc: Hc[(k, s)] = sum((Fr(1, v**s) for v in range(1, k + 1)), Fr(0))
    return Hc[(k, s)]
def classes(n, p):
    """net multiplicity maps M[r] = {l0: mult} for t = r + p l0, zeros +1, poles -1"""
    M = [Counter() for _ in range(p)]
    for u in (0, 2, 4):
        for t in range(u*n + 1, (u + 13)*n + 1): M[t % p][t//p] += 1
    for lo, hi in ((-21*n, -2*n), (-23*n, -3*n)):
        for t in range(lo, hi + 1): M[t % p][t//p] -= 1
    return M
def replay(n, p):
    M = classes(n, p); h = [sum(m.values()) for m in M]
    c = (19*n)//p + (20*n)//p - 3*((13*n)//p); hmin = min(h); b = c + 2 + hmin
    # trace
    gain = 0
    if hmin == -1:
        minus = [r for r in range(p) if h[r] == -1]; zero = [r for r in range(p) if h[r] == 0]
        clean = lambda m: {k: v for k, v in m.items() if v}
        base = {r: clean(M[r]) for r in minus + zero}
        shifted = {r: {k + 1: v for k, v in base[r].items()} for r in minus + zero}
        tried = set()
        for eta in range(2*n, 15*n + 1):
            e = eta % p
            if e in tried: continue
            tried.add(e)
            sig = lambda r: shifted[r] if r > e else base[r]
            U = sig(minus[0])
            if any(sig(r) != U for r in minus): continue
            lin = True
            for r in zero:
                qd = Counter(sig(r)); qd.subtract(U); qd = {k: v for k, v in qd.items() if v}
                if not (len(qd) == 1 and list(qd.values()) == [1]): lin = False; break
            gain = max(gain, 2 if lin else 1)
            if gain == 2: break
    if n >= p: return b + gain, b, None, gain
    # first period termwise bound, eta = 2n
    raw = []
    for j in range(2*n, 23*n + 1):
        hk = h[(-j) % p]; double = 3*n <= j <= 21*n; hh = (j + 2*n)//p
        s = c + hk + 1 + int(double)
        if double:
            L = sum(H((j + u*n)//p) - H((j + (u + 13)*n)//p) for u in (0, 2, 4)) + H((j - 2*n)//p) + H((j - 3*n)//p) - H((21*n - j)//p) - H((23*n - j)//p)
            raw.append(s + int(H(hh, 3) + L*H(hh, 2)/2 == 0) if hh else s + 3 - int(L != 0))
        else: raw.append(s + 3 - 2*int(hh > 0))
    q = max(0, min(raw))
    return max(q, b + gain), b, q, gain
import random
random.seed(1717)
pairs = []
for p in primes_upto(PMAX):
    if p > 190:
        cand = [n for n in range(5*p + 1, (p*p - 1)//40 + 1) if n % p]
        pairs += [(n, p) for n in random.sample(cand, min(NCAP, len(cand)))]
out = subprocess.run(['./z3padic', '6', '2'], input=''.join('%d %d\n' % pr for pr in pairs), text=True, capture_output=True, check=True).stdout.split()
act = {(int(out[i]), int(out[i + 1])): min(int(out[i + 2]), int(out[i + 3])) for i in range(0, len(out), 4)}
st = {'tests': 0, 'replay<table': 0, 'replay>table': 0, 'actual<replay': 0, 'b': 0, 'q': 0, 'f': 0}
examples = {'lt': [], 'gt': [], 'bad': []}
for n, p in pairs:
    w, b, q, gain = replay(n, p)
    x = Fr(n % p, p); a_, b_, v0, v1, q_t, b_t, f_t, t_t = CELLS[bisect.bisect_right(ends, x)]
    tab = v0 if n < p else v1
    st['tests'] += 1
    st['b'] += (b != b_t); st['f'] += (gain != (f_t if n < p else t_t))
    if n < p: st['q'] += (q != q_t)
    if w < tab: st['replay<table'] += 1; examples['lt'].append((n, p, w, tab, b, q, gain))
    if w > tab: st['replay>table'] += 1; examples['gt'].append((n, p, w, tab, b, q, gain, act[(n, p)]))
    if act[(n, p)] < w: st['actual<replay'] += 1; examples['bad'].append((n, p, w, act[(n, p)]))
print('pointwise replay for all %d eligible (n,p), 40 < p <= %d%s: my replayed exponent below the table in %d cases, above the table in %d; actual valuation below my replayed exponent in %d; column mismatches b %d, q %d (first period), trace flag %d  [%.0f s]' %
      (st['tests'], PMAX, '' if NCAP > 10**8 else ', n <= %d' % NCAP, st['replay<table'], st['replay>table'], st['actual<replay'], st['b'], st['q'], st['f'], time.time() - t0))
for k in examples:
    if examples[k]: print('   examples %s: %s' % (k, examples[k][:8]))
