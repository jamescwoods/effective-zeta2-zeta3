# Round 17 zeta(3): test the 490-cell deletion table against my own p-adic evaluation of the cleared rows.
import sys, subprocess, bisect, time, random
from fractions import Fraction as Fr
from r16lib import primes_upto
t0 = time.time(); ARCH = sys.argv[1]; PMAX = int(sys.argv[2]); mode = sys.argv[3] if len(sys.argv) > 3 else 'all'
CELLS = [ln.split() for ln in open(ARCH + '/r17/z3winner/native/cells.tsv').read().splitlines()]
CELLS = [(Fr(a), Fr(b), int(v0), int(v1), int(q), int(bb), int(f), int(t)) for a, b, v0, v1, q, bb, f, t in CELLS]
pts = sorted({Fr(a, b) for b in range(1, 41) for a in range(b + 1)})
assert len(CELLS) == 490 and [c[0] for c in CELLS] == pts[:-1] and [c[1] for c in CELLS] == pts[1:]
ends = [c[1] for c in CELLS]
pairs = []
rnd = random.Random(17)
for p in primes_upto(PMAX):
    if p <= 40: continue
    ns = [n for n in range((p + 24)//25, (p*p - 1)//40 + 1) if n % p and p*p > 40*n and p <= 25*n]
    if mode != 'all' and len(ns) > int(mode): ns = sorted(rnd.sample(ns, int(mode)))
    pairs += [(n, p) for n in ns]
print('%d eligible (n,p) pairs with 40 < p <= %d (p^2 > 40n, p <= 25n, p not dividing n); largest n %d, largest period %d' % (len(pairs), PMAX, max(n for n, p in pairs), max(n//p for n, p in pairs)), flush=True)
out = subprocess.run(['./z3padic', '6', '2'], input=''.join('%d %d\n' % pr for pr in pairs), text=True, capture_output=True, check=True).stdout.split('\n')
viol = 0; tests = 0; tight = {}; seen = {}; byper = {}
for line in out:
    if not line.strip(): continue
    n, p, va, vb = map(int, line.split())
    x = Fr(n % p, p); i = bisect.bisect_right(ends, x); a, b, v0, v1, q, bb, f, t = CELLS[i]
    assert a < x < b
    per = n//p; w = v0 if per == 0 else v1
    tests += 1; key = (i, min(per, 3)); seen[key] = seen.get(key, 0) + 1
    s = byper.setdefault(min(per, 8), [0, 0, 0]); s[0] += 1
    m = min(va, vb)
    if m < w: viol += 1; s[1] += 1; print('VIOLATION n=%d p=%d period %d cell (%s,%s) table %d valuations (%d,%d)' % (n, p, per, a, b, w, va, vb), flush=True)
    if m == w: tight[key] = tight.get(key, 0) + 1; s[2] += 1
print('tests %d, violations %d  [%.0f s]' % (tests, viol, time.time() - t0))
for per in sorted(byper): print('   period %d%s: tests %d, violations %d, table value attained exactly in %d' % (per, '+' if per == 8 else '', *byper[per]))
for cls, name in ((0, 'period 0'), (1, 'period 1'), (2, 'period 2'), (3, 'periods >= 3')):
    ks = [k for k in seen if k[1] == cls]
    nt = [k for k in ks if k not in tight]
    print('   %s: cells sampled %d of 490; cells where the table value was attained at least once: %d; sampled but never attained: %d %s' %
          (name, len(ks), len(ks) - len(nt), len(nt), [(str(CELLS[k[0]][0]), str(CELLS[k[0]][1]), CELLS[k[0]][2 if cls == 0 else 3], seen[k]) for k in nt][:12]))
print('positive-weight cells: period 0: %d, later: %d; weight histogram v0 %s, v1 %s' % (sum(1 for c in CELLS if c[2]), sum(1 for c in CELLS if c[3]), {w: sum(1 for c in CELLS if c[2] == w) for w in range(5)}, {w: sum(1 for c in CELLS if c[3] == w) for w in range(5)}))
