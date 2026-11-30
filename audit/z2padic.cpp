// Round 17 zeta(2): my own p-adic evaluator of the row (A, B), A = sum c_j, B = sum c_j H2_{j+eta} + J_eta(W), eta = ETA*n.
// For each input line "n p" (p prime, p^2 > 24n) prints  n p  v_p(A)  v_p(p^2 B)  computed modulo p^MM (capped at MM).
#include <cstdio>
#include <cstdlib>
#include <cassert>
#include <vector>
typedef unsigned long long u64; typedef unsigned __int128 u128;
static u64 MOD;
static inline u64 mm(u64 a, u64 b) { return (u64)((u128)a * b % MOD); }
static inline u64 ad(u64 a, u64 b) { u64 c = a + b; return c >= MOD ? c - MOD : c; }
static inline u64 sb(u64 a, u64 b) { return a >= b ? a - b : a + MOD - b; }
static u64 pw(u64 a, u64 e) { u64 r = 1 % MOD; while (e) { if (e & 1) r = mm(r, a); a = mm(a, a); e >>= 1; } return r; }
int main(int argc, char** argv) {
    int MM = argc > 1 ? atoi(argv[1]) : 6; long ETA = argc > 2 ? atol(argv[2]) : 2;
    long n, p;
    while (scanf("%ld %ld", &n, &p) == 2) {
        MOD = 1; for (int i = 0; i < MM; i++) { assert(MOD < (u64) 9e18 / (u64) p); MOD *= (u64) p; }
        assert((long long) p * p > 24LL * n);
        u64 phi = MOD / p * (p - 1);
        long N = 11 * n, d = 13 * n - 1, eta = ETA * n, TOP = 24 * n + 2;
        std::vector<u64> fu(TOP + 1), ifu(TOP + 1), un(TOP + 1), pin(TOP + 1); std::vector<int> fv(TOP + 1), uv(TOP + 1);
        fu[0] = 1; fv[0] = 0; un[0] = 0; uv[0] = 0;
        for (long m = 1; m <= TOP; m++) { long x = m; int v = 0; while (x % p == 0) { x /= p; v++; } assert(v <= 1); un[m] = (u64) x % MOD; uv[m] = v; fu[m] = mm(fu[m - 1], un[m]); fv[m] = fv[m - 1] + v; }
        ifu[TOP] = pw(fu[TOP], phi - 1);
        for (long m = TOP; m >= 1; m--) ifu[m - 1] = mm(ifu[m], un[m]);
        std::vector<u64> ppow(4 * MM + 8); ppow[0] = 1 % MOD; for (size_t i = 1; i < ppow.size(); i++) ppow[i] = mm(ppow[i - 1], (u64) p);
        // pin[m] = p/m as a p-adic integer (m >= 1)
        for (long m = 1; m <= TOP; m++) { u64 iu = mm(ifu[m], fu[m - 1]); pin[m] = uv[m] ? iu : mm(iu, (u64) p); }
        auto binom = [&](long x, long y) -> u64 {
            if (y < 0 || x < y || x < 0) return 0;
            int v = fv[x] - fv[y] - fv[x - y]; assert(v >= 0);
            if (v >= MM) return 0;
            return mm(mm(mm(fu[x], ifu[y]), ifu[x - y]), ppow[v]); };
        // F(s) for s in [-eta, N]
        long S0 = -eta, S1 = N; std::vector<u64> Fv(S1 - S0 + 1);
        for (long s = S0; s <= S1; s++) { u64 f = 1; for (int u = 9; u <= 11; u++) { long x = s + u * n; assert(x >= 0); f = mm(f, binom(x, 8 * n)); } Fv[s - S0] = f; }
        std::vector<u64> bj(N + 1), cj(N + 1);
        u64 A = 0;
        for (long j = 0; j <= N; j++) { u64 b = binom(N, j); if (j & 1) b = sb(0, b); bj[j] = b; cj[j] = mm(b, Fv[j - S0]); A = ad(A, cj[j]); }
        // p*H1 and p^2*H2 tables
        std::vector<u64> pH1(TOP + 1), T2(TOP + 1); pH1[0] = 0; T2[0] = 0;
        for (long m = 1; m <= TOP; m++) { pH1[m] = ad(pH1[m - 1], pin[m]); T2[m] = ad(T2[m - 1], mm(pin[m], pin[m])); }
        u64 B = 0;
        for (long j = 0; j <= N; j++) B = ad(B, mm(cj[j], T2[j + eta]));
        // p*W(s), s = -eta .. -eta+d
        std::vector<u64> W(d + 1);
        for (long i = 0; i <= d; i++) {
            long s = -eta + i; assert(s <= S1); u64 Fs = Fv[s - S0], acc = 0;
            for (long j = 0; j <= N; j++) {
                u64 term;
                if (s == j) { u64 hs = 0; for (int u = 9; u <= 11; u++) { hs = ad(hs, pH1[j + u * n]); hs = sb(hs, pH1[j + (u - 8) * n]); } term = mm(Fv[j - S0], hs); }
                else { long m = s - j; u64 df = sb(Fs, Fv[j - S0]); if (m > 0) term = mm(df, pin[m]); else term = sb(0, mm(df, pin[-m])); }
                acc = ad(acc, mm(bj[j], term));
            }
            W[i] = acc;
        }
        u64 J = 0;
        for (long v = 0; v <= d; v++) {
            u64 t = mm(W[0], pin[v + 1]); J = (v & 1) ? sb(J, t) : ad(J, t);
            for (long i = 0; i + v < d; i++) W[i] = sb(W[i + 1], W[i]);
        }
        B = ad(B, J);
        auto val = [&](u64 x) { if (x == 0) return MM; int v = 0; while (x % (u64) p == 0) { x /= (u64) p; v++; } return v; };
        printf("%ld %ld %d %d\n", n, p, val(A), val(B)); fflush(stdout);
    }
    return 0;
}
