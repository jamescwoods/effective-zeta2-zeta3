// My own single-prime p-adic evaluator for the double-pole zeta(3) rows of
//   F_n(t) = prod_{u in Z} (t-(L+u)n)_{Ln} / [(t+P1 n)_{M1 n+1} (t+P2 n)_{M2 n+1}],   C = (M1 n)!(M2 n)!/((Ln)!)^3
// (Round 17 kernel: L = 13, Z = {0,2,4}, P1 = 2, M1 = 19, P2 = 3, M2 = 20).
// For each input line "n p" prints  n p  v_p(C Q)+3  v_p(p^3 C P)  computed modulo p^MM (capped), with eta = ETA*n.
// Everything is done with unit parts and exponents of factorials; all harmonic indices are below p^2 (asserted).
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <cassert>
typedef unsigned long long u64; typedef unsigned __int128 u128; typedef __int128 i128;
static u64 MOD;
static inline u64 mm(u64 a, u64 b) { return (u64) ((u128) a * b % MOD); }
static inline u64 add(u64 a, u64 b) { u64 s = a + b; return s >= MOD ? s - MOD : s; }
static inline u64 sub(u64 a, u64 b) { return a >= b ? a - b : a + MOD - b; }
static u64 inv(u64 a) { i128 t = 0, nt = 1, r = MOD, nr = a % MOD; while (nr) { i128 q = r / nr; i128 x = t - q * nt; t = nt; nt = x; x = r - q * nr; r = nr; nr = x; } assert(r == 1); if (t < 0) t += MOD; return (u64) t; }
static u64 ipow(u64 b, int e) { u64 r = 1; while (e-- > 0) r = mm(r, b); return r; }
int main(int argc, char** argv) {
    int MM = argc > 1 ? atoi(argv[1]) : 6; long ETA = argc > 2 ? atol(argv[2]) : 2;
    const long L = 13, Z[3] = {0, 2, 4}, P1 = 2, M1 = 19, P2 = 3, M2 = 20;
    long n, p;
    while (scanf("%ld %ld", &n, &p) == 2) {
        MOD = 1; for (int i = 0; i < MM; i++) { assert(MOD < (u64) 9e18 / (u64) p); MOD *= (u64) p; }
        long top = (P2 + M2 + L + Z[2]) * n;                       // largest factorial argument and harmonic index (40n)
        assert((i128) p * p > top);
        std::vector<u64> un(top + 1), iu(top + 1), strip(top + 1); std::vector<int> ex(top + 1);
        un[0] = 1; ex[0] = 0;
        for (long i = 1; i <= top; i++) { long s = i; int e = 0; while (s % p == 0) { s /= p; e++; } strip[i] = (u64) s % MOD; un[i] = mm(un[i - 1], strip[i]); ex[i] = ex[i - 1] + e; }
        iu[top] = inv(un[top]); for (long i = top; i >= 1; i--) iu[i - 1] = mm(iu[i], strip[i]);
        // p H1, p^2 H2, p^3 H3 as p-integral residues
        std::vector<u64> h1(top + 1), h2(top + 1), h3(top + 1); h1[0] = h2[0] = h3[0] = 0;
        u64 pp = (u64) p % MOD, pp2 = mm(pp, pp), pp3 = mm(pp2, pp);
        for (long i = 1; i <= top; i++) {
            u64 r = mm(un[i - 1], iu[i]);                           // 1/strip(i)
            u64 r2 = mm(r, r), r3 = mm(r2, r);
            if (i % p == 0) { h1[i] = add(h1[i - 1], r); h2[i] = add(h2[i - 1], r2); h3[i] = add(h3[i - 1], r3); }
            else { h1[i] = add(h1[i - 1], mm(pp, r)); h2[i] = add(h2[i - 1], mm(pp2, r2)); h3[i] = add(h3[i - 1], mm(pp3, r3)); }
        }
        auto binu = [&](long a, long b) { return mm(un[a], mm(iu[b], iu[a - b])); };
        auto bine = [&](long a, long b) { return ex[a] - ex[b] - ex[a - b]; };
        u64 half = inv(2); long eta = ETA * n;
        u64 Q = 0, T = 0;
        for (long j = P1 * n; j <= (P2 + M2) * n; j++) {
            bool in1 = j <= (P1 + M1) * n, in2 = j >= P2 * n;
            u64 u = 1; int e = 0;
            for (int z = 0; z < 3; z++) { u = mm(u, binu(j + (L + Z[z]) * n, L * n)); e += bine(j + (L + Z[z]) * n, L * n); }
            assert(j + eta <= top);
            if (in1 && in2) {                                       // double pole: a_j and p b_j = a_j (p L_j)
                u = mm(u, mm(binu(M1 * n, j - P1 * n), binu(M2 * n, j - P2 * n))); e += bine(M1 * n, j - P1 * n) + bine(M2 * n, j - P2 * n);
                u64 a = mm(u, ipow(pp, e));                         // e >= 0 because a_j is an integer
                u64 Lj = 0;
                for (int z = 0; z < 3; z++) Lj = add(Lj, sub(h1[j + Z[z] * n], h1[j + (L + Z[z]) * n]));
                Lj = add(Lj, sub(h1[j - P1 * n], h1[(P1 + M1) * n - j])); Lj = add(Lj, sub(h1[j - P2 * n], h1[(P2 + M2) * n - j]));
                Q = add(Q, a);
                T = add(T, mm(a, h3[j + eta])); T = add(T, mm(mm(a, Lj), mm(h2[j + eta], half)));
            } else {
                // simple pole: C B_j, sign and factorial quotient
                int sgn; int e2 = e; u64 u2 = u;
                if (in1) {                                          // P1 n <= j < P2 n
                    u2 = mm(u2, binu(M1 * n, j - P1 * n)); e2 += bine(M1 * n, j - P1 * n);
                    long a1 = M2 * n, b1 = P2 * n - j - 1, c1 = (P2 + M2) * n - j;   // (M2 n)! (P2 n - j - 1)! / ((P2+M2) n - j)!
                    u2 = mm(u2, mm(un[a1], mm(un[b1], iu[c1]))); e2 += ex[a1] + ex[b1] - ex[c1];
                    sgn = ((j + n) % 2 == 0) ? 1 : -1;
                } else {                                            // (P1+M1) n < j <= (P2+M2) n
                    u2 = mm(u2, binu(M2 * n, j - P2 * n)); e2 += bine(M2 * n, j - P2 * n);
                    long a1 = M1 * n, b1 = j - (P1 + M1) * n - 1, c1 = j - P1 * n;   // (M1 n)! (j - (P1+M1) n - 1)! / (j - P1 n)!
                    u2 = mm(u2, mm(un[a1], mm(un[b1], iu[c1]))); e2 += ex[a1] + ex[b1] - ex[c1];
                    sgn = ((j + n) % 2 == 0) ? -1 : 1;
                }
                assert(e2 >= -1);
                u64 pb = mm(u2, ipow(pp, e2 + 1));                  // p * C B_j
                if (sgn < 0) pb = sub(0, pb);
                T = add(T, mm(pb, mm(h2[j + eta], half)));
            }
        }
        auto val = [&](u64 x) { if (x == 0) return MM; int v = 0; while (x % (u64) p == 0) { x /= (u64) p; v++; } return v; };
        printf("%ld %ld %d %d\n", n, p, val(Q) + 3, val(T));
    }
}
