# Finite continued-fraction cover for both zeta constants

For either xi = zeta(2) or xi = zeta(3) we certify
|q xi - p| > 1/(2 q^(5/2)) for 2 <= q <= 2^(16777216), for every integer p.
No floating-point continued fraction or unchecked comparison decides a band.

First take the lower endpoint a/d of a dyadic enclosure of width 1/d,
d=2^440. Between consecutive convergent denominators Q,Q' of a/d, we have
|q a/d - p| >= |Q a/d - P| for Q <= q < Q', by best approximation of the
second kind. With u=min(2^64,Q'-1) and t=max(2,Q), the integer check
4 t^5 (|Q a-P d|-2^64)^2 > d^2 and the positive sign of the bracket
give the bound simultaneously for t <= q <= u. Repeated initial
denominators give empty intervals. The check ends when Q'>2^64.

In the remaining bands let 2^j <= q <= 2^u. We produce a reduced P/Q with
Q>2^u, 2 bitlength(Q)<=5j and 2^(u+1)|Q xi-P|<1, using both endpoints
of the dyadic enclosure. Thus k=Qp-qP is a nonzero integer and
Q|q xi-p| >= 1-q|Q xi-P| > 1/2. Since Q < 2^(5j/2) <= q^(5/2) this
proves the claim. GMP half-GCD is only a fast way of proposing witnesses.
No structural assumption about its output enters the integer tests.

For zeta(2), zeta_cf.cpp encloses pi^2/6 using outward MPFR operations.
For zeta(3) it uses Amdeberhan & Zeilberger's final accelerated series
in *Faster and faster convergent series for zeta(3)*,
https://www.math.tulane.edu/~tamdeberhan/papersps/FAST.PDF .
The term is (205j^2+250j+77) times (-1)^j (j!)^10/[64 ((2j+1)!)^5].
Its absolute magnitude decreases: the ratio of the polynomial at j+1 and j
is at most 532/77 < 7, and the factorial ratio is ((j+1)/(4j+6))^5 < 4^-5.
Two consecutive partial sums bracket the limit and yield the same dyadic
floor at precision 2u+1024 for the largest u. Binary splitting evaluates
both endpoints as integers. The independent Python path instead uses a
directly rounded MPFR zeta or the optional Arb interval evaluation.

Long C++ outputs are bridge2_long.out and bridge3_long.out. Both have 31
bands and end at log2 q=16777216; minimum surplus 5j-2 bitlength(Q) is
88 and 92, respectively. On 64-bit Linux build with:
    g++ -O3 -std=c++17 zeta_cf.cpp -lgmpxx -lgmp -l:libmpfr.so.6 -o zeta_cf
    ./zeta_cf 2 16777216
    ./zeta_cf 3 16777216
A third (optional) argument writes the full hexadecimal P,Q witnesses. The
default verifier uses a smaller precision in addition to local exact
arithmetic. Use --full for the certified endpoints.
