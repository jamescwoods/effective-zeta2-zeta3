# A small improvement on the original three-numerator zeta(3) ray

This result depends on the proved Round 17 row divisibility and finite-index
bounds, with the original index onset N=2^192, h=63.247508980372,
U=87.053512862758. It needs neither a new prime window nor a conjecture
about any of the new kernels. The inputs are the pointwise divisibility
table and the Round 17 bounds in sections 4–5 of its main paper.

The directed upper clearing rate is at most 34.908510589923184, improving
34.908510595529. The resulting all-q bound is
|q zeta(3) − p| > 2^(−2^200) q^(−4.303681512392), q≥1.
The sharper directed upper ceiling for the irrationality exponent is
5.303681512391999. These figures improve the previous exponent by about
1.05e−9. The optimal-prefactor join uses a different onset and does not
follow with the improved exponent.

Use the audited R17 normalized head and tail component table, equivalently
the contiguous runs at each positive level on columns 3 and 4. The base
cost including the exclusion of p|n is 75(1+ε)+10^−12, with
ε=2.46e−12 as in Round 17. The initial term for each head arc (a,b) is
the same (1−ε)/a−(1+ε)/b. For a tail arc (a,b), use the same lower
estimate (1−ε)/(j+a)−(1+ε)/(j+b) in each period 1≤j<T=16000, summing
with directed integer rounding to 10^−22. For T≤j<J=10^10 the ideal
difference of reciprocals is (b−a)/((j+a)(j+b)), bounded below by
(b−a)/(j+s)^2 where s=(a+b)/2. By convexity, the trapezoidal integral
upper bound for f(x)=(x+s)^−2 gives
Σ_{j=T}^{J−1} f(j) ≥ ∫_T^J f(x)dx + (f(T)−f(J))/2.
Subtract 28ε for the remaining endpoint errors of this arc since
Σ_{j=T}^{J−1} j^−1 < 1/T+log(J/T)<14. The last comparison follows
from e>8/3 and (8/3)^14(1−1/T)>J/T. The same cutoff inequalities as in
Round 17 cover sqrt(40n) and exp(100). Summing the resulting rational
lower bounds gives the upper clearing cost c, printed as a single exact
fraction by the verifier.

The rank, coefficient and error estimates of Round 17 hold throughout the
join, with κ=6. Since log(18n+1)/n decreases and N=2^192, set
u=U+198/N. Let n=max(N,ceil(log(12q)/(h−c))). Among n,n+2,n+4 there is a
row with nonzero integer determinant against the input pair; the cleared
error times q is <1/2 by construction. Hence |qζ(3)−p|>1/(12 exp((u+c)(n+4))).
Use n+4≤N+5+log(12q)/(h−c), μ=1+(u+c)/(h−c), log 12<3,
log 2>2/3; refine.py checks 3μ+(u+c)(N+5)<(2/3)2^200. This proves the
all-q claim. All calculations in the verifier are rational or integer.

## Zeta(2)

Both banks of components have the same weight in every period: first the
Round 17 base carry (r17_z2_carry.tsv), then one extra unit on the six
proved shells (r17_z2_shells.tsv). We sum these weights before taking
contiguous superlevel arcs. This avoids charging a prime-distribution error
for a redundant internal division. An internal nonintegral rational wall
cannot be hit by an eligible prime p>40 not dividing n, since its
denominator is at most 40. Excluding p|n entirely costs at most 4 log n/n,
below the same 10^−12 allowance at n≥2^192, and the initial base now costs
25(1+ε). The shell boundaries also satisfy this bound on their denominators.
Within each arc apply the exact head and tail bounds above. The resulting
clearing rate is at most 10.821222776688819. Use κ=2,
u=38.16873290960620 and h=24.46784213193003 (no subexponential prefactor),
all from the banked rank-and-contour theorem. Take the same maximum rule with
log(4q) in the numerator, use log 4<2, and verify against 2^199 log 2 as
in refine.py. The all-q exponent μ is at most 4.589896838991088. These
headlines do not alter the optimal-prefactor finite join.
