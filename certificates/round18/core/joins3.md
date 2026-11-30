# A stronger all-denominator exponent at the optimal zeta(3) multiplier

For all integers p and q≥1,

    |q zeta(3)−p| ≥ (zeta(3)−1) q^(−4.314314718127).

The optimality asserted is solely that of the multiplier: at q=p=1 equality is required. This improves the Round 17 linear exponent at that multiplier (4.314329691). This practical calculation is independent of the sharp clearing refinement in refined_join.md. The proof uses only the banked, self-contained Round 17 estimates plus the argument below. Logs in this note are natural.

**Inputs.** Put U=87.053512862758, H=63.247508980372, c=34.965, κ=6. The banked practical mesh and its tail bound the absolute clearing multiplier by κ exp(cj) for j≥400000. The banked CF bound is |qζ(3)−p|>1/(2q^(5/2)) for 2≤q≤2^(2^24). The positive coefficient A_j is the sum for integers i=3j,...,21j of the products

    binom(19j,i−2j) binom(20j,i−3j)
      prod over T=13,15,17 of binom(i+Tj,13j).

The banked entropy majorant for each summand is e^(jG(i/j)), with max G ≤ U. Its derivative is the logarithm of the product odds tested by joins3.py. The unscaled Gaussian error from Round 17 gives |r_j|< (1/100)j^(−2)e^(−Hj), j≥1000: the reported contour representation contributes sqrt(2π) j^(−3/2), and the normalized saddle integral contributes at most (3+.12) j^(−1/2) e^(−7) e^(−Hj). The product of these constants is below 1/100. In each block of indices {n,n+2,n+4}, n≥1000, there are two independent rational rows.

**A sharper coefficient prefactor.** In the open interval 3<x<21 the three numerator binomials give negative terms in G'' and the other two give

    −1/(x−2)−1/(21−x)−1/(x−3)−1/(23−x) ≤ −4/19−4/20 < −2/5.

The odds at 6 and 18 lie on opposite sides of 1. At the maximizer x*∈(6,18), the derivative vanishes, whence G(x)≤U−(x−x*)²/5 on the closed interval by continuity. For any binomial coefficient with 0<k<N and p=k/N, its ratio to the entropy majorant is at most sqrt(π/(8Np(1−p))). Indeed the binomial probability of k is a Fourier coefficient of (1−p+p exp(it))^N. The absolute value is bounded by integrating exp(−2Np(1−p) t²/π²) on the whole real line with measure dt/(2π), using sin(|t|/2)≥|t|/π on [−π,π]. In the range x=i/j∈[4,20] every binomial has k≥j and N−k≥j, so that Np(1−p)≥j/2. Each of the five factors gains at least a factor j^(−1/2), since π<4. Outside that range, |x−x*|≥2 and exp(−j(x−x*)²/10)≤exp(−2j/5)≤j^(−5/2) for j≥400000 (at the first index check once; (log j)/j decreases). In both cases the individual summand is at most

    j^(−5/2) exp(Uj) exp(−(i−jx*)²/(10j)).

On each side of the maximum a decreasing Gaussian sum is bounded by its integral plus one endpoint term. The sum over all integers is thus ≤2+sqrt(10πj)≤8sqrt(j). Therefore uniformly A_j≤8 j^(−2)e^(Uj).

**The join.** Write D=H−c, v=U+c, τ=v/D, E=1/100, A=8, a=203/250, N=411170 and L=2^24 log 2. For q>exp L let

    n = ceil((log q + log(κE/a) − 2 log N)/D).

The lower cutoff n>N is checked by rational logs. Select j∈{n,n+2,n+4} with nonzero integer determinant for the cleared row (Q_j,P_j) against (q,p). Then q|Q_jζ(3)−P_j|<a since j≥n>N. Consequently

    |qζ(3)−p| > (1−a)N²/(κA) exp(−v(n+4))
              ≥ (1−a)N²/(κA) exp(−5v) (aN²/(κE))^τ q^(−τ).

The determinant inequality follows from 1≤|qP_j−pQ_j|≤q|Q_jζ(3)−P_j|+|Q_j| |qζ(3)−p|. Let β=203/1000>ζ(3)−1 (sum 2..30 with the integral tail). The verifier checks

    τ + [5v + log(β κ A/(1−a)) − 2 log N
                         + τ(log(κE/a)−2 log N)]/L < 4.314314718127.

The bracket is positive. Since log q>L this proves the advertised bound in the tail. The CF input gives it on all remaining q≥2 as 4.314314718127>5/2 and β<1/2. At q=1 the unique closest integer is 1, so equality occurs exactly there. All log comparisons in the join are rational enclosures via 48 terms of the scaled atanh series.
