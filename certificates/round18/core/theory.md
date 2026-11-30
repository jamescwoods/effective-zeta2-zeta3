# Three auxiliary certificates

## Degree-deficit curvature and a replacement tail estimate

Let the scaled real zero intervals be (l_i,r_i] and the scaled pole intervals
[s_j,t_j], with multiplicities carried by the interval list. Put L=sum(r_i-l_i),
M=sum(t_j-s_j), and delta=M-L. At a pole-free vertical line Re z=sigma,
the second derivative of the limiting logarithmic action is
```
Phi'' = sum_i [1/(z-l_i)-1/(z-r_i)]
      - sum_j [1/(z-s_j)-1/(z-t_j)].
```
This follows by differentiating the log-product integrals twice. Reflection adds branch-dependent linear functions to the leading action; they have zero second derivative. For x=sigma-endpoint, with endpoint signs given above,
sum sign*x=L-M. Writing z=sigma+iy gives the exact identity
```
y² Re Phi'' = -delta - sum sign*x³/(x²+y²).
```
For delta>0, all y² > 2 sum |x|³ / delta give Re Phi'' < -delta/(2y²).
Thus a globally positive real part on one such line is impossible on this class.

An all-index substitute for the *outer tail* is as follows. In an exact finite product, let Z,D count the zeros and poles with multiplicity, and let H bound every scaled pole distance from the line. Write the rational factor as G_n, with its normalization absorbed. For every y>0,
```
(d/dy)log|G_n(n(sigma+iy))| <= Z/y - D*y/(H²+y²).
```
Differentiate the squared distances to each real zero/pole to obtain this bound. Choose rational Y>=1 satisfying (D-Z)Y²>=Z H². The right hand side is then nonpositive throughout y>=Y. For fixed interval rays having delta>0, Z=nL,D=nM+2, so Y²>=L H²/delta suffices at every n. With the (pi/sin(pi t))² kernel, normalization 1/(2pi i), and both conjugate tails, the sum of the absolute tail integrals is at most
```
2 |G_n(n(sigma+iY))| exp(-2pi nY)/(1-exp(-2pi nY))².
```
Indeed |sin(pi n(sigma+iy))| >= (exp(pi n y)-exp(-pi n y))/2. Integrate the majorant and use conjugation for the lower tail. This leaves the central integral and phase-separation determinant as separate problems.

## Test for a direct well-poised identification

For the supplied zeta(3) ray let j=3n+k range over [3n,21n]. Up to its common normalization its double coefficient is
```
a_j = binom(19n,j-2n) binom(20n,j-3n)
      prod_{v in {13,15,17}} binom(j+v n,13n).
```
The quotient a_{j+1}/a_j is prod(k+u)/prod(k+b), with
```
U = {-18n,-20n,16n+1,18n+1,20n+1}
B = {1,n+1,3n+1,5n+1,7n+1}.
```
These lists are disjoint for n>=1. Direct well-poising, including the implicit lower parameter 1, requires the lower list to be the reflection of the upper in a common center. In particular min U+max B=max U+min B. The two extremal sums here are 1-13n and 20n+2. Adding cancelling numerator/denominator parameter pairs does not change the signed divisor; if it was antisymmetric under reflection before reducing, it must stay so after reducing. Reordering parameters, translating the summation index or reversing its finite order cannot repair the discrepancy. A transformation to a different representation is outside this test.

## Scaled constants and best multiplier for pi²

Use the practical Round 18 zeta(2) bound with t=3.598933190332 and its finite bridge
|m zeta(2)-p|>1/(2m^(5/2)) for 2<=m<=2^B, B=2^24.
Put c=10-pi² and T=3.5989337 (so T−t>1/2000000).
At q=1 the closest integer to pi² is 10. For 2<=q<32 the exact certificate checks dist(q*pi²,Z)*q³ > c by enclosing pi with the alternating Machin formula. For q>=32 and 6q<=2^B use the bridge at m=6q. This suffices since q^(T-5/2)>=q>=32>2 c·6^(5/2).
For 6q>2^B one has q^(T-t)>2^8 since B-3>16000000. Also 6^t<6^(18/5)<640 and (2-zeta(2))*256 > 640 c. Hence the inherited optimal-multiplier inequality at m=6q proves |q*pi²-p|>c q^(-T) here. The prefactor is best possible; no optimality of T is asserted.

With the sharper inherited exponent tau=3.589896838948116 and C=2^(-2^199), the bound |q*pi²-p|>C 6^(-tau) q^(-tau) follows immediately. In both directions rational rescaling preserves the irrationality exponent, so mu(pi²)=mu(zeta(2)). For coprime positive integers a,b, put alpha=pi sqrt(a/b). If |p/q-alpha|<1, factor
```
 |6a q² zeta(2)-b p²| = b |q alpha-p| |q alpha+p|,
 |q alpha+p| < q(2alpha+1).
```
Apply the inherited inequality at m=6a q². If |p/q-alpha|>=1 the conclusion is immediate. This proves the explicit lower bound
```
 |q alpha-p|> C q^(-(2 tau+1))/(b(2alpha+1)(6a)^tau).
```
Thus mu(alpha)<=2 mu(zeta(2))<=9.179793677896232, using the same factorization with every exponent above mu(zeta(2)). This is a uniform-in-form upper bound; individual choices of d can have substantially stronger constructions.
