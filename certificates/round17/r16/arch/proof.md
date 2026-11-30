# Explicit vertical estimates and bounded-shift independence

All logarithms here are natural. For the parameters of Giraudin §§2.1–2.3 (arXiv:2610.02912), let r and rhat have the normalizations in that paper. For n≥1,
    
    |r_n|, |rhat_n| < 10^13 exp(−325.4478457713168 n)
    0 < −q_n = qhat_n ≤ (101n+2) exp(467.6940803994603 n).

The prefactor 10^13 can be replaced by 10^12 for n≥1000. For every n≥10000, there are two indices in {n,n+2,n+4,n+6} at which the rows (q_j,p_j) have nonzero determinant. This is the finite-index independence used in the approximation theorem. It makes no claim about every adjacent determinant.

## Reflection before taking absolute values

Set t=nτ. Use Euler reflection on the three first factors 1/Gamma(t+beta_i n+1), i≤3. Their three sines cancel the square of the sine in the denominator and leave one sin(πt), up to a real sign depending linearly on n in the exponent of −1. In the mate reflect 1/Gamma(2t+31n+2) and 1/Gamma(t+1). The factor sin(π(2t+31n+2)) cancels sin(2πt) exactly. Again just one sin(πt) remains. These identities extend by continuity through removable singularities.

For either kernel the resulting Gamma factors are Gamma(n w+s)^epsilon with w=kτ+c. In the following lists each row is (epsilon,k,c,s). In addition there are the indicated scalar factorials (an)!^epsilon:
    
    First: (+,1,c,1) for c=146,123,100,169; (+,-1,-c,0) for c=0,23,46;
           (−,1,292,2). Factorials: +123 ; −146,100,54.
    Mate:  (+,2,223,2); (+,1,c,1) for c=54,77,100; (−,1,c,2) for c=200,223;
           (+,-2,-31,-1); (+,-1,0,0). Factorials: +123,123 ; −192,54.

Define F(τ)=Σ epsilon w log w + Σ_fac epsilon a log a − iπτ, and A(τ)=prod w^[epsilon(s−1/2)] prod_fac a^(epsilon/2), using principal logarithms. Let τ*=σ+iη (η>0) be a zero of F'. In the first case it is the upper root of 177τ³+86013τ²+9067866τ+303490200; for the mate use 93000τ³+22607832τ²+1186256082τ+20677318200. Indeed exp(F')=1 is precisely the respective polynomial equation after cross multiplying (in the mate the − sign is removed by the negative slopes). The verifier checks Im(F') belongs to (−.01,.01), forcing F'=0. The real parts σ are about −65.294 and −32.2135. Both contours Re t=nσ are within the original holomorphic strips at all n, since in the first −123n−1<nσ<−23n, and in the mate −77n−1<nσ<(−31n−1)/2. On both contours all the displayed w have positive real part >10.

For Re z>0 the exact Binet integral gives
log Gamma(z)=(z−1/2)log z−z+log(2π)/2+E(z), with |E(z)|≤1/(12 Re z). Indeed the remainder is the Laplace transform of ((1/2)coth(u/2)−1/u)/u, lying between zero and 1/12 by the partial fractions of coth: the kernel is 2 Σ_{j≥1} 1/(u²+4π²j²). For shift 1 use Gamma(z+1)=z Gamma(z); shifts 2 and −1 contribute in addition an error log(1+1/z) or −log(1−1/z). Its modulus is ≤1/(Re z−1) by the logarithm series. The summed signed errors satisfy |E_n(τ)|<1/n uniformly in y, as verified from Σ1/(12 Re w), all factorial sizes and the exceptional shifts. They respect complex conjugation. The n log n and n exponential factors cancel by direct summation, the Gamma and factorial powers of n sum to −2, and the elementary powers of 2π contribute (2π)². The dt and the normalization of the reflected sine give the identity
    
    r_n = ±2 n^(-1) Im J_n,
    J_n = ∫_R A(σ+iy) exp(n F(σ+iy)+E_n(σ+iy)) dy,

and the same for the mate, using its own F,A. To see the first equality, split sin πt into two exponentials; the two integrals are conjugates and have opposite coefficients. The real sign is unchanged on replacing n by n+2. The contour deformation is licensed by the pole-free strip; alternatively start on these very verticals in the definitions. Both split integrals converge separately by the global bounds below.

## Bounds valid at every index

Write x=Re w. Then Re F''=Σ epsilon x/((x/k)²+y²). All positive rows have x/|k| smaller than every negative row; the sum of x on the positive rows is at least its sum on the negative rows (the surplus is 177 in the first case and zero in the mate). Thus the real function Re F(σ+iy) is strictly concave at every real y and attains its maximum exactly at η. The rational interval checks put both maxima in (−325.4478457713170,−325.4478457713168). For |y−η|≤1 both have Re F''>.08. Consequently at distance v=|y−η|≥1 concavity gives Re F ≤ Re F*−.04−.08(v−1). The bound |A|<10^10 follows from (1+|y|)/2≤|w|≤300(1+|y|) and the listed powers (total exponents of positive powers at most 3, absolute sum of negative powers at most 5, scalar factor below 2). Together with |E_n|<1/n this gives
     
    |r_n| ≤ 2 e^(1/n) 10^10 n^(-1) [2+25e^(−.04n)/n] exp(n Re F*).

This proves both claimed numerical prefactors. All transcendental constants in the archimedean certificate are checked with outward rational arithmetic.

For q use Zudilin (arXiv:1310.1526, (21)) and Whipple. Setting t=k−1 in the sum of double residues exhibits −q=qhat as the sum of positive binomial products
     
    binom(2t−31n,192n) binom(t,54n) binom(123n,t−77n) binom(123n,t−100n),

where binomials outside their support vanish. For instance t=200n contributes. Let B(x,a)=x log x−a log a−(x−a)log(x−a). The binomial theorem gives binom(U,V)≤exp(B(U,V)). The log-rate per n is bounded by G(u)=B(2u−31,192)+B(u,54)+B(123,u−77)+B(123,u−100) at u=t/n. This is concave as a sum of concave functions and u lies in [111.5,200]. At the rational u*=178.6680707820211392337, the supporting line gives the upper bound G(u*)+100|G'(u*)|<467.6940803994603. The displayed prefactor bounds the number of nonzero terms.

## Explicit four-index sign separation

Only the first contour is needed here. Put C=F''(τ*), A*=A(τ*), F*=F(τ*). The verifier gives Re C>.10, |C|<1/4, e^(−11)<|A*|<e^(−9), |F'''|<.012, and |(log A)'|<.2 everywhere on the vertical line for the last two estimates. The error claim, valid for each n≥10000, is

    | sqrt(n) e^(−nF*) J_n / A* − sqrt(2π/C) | < .12.

Indeed, for |v|≤1, expand F(τ*+iv)=F*−Cv²/2+R with |R|≤.002|v|³ by the integral remainder on this line. Lipschitz control gives |log(A(τ*+iv)/A*)|≤.2|v| for its continuous branch. Put u=√n v. The local integrated error is at most
     
    2 ∫_R exp(−.048 u²)
        [ (.2|u|+.002|u|³)/sqrt(n)+1/n ] du
    < 11/sqrt(n)+17/n.

This uses |exp(z)−1|≤|z|exp(|z|) and exp(.2+1/n)<2. The two omitted tails in these scaled units have sum at most
     
    2·10^10 exp(11+1/n) exp(−.04 n)/(.08 sqrt(n))
       + 20 exp(−.05 n)/sqrt(n) < .001.

The second tail bound uses Re C>.1 and v²≥1+2(|v|−1) outside the local region. The complex Gaussian integral equals sqrt(2π/C), with the root having positive real part, by analytic continuation from real C>0. Thus the claimed error is <.12 and the main term has modulus >5. This is a finite inequality, including when the imaginary part of the main term nearly vanishes.

Write θ=Im F*. The verifier gives −1.603<2θ−134π<−1.599. The four arguments of the main term at n,n+2,n+4,n+6, modulo 2π, therefore have all successive circular gaps <1.61. One is within .805 radians of π/2 and another within .805 of −π/2. Their sines have opposite signs and absolute value >.6, which the above error cannot reverse. The outer scalar and sign in the identity for r_n are common in sign at these four indices. Since q_j<0 at every j, two proportional rows at opposite signs of r_j=q_j ζ(2)−p_j are impossible. This proves the stated independence in each six-step window.
