# An exact Barnes realization of the zeta(2) CMF four-block formula

The rational row (a_n,b_n) is defined outright by the finite formulas in the next section. (It is the four-block zeta(2) row first written down by Leibtag et al., arXiv:2610.27799 §6.3 and Appendix B.3; in their normalization (a_n,b_n)=(C_n q_n/2,C_n p_n/2) with C_n=binom(9n,8n)binom(10n,8n)binom(11n,8n). No result of that preprint is used here.) The following archimedean estimates hold:
   
    |a_n| ≤ exp(38.16873290960620 n)                         for n≥1,
    |a_n zeta(2)−b_n| < exp(−24.46784213193003 n)             for n≥1000.
    
For n≥1 the second estimate holds with prefactor 10^7. At any n≥1000 the block {n,n+2,n+4} contains an independent pair. This supplies an all-index analytic route in place of the asymptotic dual matrix argument. The divisibility of the row is proved independently in r17/z2base/proof.md: lcm(1..12n) lcm(1..13n) (a_n,b_n) is integral, with the prime deletions stated there. The joins keep a conservative extra factor two in the clearing multiplier.

## Identity of the rational coefficients

Let M=11n, B_j=(−1)^j binom(M,j), P(s)=prod_{u=9,10,11}binom(s+un,8n), c_j=B_j P(j), S(s)=sum_j B_j(P(s)−P(j))/(s−j). All sums here run j=0,...,M; each quotient is a polynomial. For any integer 2n≤eta≤9n the published companion four-block formula (public release python/zeta2/companion.py, functions divided_sum, J_eta and closed_form_readout) is
    
    a_n=Σ c_j,
    b_n=Σ c_j H^(2)_{j+eta} + J_eta(S),
    J_eta(S)=Σ_{h≥0} (−1)^h Δ^h S(−eta)/(h+1).
    
These formulae define the row; the companion code is cited for provenance only. Consider the rational function
    
    R(t) = [(11n)!/(8n)!^3] · prod_{v=2,1,0}(t+vn+1)_{8n} / (t+11n+1)_{11n+1},
    L = (1/2πi) int_↑ (π/sin πt)^2 R(t) dt.
    
With s=−t−11n−1 and Re s=−eta−1/2, (11n)!/(−s)_{11n+1}=−Σ B_j/(s−j) and the numerator factors divided by the factorials equal P(s). Therefore R(t)=−Σ c_j/(s−j)−S(s). Integer translation/reflection leaves the squared-sine kernel invariant; dt=−ds and reversal of endpoints restores the upward integral. The transform of 1/(s−j) equals −(zeta(2)−H^(2)_{j+eta}): replace s by −v−eta and close the contour Re v=1/2 to the right, summing the derivative at every positive integer. For S use Newton interpolation in the polynomials binom(s+eta,h). With u=1−v these become binom(u−1,h) on Re u=1/2, whose squared-sine transforms are (−1)^h/(h+1). To prove this last identity, integrate (1+x)^(u−1) on that line for −1<x<0 and sum the double-pole residues to its right; the value is log(1+x)/x. The integrals are holomorphic in a small disk around x=0 by uniform exponential damping, so extract the coefficient of x^h. Right edges can be taken half-integral; for the resolvent their integrals vanish as O(1/right edge) and for the generating function they decay geometrically. This proves L=a_n zeta(2)−b_n exactly for every n. In particular the arbitrary shift eta disappears. 

## Sharp upper bound on the coefficient

For variables X_u indexed by u=9,10,11 put T=∏(1+X_u). The binomial theorem gives
    
    (−1)^M a_n = [∏ X_u^(8n)] (∏(1+X_u)^(un)) (T−1)^(11n).
    
The polynomial has nonnegative coefficients and the indicated coefficient is strictly positive. For example (T−1)^(11n) contributes (X_9)^(4n)(X_10)^(4n)(X_11)^(3n), and the other factors supply the remaining powers. Evaluating the whole polynomial at X_u=8/(u+d−8), d=16.77620639524419 exactly rational, and dividing by the corresponding monomial gives |a_n|≤exp(38.16873290960620 n) by the rational logarithm tests. This also gives the exact sign of a_n.

## The two-sided contour

In the notation of ../../arch/proof.md this is a first Zudilin kernel with α=(10,9,8,11) and β=(2,1,0,22), with its exterior sign omitted. Reflect the first three reciprocal gamma factors. The signed Gamma(n(kτ+c)+s) rows are the four (+,1,α,1), three (+,−1,−β,0) for β=2,1,0, and (−,1,22,2). The factorial scalars are +11 and −8,−8,−8. Define F,A,J as in the first Whipple kernel. The original contour lies in the pole-free strip −9n−1<Re t<−n (removability at integers in the common gap also follows directly from the zeros). This strip contains both the contour induced by eta and the upper saddle's vertical. The exact transformed expression is
     
    L=±2 n^(−1) Im J_n,       J_n=∫ A exp(nF+E_n) dy,        |E_n|<1/n.
    
The sign is fixed on replacing n by n+2. The upper saddle is the nonreal upper root of 13τ³+471τ²+3338τ+7920. Substitution in the logarithmic derivative, whose exponential is 1, certifies F'=0 from |Im F'|<.01. On its vertical, all positive w have smaller real parts than the sole negative-sign w, and their real-part surplus is 13, giving Re F''>0 everywhere. Along the line Re F(σ+iy) thus takes its unique global maximum at the saddle. The exact checker bounds that maximum between −24.46784213193006 and −24.46784213193003.

At the saddle, Re C>1.28, |C|<1.30, C=F''(*), and e^(−5)<|A*|<e^(−4). Throughout the line |F'''|<.53, |(log A)'|<1. On |v|=|y−η|≤.5 the curvature bound Re F''>1.28−.53/2>1 follows. Outside,
     
    Re F ≤ Re F* − .125 − .5(|v|−.5).
    
Also |A|≤10^4 everywhere: all 2<Re w<18, the total positive power in A is 2, the total absolute negative power is 3 and the scalar factor is <1. The upper bound with prefactor 10^7 follows directly by integrating on the middle interval and the two tails.

For n≥1000 one again has 
     
    |sqrt(n) exp(−nF*) J_n / A* − sqrt(2π/C)| < .2.

On |v|≤.5, the cubic Taylor error is ≤.09|v|³ and the logarithmic amplitude error ≤|v|+1/n. With u=√n v the scaled absolute error is bounded by 
    
    2 ∫_R exp(−.5 u²) [ (|u|+.09|u|³)/sqrt(n)+1/n ] du
    < 4.8/sqrt(n)+5.1/n.
    
Here the constants follow from Re C/2>.64 and .09|v|≤.045 and exp(.5+.001)<2. The two omitted tails cost <.001 using their bounds 2·10^4 exp(5+1/n)exp(−.125 n)/(.5√n) and 4 exp(−.16n)/√n, respectively. The claimed .2 bound follows. Substitution of |A*|<exp(−4), |sqrt(2π/C)|<2.3 into the exact integral removes the prefactor for n≥1000.

Finally 2 Im F* modulo 2π belongs to (2.0858,2.0859). The three phases at n,n+2,n+4 thus have maximal successive circular gap below 2.113. Two phases lie within 1.057 radians of π/2 and −π/2 respectively, giving imaginary parts of opposite signs and modulus greater than .48 sqrt(2π/1.30) in saddle units. The .2 error cannot reverse either sign. Since sign a_n is fixed within the block, the respective rows are independent.
