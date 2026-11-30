# Independent Barnes contour and exact row audit

The script specifies the complete roots (factors t+c), pole shifts (denominator factors t+k), and rational normalizations for every demonstration. It checks indices 1 through 8 exactly and can certify the integral at indices 1 and 2 with integer and rational arithmetic only. These finite tests imply no measure of irrationality.

## Exact rows

Integrate upwards on Re(t)=-1/2 with kernel (pi/sin(pi t))²/(2 pi i). All roots and poles have integral coordinates. For a simple pole (t+k)^{-1} with k>0, closing to the right gives zeta(2)−H^{(2)}_{k−1}. For a double pole it gives 2(zeta(3)−H^{(3)}_{k−1}). The residues at the nonnegative integers are the derivatives of the rational factors, with minus sign from the closure orientation. For either decaying elementary factor the half-integer right edges have vanishing integral as their real part tends to infinity, bounded by a constant times the inverse edge coordinate. On fixed-width rectangles the horizontal edges vanish by exponential sine decay. For k≤0 reflect t to −1−t, which multiplies the answer by (−1) to the power of the pole order and replaces k by 1−k.

For the polynomial quotient, closing the contour with exp(zt) for real z<0 near zero gives z/(exp(z)−1) by the same residues. Substituting z=log(1+x) and collecting Taylor coefficients at zero yields the moments for binom(t,h), equal to (−1)^h/(h+1). Local holomorphic differentiation is permitted by the exponential tail of the original vertical sine kernel. Newton forward differences of the ordinary polynomial quotient at the nonnegative integers now give its integral exactly. For a double pole −k, the coefficient of its simple term is the leading double coefficient multiplied by the logarithmic derivative of the rational function after the double pole has been removed. The script also checks the full partial-fraction decomposition including the polynomial at three nonintegral rational points.

## Direct vertical quadrature with rigorous rational errors

Let C>0 be the magnitude of the normalization, N the number of numerator roots with multiplicity, A=max(2,N,2+max|c|) (omit the last term for the empty numerator), and B=4^{number of poles with shifts k equal to 0 or 1}. The real quadrature kernel on the vertical is the rational factor multiplied by pi/(2 cosh²(pi y)). At complex y with |Im y|≤1/4 the entire kernel is bounded in modulus by

    600 C B A^N exp(−5|Re y|).

Indeed t lies in the real strip [−3/4,−1/4], each denominator factor has modulus at least 1 except k=0 or 1, when it is at least 1/4. Each numerator factor is ≤A+|Re y| and (A+|Re y|)^N ≤ A^N exp(|Re y|). For |Re y|≤1/2 the squared sine modulus is ≥1/2, and for |Re y|≥1/2 its lower bound is sinh²(pi |Re y|) ≥ (9/20)^2 exp(2pi |Re y|). The stated 600 bound on the sine multiplier after allowing exp(−6|Re y|) follows from pi>3, pi<4, e<3 and exp(−pi)<1/10.

Use the full grid with spacing 1/H for H=384. The difference between the whole-line integral and the infinite trapezoid sum is bounded by the L¹ norms of the function on both displaced lines at Im y=±1/4, divided by exp(pi H/2)−1. One derivation is to periodize the integrand with period 1/H, then evaluate its Fourier series at zero. Absolute, uniform convergence of the periodization follows from the preceding tail bound. Each nonzero Fourier coefficient is bounded by contour displacement to the appropriate horizontal line, giving a geometric series. Retaining just |j|≤125H adds a tail at most (2/5)600 C B A^N exp(−625) by monotone integral comparison. Together the two errors are bounded by

    1000 C B A^N (2^(−870)+2^(−804)).

For the conversion use e>8/3 with (8/3)^5>2^7, and pi>3. These constants intentionally round outwards.

At the finite nodes the real part of the rational factor is computed by integer polynomial evaluation. The integrand obeys conjugation symmetry. The only node weight requiring a transcendental computation is 4v/(1+v)^2 where v=exp(−2pi/H)^{|j|}. The Machin identity pi=16 arctan(1/5)−4 arctan(1/239) follows from the tangent addition formula and quadrant selection. The two arctangent series and the alternating exponential series at 2pi/H are enclosed with their next-term errors. Monotonicity of the weight on [0,1] and directed dyadic rounding give interval sums including all rounding errors. This procedure evaluates the original unreflected integrand.

Independently, enclose each zeta(s) for s=2,3 by the Euler-transformed alternating series divided by 1−2^{1−s}. At transformed index j−1 its binomial difference is H_j/j for s=2 or (H_j²+H_j^{(2)})/(2j) for s=3. These identities follow by differentiating sum_{k=0}^{j−1}(−1)^k binom(j−1,k)/(z+k)=(j−1)!/prod_{k=0}^{j−1}(z+k) at z=1 once or twice. The difference lies in [0,1], also seen by its integral from the identity (k+1)^{−s}=integral_0^1 x^k(−log x)^{s−1} dx/(s−1)!. Summing a geometric series under that integral gives the Euler-transform identity and the tail after index J is at most 2^{−J}. The comparison uses J=1100 and interval endpoints rounded outwards. Reported digits bound the maximum distance between the exact-row interval and the independently computed vertical quadrature interval, divided by a certified lower bound on the absolute exact-row value.

## An all-index obstruction for the bare bilateral simple-pole pair

For positive n let F_n=(n!)²/[(t+1)_{n+1}(t−n)_{n+1}], so the poles on opposite sides of Re(t)=−1/2 are mirror images. Write J_n for its vertical integral. The left residue at t=−j−1 for 0≤j≤n is (−1)^{n+1+j}(n!)²/[(n−j)!(n+j+1)!]. The elementary alternating partial binomial identity, obtained by Pascal's recursion, gives their sum (−1)^{n+1}/(2n+1). Since reflection pairs simple residues with opposite signs on opposite sides of the contour, the total zeta(2) coefficient is Q_n=2(−1)^{n+1}/(2n+1).

The integrand has constant sign on the actual contour. At y=0 the magnitude of the rational factor is

    W_n=(n!)²/prod_{k=0}^n (k+1/2)² ≥ 4/(2n+1).

The inequality starts with W_0=4 and uses W_n/W_{n−1}=n²/(n+1/2)² ≥(2n−1)/(2n+1). At |y|≤1/4 its magnitude is at least W_n exp(−6/16)>W_n/2, because sum_{k≥0}(k+1/2)^(−2)≤4+integral_0^infinity(x+1/2)^(−2)dx=6. On this interval pi/(2 cosh²(pi y))≥3/8. Integrating over the interval of length 1/2 yields |J_n|≥3/[8(2n+1)], hence |J_n/Q_n|≥3/16 for all n. These particular symmetric bare denominators cannot even produce convergent approximants. This conclusion concerns exactly these profiles and leaves asymmetric numerators open.

A distinct all-n obstruction applies when all uncancelled poles are simple and on the same side, and F_n=O(t^(−2)). Their sum of residues vanishes by the expansion at infinity, and every simple-pole integral contributes its residue with the same sign to zeta(2). Consequently the unmultiplied integral is rational. Degree at least −1, poles on opposite sides, or a different kernel convention can evade this obstruction.

## General obstruction for reflected, disjoint simple poles with real numerator factors

Center the reflection at −1/2. Let F(t)=F(−1−t) be a nonzero real rational function with no common factors, all poles simple and integral and all zeros real, away from the center. Assume F(t)=O(t⁻²). Let a_i>0 and b_j>0 denote the respective distances from the center to the paired zeros and poles, each pair counted once, with multiplicity for zeros. Write w(y)=|F(−1/2+iy)|. Reflection implies constant sign along this contour, by the real paired factors, and

    w(y)/w(0) = prod_i(1+y²/a_i²) / prod_j(1+y²/b_j²).

If Q is the coefficient of zeta(2) in the sine-kernel linear form J, then Q equals twice the sum of the left residues. Closing the vertical contour without its sine multiplier to the left is justified by the decay O(t⁻²). Hence Q=(1/pi) integral F(−1/2+iy)dy, which is nonzero, and

    |J/Q|=(pi²/2) * integral w(y) sech²(pi y)dy / integral w(y)dy.

Suppose the zero pairs admit an injection into the pole pairs such that every mapped a_i≥b_j. There is at least one unused pole pair by the degree condition; choose one such distance b*. Each paired factor ratio is ≤1, and the other unused factors further decrease the ratio. Thus integral w ≤ pi b* w(0). Conversely, for |y|≤1/4 all numerator factors are ≥1 and the distinct pole distances are positive half-integers, so integral w(y)sech²(pi y)dy ≥ (1/2)(1/2)(1/4) w(0)=w(0)/16 by the elementary estimates in the previous section. Consequently

    |J/Q| ≥ pi/(32 b*).

In any template with b*=O(n) this obstructs exponential convergence. In the explicit four-numerator test 'matched_four' every zero is farther from the center than every pole, the pole distances are 1/2 through 2n+1/2 and all except 1/2 can be matched. The uniform bound is then pi/16 for all n. The row computations directly test it in the first eight indices. The assertion leaves open unmatched distance profiles, asymmetric functions and multiple poles.

More generally any injection σ and unused b* yield the same inequality divided by

    Pσ = prod_i max(1, b_{σ(i)}²/a_i²).

This follows by bounding each individual paired ratio uniformly in y. For fixed excluded b*, the least Pσ is obtained by selecting the smallest available pole distances and matching to the zero distances in nondecreasing order: smaller available b decreases each cost, and if x≤X, y≤Y, then (y−x)_+ +(Y−X)_+≤(Y−x)_+ +(y−X)_+, applied to x=log a and y=log b. Optimizing the final lower bound further over the finitely many choices of b* entails only arithmetic comparisons when squared distances are rational. Thus any desired exponential accuracy on these positive-weight split-contour approximants requires exponential growth of the minimized product b*Pσ, uniformly before denominator-clearing considerations.
