# The parity check and differentiated Barnes integrals

These statements use elementary residue calculus. They certify identities for whole sequences of kernels. The numerical diagnoses at the end concern finite samples.

## A sign that changes the target constant

Take a rational function of a variable t with rational coefficients, integer poles of order at most two, polynomial quotient P and expansion at a pole k of the form A_k/(t−k)^2+B_k/(t−k). Let J be its upward vertical Barnes integral with weight (π/sin πt)^2/(2πi), along Re t=d−1/2 for an integer d. Its zeta part, with respect to the explicit expansion from these partial fractions, is

    2 (sum over all k of A_k) ζ(3)
      + (sum_{k<d} B_k − sum_{k>=d} B_k) ζ(2).

Everything else is rational. For a pole strictly to the left, closing the contour to the right evaluates J on (t−k)^−1 as ζ(2)−H_{d−k−1}^{(2)}, and on (t−k)^−2 as 2(ζ(3)−H_{d−k−1}^{(3)}). In fact the residue at a non-pole integer m of the integrand is the derivative of the rational function there. To move the right side to infinity use lines Re t=N+1/2; there the absolute integral of the simple or double pole scales as O(1/N). For a pole to the right, reflect t in the contour by t↦2d−1−t. The simple term changes sign and the double term keeps its sign. For the polynomial part use the basis binom(t−d,j). Its integral is (−1)^j/(j+1), obtained by integrating exp(z(t−d)) for real z<0. Closing to the right gives z/(exp(z)−1); substituting exp(z)=1+x and comparing Taylor coefficients proves the identity. Interchange holds in a neighborhood of zero by exponential decay of the sine kernel on the line.

Suppose F(c−t)=−F(t) for an integer c. At paired poles k,c−k the double coefficients are opposites, whereas the simple coefficients are equal. At a fixed pole the double coefficient vanishes. Thus the ζ(3) coefficient vanishes for every contour. Even if an additional special choice gives sum B_k=0 on a one-sided contour, that only leaves a rational integral. Even reflection is the parity condition that enforces cancellation of simple residues on a one-sided contour. The odd positive-degree profile

    G(t)=(t+2)^5/((t+2)^2−1)^2

gives J(G)=2ζ(2)+13/16 at d=0. Its quotient is t+2. Its simple coefficients at −1,−3 are 1,1 and its double coefficients are 1/4,−1/4.

For an arbitrary two-block kernel with strictly disjoint simple poles, if deg F≤−2 then the coefficient of 1/t at infinity vanishes and therefore sum B_k=0. With a contour entirely on one side of both blocks, J(F) is rational. A line in the gap gives ζ(2) coefficient 2 sum_{left} B_k. This condition filters searches before contour optimization.

## A replacement with controlled absolute contour cost

If R=P+sum a_j/(t−k_j) is any rational simple-pole kernel with all poles to the left, −R′ only has double principal parts, and its ζ(3) coefficient equals twice the ζ(2) coefficient of R, even for a positive-degree quotient. The exact absolute-integral inequality

    |J(−R′)| ≤ 2π/(2π) ∫_{−∞}^{∞} |R(d−1/2+iy)(π/sin π(d−1/2+iy))²| dy

follows by integration by parts with h=(π/sin πt)^2 and |h′/h|=2π|tanh(πy)|. The boundary term is zero because h decays exponentially. An estimate on the signed absolute value |J(R)| by itself does not provide the needed right-hand side.

The polynomial term of the new kernel is computed by
    J[(d/dt) binom(t−d,j)] = (−1)^(j−1) 2 H_j/(j+1)  for j≥1.
Indeed differentiation of (1+x)^(t−d) multiplies its generating function by log(1+x). Hence the integrated generating function is log(1+x)^2/x. Convolution gives coefficient (−1)^(j−1) sum_{a=1}^j 1/[a(j+1−a)], equal to the expression above.

The script uses R(t)=(11n)!/(8n)!^3 prod_{v=0}²(t+vn+1)_{8n}/(t+11n+1)_{11n+1}. Set s=t+6n. Its simple residues at s=−d_j, d_j=5n+1+j, are the integers a_j=(−1)^j binom(11n,j) prod_{v=0}² binom((11−v)n+j,8n). Write the quotient as P(s)=sum c_i binom(s,i). The new rational row (2A,p₃), with J(−R′)=2Aζ(3)−p₃, is
    A=sum a_j,
    p₃=2 sum_j a_j H_{d_j−1}^{(3)} + sum_{i≥1} c_i (−1)^(i−1) 2H_i/(i+1).

A coarse all-n denominator bound is lcm(1,...,16n)^3. To see this let F(s)=prod_{v=0}² binom(s+(v+2)n,8n). By the simple-pole expansion of (11n)!/prod(s+d_j), the polynomial P is a sum of terms (−1)^j binom(11n,j)(F(s)−F(−d_j))/(s+d_j). For a binomial polynomial B(s)=binom(s+b,L), Vandermonde gives
    (B(s+z)−B(s))/z = sum_{a=1}^L binom(s+b,L−a) binom(z−1,a−1)/a.
This also holds at z=0 by polynomial continuation. Telescoping the three factors shows that lcm(1,...,8n) clears P at every integer. It clears its Newton coefficients because each is an integer finite difference of these values. The polynomial degree is 13n−1 and every harmonic index is ≤16n, proving the asserted bound.

Exact rows through n=8 and independent direct unreflected Gauss-Legendre integration of −R′ on Re t=−6n−3/8 give 145 and 118 agreeing relative decimal digits for n=1 and 2. The numerical quadrature is an independent diagnostic, not an interval-arithmetic contour estimate. The primitive normalization den(p₃)/gcd(num(p₃),2A) has log/n=21.98092961 at n=8, 24.30473518 at n=12. These data do not give a limiting cost or an irrationality-measure improvement.

## Exact even positive-degree control

Take
    F_n(t) = ((2n)!/(3n)!)² (t−4n)_{3n}(t+5n+1)_{3n}/(t+n)_{2n+1}².
It is invariant under t↦−4n−t by reversing all three blocks. The quotient degree is 2n−2. The double coefficient at t=−n−j, 0≤j≤2n, is
    (−1)^(3n) binom(5n+j,3n) binom(7n−j,3n) binom(2n,j)².
In particular, every coefficient has the same strict sign. The simple coefficients sum to zero by reflection. A contour to the right of all poles therefore produces a pure ζ(3) form with nonzero ζ(3) coefficient at every n. The script uses Re t=2n−1/2. To recover each simple coefficient, multiply the corresponding double coefficient by the logarithmic derivative at the pole of (t+n+j)²F_n(t); the finite harmonic expression appears in the code. Newton interpolation then supplies the polynomial quotient and rational term exactly.

For n=1,...,32 the resulting linear form, after conversion to its unique primitive integer row up to sign, has absolute value strictly greater than 1. This is a finite obstruction for this explicit symmetric family and contour. For these checks let η(3)=3ζ(3)/4. The integral representation η(3)=(1/2)∫₀¹ (log x)²/(1+x) dx and the finite geometric series in (1−x)/2 give an explicit rational enclosure of width bounded by (4/3)2^(−J) for ζ(3). The j-th integrated binomial difference is (H_{j+1}²+H_{j+1}^(2))/(2(j+1)), obtained by twice differentiating j!/[a(a+1)...(a+j)]=∫₀¹ x^(a−1)(1−x)^j dx at a=1. We take J=730 and use exact rational endpoints. The direct unreflected contour checks for n=1,2 give 165 and 160 agreeing relative decimal digits.
