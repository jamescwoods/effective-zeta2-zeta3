# A finite-index obstruction for mirror-split Barnes forms

Use the upward Barnes line Re t = -1/2. Its integral functional is
J(F) = (2πi)⁻¹ ∫ (π/sin πt)² F(t) dt. For a pole at -j, j a positive
integer, J(1/(t+j)) is ζ(2)−H²[j−1], where H²[k] denotes the sum of inverse
squares through k. Closing to the right gives this formula: the pole at
t=l≥0 has residue −1/(l+j)² and the closure is clockwise. The right
half-integer vertical side contributes O(1/T) and the horizontal sides
vanish exponentially as their imaginary parts tend to infinity. Reflection
t↦−1−t gives minus the same expression for the pole at j−1.
Consequently a proper simple-pole rational function has ζ(2) coefficient
Σleft Res F − Σright Res F. If all poles are on one side and F=O(1/t²),
this coefficient vanishes. For poles on both sides the total residue
condition alone does not force vanishing.

Suppose that poles come in distinct pairs −1/2±d with d in {1/2,3/2,...}.
Suppose that all zeros come in real pairs −1/2±a, with a>0, counted with
multiplicity. Assume F=O(t⁻²) and F(−1/2)=1. On the line, write
f(y)=F(−1/2+iy)=∏(1+y²/a²)/∏(1+y²/d²)>0. Write J(F)=Qζ(2)−P.
Closing a semicircle to the left for the ordinary integral of F, using
O(t⁻²), gives Q=2Σleft Res F=π⁻¹∫ f(y)dy. Parametrizing the Barnes
integral gives J(F)=(π/2)∫f(y)sech²(πy)dy. These identities in particular
certify both signs before any denominator clearing.

**Matched-distance theorem.** If each zero-pair distance a can be matched
injectively to a pole-pair distance d≤a, choose an unmatched pole d₀.
Then for every row and every positive scalar C with CQ a nonzero integer,
C J(F)>1/(200d₀). This includes arbitrary symmetric Pochhammer numerator
blocks satisfying the matching condition. On a fixed ray d₀=O(n), this
excludes exponential smallness of the cleared errors.

Proof. Pointwise, each matched ratio is ≤1, so
∫ f(y)dy≤∫dy/(1+y²/d₀²)=πd₀. The half-integer spacings of distinct
positive d give Σ1/d²≤4+∫₀^∞(x+1/2)⁻²dx=6. For |y|≤1/2, log(1+x)≤x
bounds f(y) below by exp(−3/2). Hence
J(F)/Q≥π exp(−3/2)/(2d₀ cosh²(π/2))>1/(200d₀).
For the final coarse inequality use 3<π<4, exp(3/2)<exp(2)<8 and
cosh(π/2)<(8+1)/2. Multiplication by CQ≥1 completes the proof.

The matching assumption is substantive. It can fail with zeros inside
the gap around the Barnes line. Translation of a pole block across that
line also changes its contribution to Q. Neither case may be rejected by
this theorem.

For the original same-side parameterization, let z=t+A₁n+1, set
s=M₁n+1, d=M₂n+1 and g=(A₂−A₁−M₁)n−1≥0. Then
1/[(z)_s (z+s+g)_d] = (z+s)_g/(z)_{s+g+d}.
This treats the affine shift of one at the gap exactly. Splitting gives an
extra numerator factor on the filled-in interval; any improvement in
clearing has to exploit where those roots are. Positive-degree proper
parts are outside the vanishing-coefficient claim for same-side poles.

The separate inner-gap finite screen uses poles j=An+1,...,(A+B)n+1
and zeros j=Zn+1,...,(Z+C)n in the notation above. A,B range from 1 to
6, 1≤C≤min(A,B), 0≤Z≤A−C. For every one of these 266 parameter choices
and n=3,7, the rational coefficient pair is cleared and divided by its
integer gcd, and the residual is bounded by rational Machin enclosures
for π²/6. This screens only two finite indices. It cannot exclude an
eventual improvement from such rays.
