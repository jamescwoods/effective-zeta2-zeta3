# Finite analytic certificate for the (13,15,17) kernel

Put `E=(0,2,4)`, `T=(13,15,17)`. The zeros of the rational function `R_n` are the intervals `(en,tn]` for corresponding `e,t`; its two denominator intervals are the integers `[-21n,-2n]` and `[-23n,-3n]`. Roots are repeated with their multiplicities; its numerator and denominator are monic. Normalize by `C_n=(19n)!(20n)!/(13n)!³`. Define `A_n,B_n` from the normalized double and simple residues as in `PROOF.md` of `z3mates`, using the same harmonic anchor `2n`. For all n≥1,

```
0<A_n ≤ (18n+1) exp(87.053512862758 n),
|U_n|=|A_n ζ(3)−B_n| < 10^6 exp(−63.247508980372 n).
```

For n≥1000 the `10^6` factor can be replaced by 1, and some two indices in `{n,n+2,n+4}` give linearly independent rational rows.

## Coefficient

At a double pole `−j` the magnitude of the normalized second-order coefficient is

```
 binom(19n,j−2n) binom(20n,j−3n) ∏_{(e,t)} binom(j+tn,13n).
```

Its sign is `(−1)^(39n+2j−5n)=1`. Hence summing over `3n≤j≤21n` proves integrality and positivity. Let `f(w)=w log w`, `f(0)=0`. The log of each binomial is at most the usual entropy expression by the binomial expansion evaluated at odds `k/(N−k)`, with endpoints interpreted by continuity. Dividing the log of the product by n and writing `v=j/n` gives the bound

```
G(v)= f(19)+f(20)−3 f(13)+Σ_t f(v+t)−Σ_e f(v+e)
      −f(v−2)−f(v−3)−f(21−v)−f(23−v).
```

This is strictly concave: each paired difference of second derivatives is `1/(v+t)−1/(v+e)<0`, and all four remaining second derivatives are negative. A supporting tangent at the verifier's explicit rational interior point v₀ bounds the whole interval by `G(v₀)+18|G′(v₀)|`. This lies below `87.053512862758` by rational interval arithmetic. The `18n+1` summands give the assertion.

## Vertical identity and its maximum

The partial fractions give `U_n=−C_n/2 Σ_{d>2n} R'_n(d)`, since `Σ b_j=0` by degree −2 at infinity. Summing residues of `(π/sinπt)² R_n(t)` to the right therefore gives `U_n=C_n/(4πi)∫(π/sinπt)² R_n(t)dt` upwards on the vertical from `nσ−i∞` to `nσ+i∞`, for `4<σ<13`. All intervening integer poles from `2n+1` through `13n` are removable (at least two zeros). Close using half-integral right edges: at fixed width the horizontal integrals decay exponentially in height; on the right edge the sine factor has integrable `sech²` decay and `R_n=O_n(t^−2)` uniformly for large |t|.

Reflect the three factors `1/Γ(t−sn)` for `s=13,15,17` by Euler reflection. A single `sinπt` and the real factor `(−1)^(45n)/π` remain after including `(π/sinπt)²`. The other Gamma functions are `Γ(n(kτ+c)+b)^ε` where `t=nτ` and `(ε,k,c,b)` ranges over

```
(+, 1, −e, 0) for e=0,2,4;   (+, −1, s, 1) for s=13,15,17;
(+, 1, 2, 0), (+, 1, 3, 0), (−,1,21,1), (−,1,23,1).
```

Include the factorial list `(ε,d)=(+,19),(+,20),3×(−,13)`. Set `w=kτ+c`, using the logarithm on the right half plane, and define

```
F(τ)=Σ ε w log w + Σ_fact ε d log d −iπτ,
A(τ)=∏ w^[ε(b−1/2)] · ∏_fact d^(ε/2).
```

By Binet's identity for `Re z>0`, the error in the ordinary log-Gamma Stirling formula has absolute value at most `1/(12 Re z)`: its Laplace kernel `((1/2)coth(u/2)−1/u)/u` is positive and at most `1/12` by the partial fraction expansion `2Σ_{j≥1} (u²+4π²j²)^−1`. For shift b=1 use the Gamma recurrence exactly. Summing errors on the chosen line gives `|E_n|≤1/n` and complex conjugation symmetry. The linear terms, n log n and n-scale contributions cancel because `Σ ε w + Σ_fact ε d =0`. The powers of n in the Gamma and factorial rows sum to −5/2. The vertical substitution contributes n and the remaining numerical prefactor is `sqrt(2π)`. Splitting the sine into two exponential terms paired by conjugation therefore gives

```
U_n = ±sqrt(2π) n^(−3/2) Im J_n,
J_n = ∫_R A(σ+iy) exp(nF(σ+iy)+E_n(σ+iy)) dy.
```

The real sign is constant on each parity by the displayed reflection sign. Absolute convergence of the split integrals also follows from the bounds below.

The upper nonreal root `τ*=σ+iη` of `810v³−4470v²−178185v+1601145` is used. Its equation is equivalent to `∏_e (v−e)(v+2)(v+3)=∏_s(v−s)(v+21)(v+23)` with the last two factors on each side included just once. Exponentiating `F′` gives 1 there. The directed check `|Im F′|<10^−14` fixes the logarithm branch, hence `F′=0`. The checker bisects the real root in `(−16,−15)` with rational signs and obtains σ,η using Vieta and a directed square root. In particular `10.75075<σ<10.75076`, `2.84570<η<2.84571` and on this vertical `2<Re w<34` everywhere.

Write `x=Re w`. The second derivative has `Re F″(σ+iy)=Σ ε x/(x²+y²)`. Every x with positive sign is smaller than both those with negative sign, and `Σ ε x=0` identically. Thus `Re F″>0` globally and `Re F` has a unique maximum at η along the line. Directed interval checks give

```
−63.247508980373 < Re F* < −63.247508980372,
Re C > .86,   |C| < .91,   −8 < log|A*| < −7,     C=F″(τ*),
|F‴| < .34,   |(log A)′| < .71   on the whole vertical.
```

For the derivative bounds use `Σ1/x²`, respectively `Σ(1/2)/x`. For `|v|=|y−η|≤1/2`, `Re F″> .86−.34/2=.69`. Outside this range integration twice and global concavity give `Re F ≤ Re F*−.08−.34(|v|−1/2)`. All `|w|` are between `(1+|y|)/2` and `34(1+|y|)`. The sum of positive powers in A is 3/2, the absolute sum of negative powers is 7/2 and its factorial constant is `sqrt(380/2197)<1`; these give `|A|<5000` globally. Integrating one central interval of length 1 and the two decreasing tails proves the claimed bound with prefactor `10^6` at every n. Indeed the multiplicative cost is at most `sqrt(2π)5000e(1+2/.34)<10^6`.

## Explicit three-index independence

Let `u=√n(y−η)`. Approximate `√n exp(−nF*)J_n/A*` by `∫_R exp(−C u²/2)du=sqrt(2π/C)` using the square root positive at real C>0. This analytic Gaussian identity follows from the real Gaussian integral by the identity theorem on `Re C>0`. On the central interval the absolute cubic exponent error is at most `.34|u|³/(6√n)` and the absolute log-amplitude error including Binet is at most `.71|u|/√n+1/n`. For `n≥1000` the latter exponential costs <1.5, and the cubic expenditure uses at most `.34u²/12`, leaving Gaussian damping at least `.4u²`. By `|exp z−1|≤|z| exp(|z|)` the central error is bounded by

```
1.5 ∫_R exp(−.4u²) [(.71|u|+.34|u|³/6)/√n+1/n]du
< 3.2/√n + 4.3/n  < .11.
```

The two tails of the normalized exact integral cost at most `10000 exp(8+1/n) exp(−.08n)/(.34√n)`. The two Gaussian tails cost at most `4 exp(−.86n/8)/(.86√n)`, by integrating the Gaussian majorant using its derivative. Each is <.0005 for n≥1000, checked at n=1000 by `2<e<3`. Thus the full error is <.12. Since `|sqrt(2π/C)|<sqrt(2π/.86)<3` and `|A*|<exp(−7)`, substitution gives `|U_n|<exp(−63.247508980372 n)` for n≥1000.

Finally, `−2.84<2 Im F*+20π<−2.80`. The three main phases at indices n,n+2,n+4 have circular gaps `|step|, |step|, 2π−2|step|`, all <2.84. Thus one lies within 1.42 of π/2 and another within 1.42 of −π/2. The two imaginary parts in units of `|A*|` have opposite signs and magnitudes ≥`sqrt(2π/.91)cos(1.42)>.12`. The certified approximation error preserves their signs. The reflection signs agree for these three indices and every coefficient A_n is positive. Two errors of opposite signs with positive coefficients force two distinct rational approximants, hence a nonzero two-row determinant.

`candidate_arch.py` uses entirely rational directed interval arithmetic from `intervals.py`. Reported mesh endpoints are multiplied by 10^12. Run it with standard-library Python.
