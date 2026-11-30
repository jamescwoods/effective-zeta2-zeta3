# A tighter all-height bound on the unchanged ζ(2) kernel

Retain the Round 17 exact rational row and the large-index threshold $N=2^{192}$. The following calculation sharpens only its arithmetic estimate. With $H=24.46784213193003$, $U=38.16873290960620$,

$$
c\le 10.821222776561056,\qquad
|q\zeta(2)-p|>2^{-2^{199}}q^{-3.589896838948116}
\quad(p\in\mathbb Z,\ q\ge1).
$$

## Inputs

The Round 17 row supplies a multiplier bounded by twice $\ell_{12n}\ell_{13n}$ divided by the established prime savings. At a prime $p>\sqrt{50n}$ and $p\le12n$ its saving exponent is at least $h(f)+1_E(f)$, where $f=\{n/p\}$, $E$ is the union of the six established intervals and

$$h(f)=\min_{0\le y<1}\Big([y>\{11f\}]+\sum_{u=9}^{11}[\{y+uf\}<\{8f\}]\Big).$$

Those are the original periodic cells. Multiplying the row by that rational multiplier gives two integers. The original analytic and rank estimates supply raw coefficient size $\le e^{Un}$, raw error $<e^{-Hn}$, and two independent rows among $n,n+2,n+4$ for $n\ge N$. No independence or inclusion-exclusion between primes is needed.

Use Broadbent et al., *Sharper bounds for the Chebyshev function θ(x)*, arXiv:2002.11068v2, page 3 and Appendix B Table 8, page 26, row $b=100$, with $\psi$ relative error $2.45299\cdot10^{-12}$ (the global bound on p. 3 at $x\ge e^{3000}$ is $4.60\cdot10^{-14}$). For $x\ge e^{100}$ the common envelope for $\psi,\theta$ is $\epsilon=2.46\cdot10^{-12}$. Indeed $0\le\psi(x)-\theta(x)\le\sqrt x(\log x)^2/\log 2$ follows by bounding each $\theta(x^{1/k})$, $k\ge2$, separately. The relative majorant decreases at $x\ge e^{100}$; at $e^{100}$ it is at most $2\cdot10^4(3/8)^{50}<\epsilon-2.45299\cdot10^{-12}$. The calculation therefore uses one tabulated prime bound without a new prime-sum assumption.

## Lower bound on prime savings

Decompose the sum $h+1_E$ into its superlevel intervals after combining the two contributions. The included verifier evaluates the defining minimum on the open gaps and exact boundaries in $y$. Their order in $f$ can only change when the difference of two slopes from $0,11,-9,-10,-11,-1,-2,-3$ times $f$ is integral. Include the scalar walls at slopes $8,11,13$ as well. This yields exactly 26 superlevel intervals of total length $439/455$, with endpoints in $(0,1)$ and each left endpoint at least $1/11$. At our prime indices a fractional endpoint of denominator at most 22 cannot be attained, since the reduced denominator of $\{n/p\}$ is $p$ or 1. Thus merging adjacent intervals is valid. The bound $p\le11n<12n$ holds on every credited interval, including period zero.

Put $T=12000,\ J=10^{10}$. For an interval $(a,b)$ write $d=(a+b)/2$ and choose the integer
$$L=\min\!\left(J,\left\lfloor (b-a)/(2\epsilon)-d\right\rfloor\right)>T.$$
Lower bound its prime savings divided by $n$ over $0\le j<L$ by summing
$$(1-\epsilon)/(j+a)-(1+\epsilon)/(j+b).$$
This follows from the two $\theta$ bounds at $n/(j+a)$ and $n/(j+b)$, both exceeding $e^{100}$ and $\sqrt{50n}$ for all $n\ge N$. The verifier checks $N>(J+1)3^{100}$ and $N>50(J+1)^2$. For $j<T$, each reciprocal is rounded in the proper direction at denominator $10^{22}$.

For the rest, $[(j+a)(j+b)]^{-1}\ge(j+d)^{-2}$. The convexity of $f(x)=(x+d)^{-2}$ gives $\int_j^{j+1} f(x)\,dx\le(f(j)+f(j+1))/2$. Summing and evaluating the integral gives the lower bound
$$
(b-a)\left[\frac1{T+d}-\frac1{L+d}
 +\tfrac12\left(\frac1{(T+d)^2}-\frac1{(L+d)^2}\right)\right]
$$
for the nominal prime mass. The sum of the two endpoint error bounds is at most $2\epsilon(1/T+\log(L/T))$ by integral comparison. The logarithm is bounded above by binary reduction to $1\le x\le2$. Writing $z=(x-1)/(x+1)$, the absolute tail after twenty terms of $2\sum z^{2j+1}/(2j+1)$ is at most $2z^{41}/(41(1-z^2))$. All endpoints and truncation loss calculations use exact integers and fractions.

The lcm contribution is at most $25(1+\epsilon)n$ by the upper $\psi$ estimate. Subtract the preceding certified lower masses and round up to $10^{-15}$ to obtain the displayed $c$.

## All denominators

Set $n=\max(N,\lceil\log(4q)/(H-c)\rceil)$. For one $j\in\{n,n+2,n+4\}$ the integer determinant against $(p,q)$ is nonzero. The product of $q$ and the cleared remainder is $<1/2$; the cleared coefficient is $\le2e^{(U+c)(n+4)}$. Thus $|q\zeta(2)-p|>e^{-(U+c)(n+4)}/4$. Using $n+4\le N+5+\log(4q)/(H-c)$ gives linear exponent $\tau=(U+c)/(H-c)$. The code rounds $1+\tau$ up to $4.589896838948116$, and checks the additive loss $(1+\tau)\log 4+(U+c)(N+5)<2^{199}\log2$ using $\log 4<2$ and $\log 2>0.69$. This proves the stated all-denominator inequality. The calculation makes no change to the small-denominator optimal-prefactor bridge.

