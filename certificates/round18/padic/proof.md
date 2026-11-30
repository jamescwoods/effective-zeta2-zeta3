# An all-index obstruction on the six existing ζ(2) shells

Fix the Round 17 base ray and its standard row with scale
\(D_n=\ell_{12n}\ell_{13n}\), where \(\ell_k=\mathrm{lcm}(1,\dots,k)\).
Let \(E\subset(0,1)\) be the union of its six existing extra-factor intervals,
listed in `shell_mesh.py`. A proposed *additional* rule gives one more factor
of \(p\) whenever \(\{n/p\}\in J\subset E\) and \(p^2>50n,\ p\le13n\).
Suppose it holds for every eligible \(n,p\). Define the ideal periodic mass
\[
 B(J)=\sum_{k=0}^\infty\int_J (k+x)^{-2}\,dx .
\]
This is a geometric functional. Finite-index estimates for prime sums are unnecessary for its upper bound.

**Finite obstruction theorem.** If \(J\) has at most 99 interval components, then
\(B(J)<0.119430671\). With at most 336 interval components, \(B(J)<0.272341625\).
The improvements in clearing cost required by the same Round 17 analytic
certificate at exponents 4.55 and 4.50 exceed 0.119660746 and 0.272619415,
respectively. Bounds with additional margin are \(B(J)<0.112457488\) for
90 components (see the table below for 50). This result applies to unsplit rules
independent of the integer part of \(n/p\), granting at most one extra factor.
A finite exceptional list, an onset beyond the witness indices, another digit of \(n\),
more valuation powers, changes outside \(E\), and parameter perturbations require
their own analysis.

## Reconstructing whole rows

Put \(N=11n\), \(\eta=2n\), \(F(s)=\prod_{u=9}^{11}\binom{s+un}{8n}\),
and \(c_j=(-1)^j\binom Nj F(j)\). The native normalized rational pair is
\[
 A=\sum_{j=0}^{N}c_j,\qquad B=\sum_{j=0}^{N}c_j H^{(2)}_{j+\eta}+J_\eta(W),
\]
where \(W\) is the polynomial quotient of
\((-1)^NN! F(s)/(s)_{\underline{N+1}}\) and
\(J_\eta(\binom{s+\eta}{t})=(-1)^t/(t+1)\). The notation \(H^{(a)}_m\)
denotes the order-\(a\) harmonic number, with superscript omitted for \(a=1\).

Write \(F(s)=\sum_{i=0}^{24n} f_i\binom{s}{i}\). Then \(A=(-1)^N f_N\)
by the forward difference formula. On division by \((s)_{\underline{N+1}}\),
the terms with \(i\le N\) are proper, and the term with \(i>N\) gives the
polynomial \((-1)^Nf_iN!(i-N-1)!\binom{s-N-1}{i-N-1}/i!\).
To apply \(J_\eta\), expand its generating series. For \(L=N+1+\eta\),
\[
 J_\eta((1+z)^{s-N-1})=(1+z)^{-L}\log(1+z)/z.
\]
Since \((1+z)^{-L}\log(1+z)=-\partial_L(1+z)^{-L}\),
the coefficient at degree \(r\) in this series is
\((-1)^r\binom{L+r}{r+1}(H_{L+r}-H_{L-1})\). Substitution yields
\[
 J_\eta(W)=\sum_{i=N+1}^{24n}
 \frac{(-1)^{i-1} f_i\binom{i+\eta}{\eta}(H_{i+\eta}-H_{N+\eta})}
 {(i-N)\binom{N+\eta}{\eta}} .
\]

The sequence \(f_i\) is computed in linearly many arithmetic operations in \(n\).
Set \(P(s)=\prod_{u=9}^{11}(s+(u-8)n+1)\),
\(Q(s)=\prod_{u=9}^{11}(s+un+1)\). The binomial ratios imply the polynomial
identity \(P(s)\Delta F(s)=(Q(s)-P(s))F(s)\). In the Newton basis,
\(\Delta\) maps the input coefficients \(f_i\) to \(f_{i+1}\), and
multiplication by \(s\) acts by \((Tf)_i=i(f_i+f_{i-1})\), with negative
indices omitted. Consequently the coefficient at index \(i\) determines
\(P(i) f_{i+1}\) from the previous coefficients. \(P(i)>0\) and each division
is exact. The initial coefficient is \(F(0)\). This derivation also works with
any fixed number of numerator binomials and one denominator block if the
corresponding \(P(i)\) is nonzero. It concerns arithmetic operations, with
no claim of linear bit complexity.

For verification, \(\ell_{26n}\) clears each harmonic denominator before squaring;
the integer \(\binom{N+\eta}{\eta}\ell_{26n}^2\) clears the displayed formula.
The algorithm obtains both entire integers \(D_nA,D_nB\) by checking exact final
division as well as agreement of the independent sum and Newton formulas for \(A\).
At indices 1 through 6 the independent Round 16 forward-difference rows and
these Newton rows agree exactly. `whole_rows.py` provides an arbitrary-precision
reference independent of the faster C++/GMP implementation.

## Gap certificate

For every \(1\le n\le280\) and every prime \(n<p<8n\) with \(p^2>50n\)
and \(n/p\in E\), take the actual minimum valuation of the two physical integers.
The old claim is \(1+h(f)\), where \(f=n/p\) and
\[
 h(f)=\min_{0\le y<1}\big( [y>\{11f\}]+
    \sum_{u=9}^{11}[\{y+uf\}<\{8f\}]\big).
\]
The minimum is found by testing all wall locations and midpoints in \(y\).
Among 10,877 checks, 10,855 have equality and 22 gain one more factor.
No check in this range gains two further factors. For example, \((n,p)=(28,61)\)
has old guarantee 3 and actual valuation pair \((5,4)\);
\((47,317)\) has old guarantee 1 and actual pair \((3,2)\).
A pointwise additional rule must avoid every fraction at which equality holds.
Between the six pairs of endpoints the respective counts of such fractions are
8147, 974, 502, 417, 534, and 281. They are distinct within each shell:
each fraction \(n/p\) has reduced denominator the prime \(p>n\).

Cut each shell at its finite set of forbidden fractions. Each connected
component of \(J\) lies entirely in one of the resulting gaps, up to endpoints
of measure zero. Even if several components belong to the same gap, their union
has mass no larger than that gap. Therefore the sum of the largest \(K\) gap mass
upper bounds controls every \(K\)-component rule. For a gap \((a,b)\), compute
\(\sum_{j=0}^{15}(b-a)/[(j+a)(j+b)]\) with every term rounded **up** to a
multiple of \(10^{-12}\), then add \((b-a)/(15+a)\). This last quantity dominates
the tail since \(\sum_{j\ge16}(j+a)^{-2}\le\int_{15}^\infty(t+a)^{-2}dt\).
All comparisons and the sorting are rational. The sum of the largest 99 gaps
is below 0.119430671; the analogous sum of 336 is below 0.272341625. The top
one, ten and fifty have sums below 0.007447443, 0.029907299, 0.077797648.

For the comparison with the banked rates, the old ideal cost before any extra
rule is \(25-\sum_j \int_0^1 (h(x)+1_E(x))(j+x)^{-2}\,dx\). The step
function is evaluated on the Farey-24 partition from Round 17. Its boundary
points have measure zero. The integrals for the first 2,000 periods use outward
rounding and the rest is enclosed by upper and lower integrals of the monotone
derivative kernel. `mass_floor.py` bounds the old ideal cost between
10.82122264951689 and 10.82122289665637. At the supplied rate bounds
\(h=24.46784213193003\) and \(u=38.16873290960620\), the cost needed in
the same proof at target \(T\) is at most \(h-(h+u)/T\), proving the two
comparisons. This is an obstruction with those certificate rates fixed.
It does not assert that these are best possible analytic rates.

Run `python mesh_certificate.py` for the full census. It compiles the GMP
implementation when available; otherwise it uses the slower standard-library
Python implementation. `crosscheck_refined.py` independently checks the physical
rows against the 168 p-local residual pairs in the supplied Farey-40 certificate.
