# Periodic cancellation on the four-block Barnes row for ζ(2)

The first period of each of the six intervals below is the six-shell result of Leibtag et al., Lemma 6.20 and Appendix B.3. Their complete-residue-sum observation and their supplementary local-kernel calculation motivate this proof. We give an independent argument on a rational function. Its dependence on the high digit of $n/p$ is explicit and proves the assertion in every period. No divisibility or trajectory estimate from that preprint is required. The analytic estimates for the *specific* Barnes row are the banked, independent Round 16 appendix estimates.

## Statement and finite arithmetic

Fix $n\ge1$, $N=11n$, $d=13n-1$ and set
\[
F(s)=\prod_{u=9}^{11}\binom{s+un}{8n},\quad b_j=(-1)^j\binom Nj,\quad c_j=b_jF(j),\quad R(s)=\frac{(-1)^N N! F(s)}{\prod_{j=0}^N(s-j)}.
\]
Define $W=R-\sum_j c_j/(s-j)$, $A=\sum_j c_j$, $J_\eta(W)=\sum_{v=0}^d(-1)^v\Delta^v W(-\eta)/(v+1)$, $B=\sum_j c_j H^{(2)}_{j+\eta}+J_\eta(W)$. Both signs may change with the convention for the original Barnes contour. Neither affects the divisibility. We use $2n\le\eta\le9n$.

Write $\ell_t=\mathrm{lcm}(1,\ldots,t)$. For a prime $p>\sqrt{50n}$, set $f=\{n/p\}$ and let $h=h(f)$ be the minimum, over $0\le y<1$, of
\[
 [y>\{11f\}]+\sum_{u=9}^{11}[\{y+uf\}<\{8f\}].
\]
Let $E$ be the union of the open intervals
\[
 (1/8,2/13),\ (2/9,3/13),\ (3/10,4/13),\ (3/8,5/13),\ (4/9,6/13),\ (8/9,12/13).
\]
**Theorem.** Both entries of
\[
\frac{\ell_{12n}\ell_{13n}}{\prod_{\sqrt{50n}<p\le13n}p^{h(\{n/p\})+[\{n/p\}\in E]}}(A,B)
\]
are integers. This statement holds at every $n$ and includes the original six shells. If a prime lies at a boundary of $E$ the extra power is omitted.

**The variable shift.** The partial fraction identity $\sum_j b_j/(s-j)=(-1)^NN!/\prod(s-j)$ gives
\[
 W(s)=\sum_j b_j\frac{F(s)-F(j)}{s-j},\qquad \deg W\le d.
\]
For a polynomial $P$, $J_{\eta+1}(P)-J_\eta(P)=-P'(-\eta-1)$. Indeed apply both sides coefficientwise to $(1+t)^{s+\eta}$. The Newton operator on this basis has value $\log(1+t)/t$, and changing $\eta$ multiplies it by $1/(1+t)$. Adding the change of the harmonic sum gives $B_{\eta+1}-B_\eta=-R'(-\eta-1)$. At every integer $s=-j$ for $2n<j\le9n$ the factors indexed $u=9,10$ both vanish and the denominator has no pole. The change is zero. This proves the identity for all admissible shifts starting at $2n$. These finite rows are the partial-fraction and Newton-moment rows of the reflected Barnes integral of Round 16 ($s=-t-11n-1$), so that the same analytic and rank estimates apply.

**Clearing at every prime, including small primes and higher powers.** The Vandermonde identity gives, for a binomial polynomial $T(x)=\binom{x}{L}$,
\[
 (T(x+z)-T(x))/z=\sum_{a=1}^L \binom{x}{L-a}\binom{z-1}{a-1}/a.
\]
It holds at $z=0$ by polynomial evaluation. At integer arguments $\ell_L$ clears the result. Telescope a difference of three binomial factors to see that $\ell_{8n} W(s)$ is integer-valued. Consequently $\ell_{8n}\ell_{13n}J_{2n}(W)$ is integral. For $H^{(2)}_{j+2n}$ the provisional clearing is $\ell_{13n}^2$. If $p^v\in(12n,13n]$ then there is only one such power of $p$. Terms with $j+2n<p^v$ require no extra copy. Otherwise $j+n\le12n<p^v\le j+9n$ and $8n<p^v$. Adding $j+n$ and $8n$ crosses $p^v$. Legendre's factorial formula supplies a factor $p$ in $\binom{j+9n}{8n}$. Thus $\ell_{12n}\ell_{13n}$ clears both entries always.

## Proof of the large-prime gain

Throughout, $p^2>50n$. Put $8n=ap+b$, $11n=Mp+d_0$ with $0\le b,d_0<p$. For $0\le k<p$ set
\[
 e=[k>d_0],\quad \lambda_u=\lfloor(k+un)/p\rfloor,\quad
 \delta_u=[(k+un)\bmod p<b],\quad \rho=e+\sum\delta_u.
\]
All sign conventions below allow a common unit independent of $k$. For each $j=k+p\ell\in[0,N]$, Legendre's formula for the four binomials in $c_j$ has just one digit since all factorial arguments are at most $22n<p^2$. It gives $v_p(c_j)=\rho\ge h$. We use the minimum over all real $y$ in the definition of $h$, so a missing residue class when $p>N$ creates no problem.

In $\mathbb F_p[X]$ form
\[
 U=X^p-X,\quad F_0=\prod_{u=9}^{11}\prod_{v=0}^{b-1}(X+un-v),\quad G_0=\prod_{v=0}^{d_0}(X-v),\quad Q=U^{1-h}F_0/G_0.
\]
At each $X=k$ the order of this rational function is $1-h+\sum\delta_u-(1-e)=\rho-h\ge0$. Every possible finite pole is in $\mathbb F_p$, so $Q$ is a polynomial. Its degree is $(1-h)p+3b-d_0-1$. $Q(k)$ is nonzero precisely at the minimizing digits $\rho=h$.

**Local rational factorization.** Give integral polynomials in $Y$ the minimum coefficient valuation and extend it to rational functions by subtracting the denominator valuation. This extension is well-defined: the product of two nonzero reduced polynomials is nonzero over $\mathbb F_p$. For a local argument $s=k+pY$, the Gauss valuation of $R$ is exactly $\rho-1$. In fact the scalar $N!/(8n)!^3$ has valuation $M-3a$. Each $u$ has $a+\delta_u$ numerator factors vanishing in the digit class $k$, and the denominator has $M+1-e$ such factors. Factoring $p$ from each gives for a minimizing digit
\[
 p^{1-h} R(k+pY)\pmod p
 =\kappa Q(k) A_\sigma(Y),\qquad
 A_\sigma(Y)=\frac{\prod_u (Y+\lambda_u)_{\underline{a+\delta_u}}}{\prod_{\ell=0}^{M-e}(Y-\ell)}.
\]
The subscript underlined denotes falling factorial, including empty products. The signature is $(e,(\lambda_u)_u,(\delta_u)_u)$. Here $\kappa\ne0$ is independent of $k$. To see this, each full length-$p$ block of consecutive unscaled roots has nonlocal factors with product $\prod_{v=1}^{p-1} v=-1$ modulo $p$. The remaining nonlocal factors give the ratio of the first nonzero local coefficients of $F_0$ and $G_0$ at $k$, while $U'(k)=-1$. This ratio equals $(-1)^{h-1}Q(k)$ when $\rho=h$. All other unit factors come from the fixed scaled factorial and full blocks. Each retained local numerator factor after dividing out $p$ is $Y+\lambda_u-i$, $0\le i<a+\delta_u$, and each local denominator factor is $Y-\ell$, $0\le\ell\le M-e$. If $\rho>h$ the entire reduction is zero.

All local denominator roots stay distinct mod $p$, since $M<p$. Taking scaled local residues therefore gives
\[
 c_{k+p\ell}/p^h\equiv \kappa Q(k)\operatorname{Res}_{Y=\ell}A_\sigma(Y)\pmod p
\]
for the minimizing digits. This follows also by multiplying by $Y-\ell$ first and evaluating, since every other denominator is a unit at $\ell$. The nonlocal simple-pole terms $p^{1-h}c_j/(k+pY-j)$ have positive valuation. Subtracting all poles leaves the polynomial $p^{1-h}W(k+pY)$ with $p$-integral coefficients. For minimizing digits its reduction is exactly $\kappa Q(k)\operatorname{pol}(A_\sigma)(Y)$, where $\operatorname{pol}$ means the quotient at infinity. For nonminimizing digits all local residues, the polynomial and the rational function reduce to zero. This also proves $p^{1-h}W(s)\in\mathbb Z_{(p)}$ for every integer $s$.

At $\eta=2n$ all harmonic indices and Newton denominators are less than $p^2$. Thus $p^{2-h}B\in\mathbb Z_{(p)}$. This proves baseline carry after clearing when $p\le12n$. For $12n<p\le13n$, $y=0$ gives $h=0$, $f<1/12$ is outside $E$, and the elementary clearing just proved suffices.

**Exact chamber certificate.** In $E$ the signatures at the minimizing digits are identical and $3\{8f\}-\{11f\}<h$, i.e. $\deg Q<p-1$. In checking these two claims one may replace $\lambda_u$ by $\lfloor uf+y\rfloor$, because the dropped $u\lfloor n/p\rfloor$ is independent of $k$. The exact checker `periodic.py` tests all open gaps and all singletons in $y$. Its walls have fractional-part slopes $0,11,-9,-10,-11,-1,-2,-3$. Their order can change only when a difference of two slopes times $f$ is integral. The free scalar walls have slopes $8,11$, the degree test has additional slope $3\cdot8-11=13$, and the integer parts have slopes at most $11$. Every breakpoint has denominator at most $22$. The code exhausts Farey order 24, testing intervening rational singletons too, so includes the small primes. Each fixed ordering leaves the tests constant except for those degree walls. This proves both claims on the six open intervals. Since $\deg Q<p-1$, $\sum_{k=0}^{p-1}Q(k)=0$ in $\mathbb F_p$ by the elementary finite-field power sums; $\sum1=p$ handles degree zero.

**Harmonic and Newton cancellation.** For $f\in E$ take a multiple $\eta=Cp$ in $[2n,9n]$. If $p\le7n$ this interval of length $7n$ contains a multiple. If $p>7n$ then $n/p=f>1/8$, so $7n<p<8n$ and $\eta=p$ works. Since $j+\eta\le20n<p^2$,
\[
 p^2 H^{(2)}_{k+p\ell+\eta}\equiv H^{(2)}_{\ell+C}\pmod p.
\]
For all minimizing digits the $ℓ$ range and residues of $A_\sigma$ are identical. Thus $p^{2-h}\sum c_j H^{(2)}_{j+\eta}$ reduces to a scalar times $\sum_kQ(k)=0$. This gives the extra factor for the harmonic part. The coefficient $A$ itself already has valuation at least $h$.

For $J_\eta$ only indices $v=bp-1$ (here $b$ denotes a positive block index) can contribute after scaling by $p^{2-h}$, since $p^{1-h}W(s)$ is integral at all integers. In such a term $b<p$. At a summation index $up+k$ of $\Delta^{bp-1}$, $0\le u<b$, Lucas's formula (or coefficient comparison modulo $p$ in $(1+T)^{bp-1}$) gives $\binom{bp-1}{up+k}\equiv\binom{b-1}{u}(-1)^k$. The external sign $(-1)^v$ and the internal difference sign give $(-1)^{up+k}$, which cancels the $k$-sign. For each $u$ the remaining inner sum modulo $p$ is
\[
 \sum_{k=0}^{p-1}p^{1-h}W(k+p(u-C))
 =\kappa\operatorname{pol}(A_\sigma)(u-C)\sum_{k=0}^{p-1}Q(k)=0.
\]
Multiplying by $1/b$ causes no loss. Therefore $v_p(B)\ge h-1$. On $E$ both clearing lcms contain $p$, so both cleared entries have valuation at least $h+1$, as asserted. The endpoint proof and all local calculations are independent of whether $p>n$.

## A finite sharpness obstruction for this chamber partition

On every one of the 89 eligible open carry cells with $1/13<n/p<1$, and on every one of the 94 open cells in $1<n/p<2$, there is an explicit eligible $(n,p)$ where the two cleared rational coefficients have minimum $p$-adic valuation *equal* to the claimed exponent. The largest witness index is 209. These are the chambers cut out by equality of the low walls and scalar walls in the proof. This prevents a pointwise improvement on an entire one of those cells valid at all eligible indices. The statement leaves open thinner regions and improvements that require sufficiently large indices.

`local_sharpness.tsv` gives the period, the cell endpoints, $n,p$, the predicted minimum, and both independently evaluated residues. If $v$ is the predicted minimum and $c=\nu_p(\ell_{12n}\ell_{13n})$, the residues recorded are $p^2 A,p^2 B$ modulo $p^{v+3-c}$. The nonzero coordinate proves attainability at the claimed depth. `cell_witness.cpp` forms each integer binomial using the unit part and valuation of its factorials. Direct evaluation of $pW(s)$ by the divided-difference sum uses $p/(s-j)$ at $s\ne j$ and the derivative of the three binomials at $s=j$. All these terms are $p$-integral since $25n<p^2$. The forward-difference table at $s=-2n$ then gives $p^2 J_{2n}$ exactly at the designated precision. All weight products use 128-bit integers and range checks. `cell_sharpness.py` regenerates the predicted exponents from the signature test and checks every recorded residue.
