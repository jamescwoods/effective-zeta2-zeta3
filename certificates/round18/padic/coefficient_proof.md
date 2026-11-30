# A global positive-coefficient bound with prefactor one

Take one reflected denominator block, write its length parameter as \(m\),
and the numerator binomials as \(\binom{s+u_i n}{L_i n}\), with integers
\(1\le L_i\le u_i\) and \(\sum L_i>m\). Put
\[
 P(z)=\prod_i(1+z_i)^{u_i}
       \left(\prod_i(1+z_i)-1\right)^m .
\]
The full coefficient of \(\zeta(2)\), in the factorial normalization of
`whole_rows.py`, satisfies for every integer \(n\ge1\)
\[
 (-1)^{mn}A_n=[z_1^{nL_1}\cdots z_k^{nL_k}]P(z)^n>0 .
\]
Indeed, express each numerator-binomial as a coefficient of
\((1+z_i)^{s+u_i n}\), and expand
\(\prod_i(1+z_i)^s=(1+(\prod_i(1+z_i)-1))^s\) in the Newton basis.
The coefficient of \(\binom{s}{mn}\) is \((-1)^{mn}A_n\).
Positivity follows by allocating each of the \(mn\) mandatory nonempty
shared factors to a single coordinate without exceeding the target \(nL_i\)
there, then using each private binomial for the remainder.

Consequently every positive rational vector \(z\) supplies an all-n bound
\[
 |A_n|\le G(z)^n,\qquad G(z)=P(z)\prod_i z_i^{-L_i}.
\]
The best such bound has a unique critical point. In the variables
\(x_i=\log z_i\), \(\log P(e^x)\) is a sum of the strictly convex private
terms \(u_i\log(1+e^{x_i})\) and a convex log-sum-exp of exponentials
(the Hessian of the latter is a covariance). Write
\(T=\prod(1+z_i)\) and \(c=mT/(T-1)\). Vanishing of the gradient is
\((u_i+c)z_i/(1+z_i)=L_i\). Thus
\[
 z_i=L_i/(u_i+c-L_i),\qquad
 (c-m)\prod_i(c+u_i)=c\prod_i(c+u_i-L_i).
\]
The left side minus the right is negative at \(c=m\) and has positive
highest surviving coefficient \(\sum L_i-m\). A root \(c>m\) exists, is a
critical point of the strictly convex function above, and is unique. Using
the midpoint of any rational root-isolation bracket gives an exact upper
bound without evaluating the minimizing algebraic number. With no Gaussian
prefactor, `coefficient_bound.py` gives the following uniform bounds on
\(n^{-1}\log |A_n|\).

| Reflected blocks \((u_i,L_i)\) | \(m\) | All-index upper bound |
| --- | ---: | ---: |
| \((9,8),(10,8),(11,8)\) | 11 | 38.168732909607 |
| \((6,2),(18,16),(20,16),(22,16)\) | 23 | 84.946114565193 |
| \((2,1),(4,1),(10,8),(11,7),(13,7)\) | 11 | 45.342709817225 |

## Elementary sharpness of the exponential growth rate

There is also an explicit all-large-n lower bound using the same algebraic
minimum \(G_*\). Let \(S\) be the support of \(P\), \(s=|S|\),
\(m_i=u_i+m\), \(B=s\sum_i m_i\), and \(C=2+B+s\).
Write \(p_t=[z^t]P\;(z^*)^t/P(z^*)\) for \(t\in S\), where \(z^*\)
is the positive minimizer above. These probabilities have expectation
\(L=(L_1,\ldots,L_k)\). A positive rational lower bound for their minimum
is available from any positive rational bounds \(z_i^-\le z_i^*\le z_i^+\)
as
\[
 p_0=\prod_i\min(1,z_i^-)^{m_i}/P(z^+).
\]
Every vector \(L\), \(L+e_i\) and \(L-e_i\) is in \(S\).
For \(L-e_i\), allocate the mandatory \(m\) singleton choices among targets
of total at least \(m\), then use private choices. For \(L+e_i\), the only
possible excess over private capacity is one at coordinate \(i\); assign
a mandatory choice there first if required.

For \(n\ge\lceil s C^2/p_0\rceil\), start with
\(k_t=\lfloor n p_t\rfloor\), fill the missing \(<s\) choices at \(L\),
and let \(d=nL-\sum k_t t\) be the remaining integer vector deficiency.
Its \(\ell^1\)-norm is at most \(B\), since
\(d=\sum_t \{np_t\}(t-L)\).
Move \(|d_i|\) terms from \(L\) to \(L+\operatorname{sgn}(d_i)e_i\),
for each coordinate. The available count at \(L\) exceeds \(B\), so all
counts are nonnegative and the adjusted integers satisfy
\(\sum_t k_t=n\), \(\sum_t k_t t=nL\), and \(|k_t-np_t|\le C\) for all \(t\).

Set \(q_t=k_t/n\). The type \((k_t)\) is a mode of the multinomial law
with probabilities \(q_t\): any type of positive probability having a surplus
in coordinate \(j\) and a deficit in coordinate \(i\) increases its probability
when moving one entry from \(j\) to \(i\), by the factor
\(j_{\mathrm{count}}k_i/((i_{\mathrm{count}}+1)k_j)\ge1\).
There are at most \((n+1)^s\) types. Thus its probability under \(q\) is
at least \((n+1)^{-s}\). The probability under \(p\) is smaller by the factor
\(\exp(-nD(q\|p))\), with
\[
 nD(q\|p)\le n\sum_t (q_t-p_t)^2/p_t\le s C^2/(np_0)\le1,
\]
using \(\log x\le x-1\). The event of this one type forces sum \(nL\).
By coefficient extraction its probability is bounded above by
\(|A_n|/G_*^n\). Accordingly
\[
 \tfrac13(n+1)^{-s}G_*^n < |A_n|\le G_*^n
 \qquad (n\ge\lceil s C^2/p_0\rceil).
\]
This proves the exact exponential growth rate and the eventual lower bound
without a saddle asymptotic. Neither positivity of \(A_n\) after sign removal
nor its growth proves consecutive independence of the full Barnes rows:
that separately requires controlling the rational parts or the remainders.
