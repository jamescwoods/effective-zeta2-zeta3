# Why the general second-order trace lemma stops at two

For an odd prime \(p\), let \(F_0(t)=1/(t(t-1))\), with representatives \(k=0,\ldots,p-1\) and substitute \(t=k+pV\). Both negative packets have the same high rational function \(U(V)=1/V\); each other packet has degree zero and its quotient by \(U\) is exactly \(V\). After taking out the common complete packet, every remainder packet is an exact polynomial of degree 0 or 1. Nevertheless,
\[
 \sum_{k=0}^{p-1}F_0(k+pV)=\frac{1}{pV-1}-\frac1{p(V+1)-1}
 =\frac p{(pV-1)(p(V+1)-1)}.
\]
Its Gauss valuation is exactly one. A third-order uniform extension of the trace lemma would require at least two.

The same sharpness persists with double poles, with high coordinates separated modulo p. For \(p\ge5\) put
\[
 S(t)=\prod_{i=0}^{p-1}(t-i),\qquad F(t)=F_0(t)S(t-p)/S(t).
\]
At k=0,1 the common high kernel becomes \((V-1)/V^2\); at every other k the high kernel is \((V-1)/V\). The ratio is still exactly linear at every degree-zero class. Now the two poles at 0 and 1 have multiplicity two. Write \(H_k^{(r)}=\sum_{i=1}^k i^{-r}\). For the nonzero integer differences \(d=k-i\), \(i\ne k\), one has \(\sum d^{-2}\equiv0\bmod p\) because they run through the nonzero residues, and
\[
 \sum d^{-1}=H_k^{(1)}-H_{p-1-k}^{(1)}
 \equiv -pH_k^{(2)}\pmod {p^2}.
\]
Indeed \(H_{p-1}^{(1)}\equiv0\bmod p^2\) by pairing \(i,p-i\) and using the vanishing of the reciprocal-square residue sum (its vanishing follows by scaling by a residue with square different from one). Expanding \(1/(p-i)\) to first order gives the displayed identity. Therefore in the rational function field with its Gauss valuation,
\[
 \frac{S(k+p(V-1))}{S(k+pV)}
 =\frac{V-1}{V}\prod_{i\ne k}\left(1-\frac p{k-i+pV}\right)
 \equiv\frac{V-1}{V}(1+p^2H_k^{(2)})\pmod{p^3}.
\]
The second-order terms from products of two different reciprocal differences vanish since both the first and second reciprocal-power sums vanish modulo p. Multiplying by \(F_0(k+pV)\) costs at most one p. Only \(k=0,1\) can contribute to the correction modulo \(p^2\), and \(H_0^{(2)}=0\), \(H_1^{(2)}=1\), \(p F_0(1+pV)\equiv1/V\bmod p\). The telescoping formula consequently gives
\[
 \sum_k F(k+pV)\equiv p\frac{V-1}{V}(1+1/V)
 =p(1-V^{-2})\pmod{p^2}.
\]
This coefficient is nonzero in \(\mathbf F_p(V)\). These examples bound what follows from the packet hypotheses themselves. Integer-parameter Barnes kernels can satisfy additional cancellations.
