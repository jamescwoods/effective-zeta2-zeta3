# Finite-height improvement at the optimal multiplier for ζ(2)

With the Round 17 practical prime mesh, the existing CF certificate and the
explicit phase-block estimates of the inherited Barnes kernel,
\[
 |q\zeta(2)-p|\ \ge (2-\zeta(2))q^{-3.598934}
 \quad (q\ge1,\;p\in\mathbb Z).
\]
The directed upper endpoint for the same linear exponent is 3.598933190332.
Only \((q,p)=(1,2)\) gives equality. The sharp exponent at the smaller all-height prefactor follows separately from core/sharp2.md.

Put \(u=38.168732909607\), \(h=24.46784213193003\),
\(c=10.848\). In the native reflected factorial normalization,
\(A_n=\sum(-1)^j\binom{11n}{j}F(j)\), \(U_n=A_n\zeta(2)-B_n\).
The Round 17 whole-row arithmetic theorem gives **integer** coordinates
\(s_n(A_n,B_n)\) with \(s_n\le 2e^{cn}\) for \(n\ge840000\):
the certified clearing multiplier, including the conservative factor two
from the banked statement, is used throughout. The banked rank
property chooses two independent rational rows in \(n,n+2,n+4\).
Multiplication by a positive scalar preserves this property.

**Polynomial coefficient saving.** Set \(d=16.77620639524419\) exactly,
\(p_i=8/(i+d)\), \(z_i=p_i/(1-p_i)\), for \(i=9,10,11\).
The positive-coefficient formula for \(|A_n|\) identifies \(|A_n|/G(z)^n\)
with the probability of obtaining the vector \((8n,8n,8n)\) in the
tilted polynomial law. Conditional on the outcomes from the mixed
factor \((\prod(1+z_i)-1)^{11n}\), the remaining coordinates are
independent binomials \(\mathrm{Bin}(in,p_i)\). Fourier inversion of
the binomial polynomial on the unit circle yields
\[
 \max_k \Pr(\mathrm{Bin}(N,p)=k)
 \le \frac1{2\pi}\int_{-\pi}^\pi (1-4p(1-p)\sin^2(t/2))^{N/2}\,dt
 \le \sqrt{\pi/(8Np(1-p))}.
\]
The last step uses \(\sin(|t|/2)\ge |t|/\pi\), \(1-x\le e^{-x}\),
then the Gaussian integral over the real line. Multiplying the three
bounds irrespective of the conditioning, using \(\pi<22/7\) and the
exact rational evaluation of \(G(z)\) in `practical_join.py`, gives
\[
 |A_n|<0.082\,n^{-3/2} e^{un}\quad(n\ge1).
\]
The rational circumference bound used here also follows by integrating the
positive function \(t^4(1-t)^4/(1+t^2)\) on the unit interval, whose
integral equals \(22/7-\pi\).

**Polynomial remainder saving.** The inherited explicit vertical-contour
estimate at every \(n\ge1000\) reads
\(U_n=\pm2n^{-1}\Im J_n\),
\(\left|\sqrt n e^{-nF_*}J_n/A_*-\sqrt{2\pi/C_*}\right|<.2\),
\(|A_*|<e^{-4}\), \(\Re C_*>1.28\), and \(\Re F_*<-h\).
Thus \(|U_n|<0.09\,n^{-3/2} e^{-hn}\). This uses the finite-index
error in the inherited certificate.

**Join.** Let \(a=h-c,\ b=u+c,\ \tau=b/a,\ M=853000\lfloor\sqrt{853000}\rfloor\),
\(E=.18,\ P=.164,\lambda=25/32,\ C=.36>2-\zeta(2)\).
For \(q>2^{2^{24}}\), choose
\[
 n=\left\lceil\frac{\log q+\log(E/(M\lambda))}{a}\right\rceil .
\]
The constants \(E,P\) include the factor two in the clearing bound. The script certifies \(n>853000\), so \(M\le j^{3/2}\) for every
\(j\in\{n,n+2,n+4\}\). Some \(j\) in that set has nonzero integer
determinant against \((q,p)\). Then
\(q s_j|U_j|<\lambda\) and
\[
 1\le |s_j(qB_j-pA_j)|\le s_j|A_j||q\zeta(2)-p|+q s_j|U_j|.
\]
Using \(j<(\log q+
\log(E/(M\lambda)))/a+5\) gives
\[
 |q\zeta(2)-p|> C q^{-\tau} e^{-L},\quad
 L=5b+\tau\log(E/(M\lambda))+\log(CP/(M(1-\lambda))).
\]
Directed arithmetic gives \(L<144.28600053\) and
\(\tau+L/(2^{24}\log2)<3.598933190332\).
For \(2\le q\le2^{2^{24}}\) the inherited inequality
\(1/(2q^{5/2})\) is strictly stronger than the asserted bound.
At \(q=1\) the unique nearest integer is 2. The CF and prime-mesh
certificates are taken as banked; the Round 18 script replays the new
algebra and numerical bounds.
