# An all-index native double-pole divisor for the asymmetric (13,15,17) family

This construction derives the 490 eight-column rows of `cells.tsv` from the five intervals of the asymmetric Barnes kernel. No external table or upstream divisibility theorem is used. The two interpolation tests build on the high-pole trace mechanism studied by Leibtag et al., Appendix B.4 for another tuple.

## Statement and native row

Fix a positive integer n. Let F be monic with zeros at the integers in (un,(u+13)n] for u=0,2,4, and poles at the integers in [-21n,-2n] and [-23n,-3n], with multiplicity. Write the coefficients at -j as A_j/(t+j)^2+B_j/(t+j). Put C=(19n)!(20n)!/(13n)!³, d=lcm(1,...,25n), H_v^(s)=sum_{i=1}^v i^{-s}, and

    Q = sum A_j,     P = sum (A_j H_(j+η)^(3) + B_j H_(j+η)^(2)/2).

Here any integer 2n≤η≤15n gives the same P. In fact the change upon increasing η by 1 is -F'(η+1)/2, zero at each of 2n+1,...,15n because F has at least a double zero there. This is the same row as the default η=2n.

Define the primes eligible for deletion by p>40, p²>40n, p∤n, p≤25n. For x=n/p let l<{x}<r be the unique open cell in the computed table with columns l,r,v0,v1,q,b,f,t. Put w(p)=v0 if x<1 and v1 otherwise. Then

    (2 C d³ / product p^w(p)) (Q,P) belongs to Z².

## The ordinary termwise bound

Let Pwr be a positive prime power. For each residue class k modulo Pwr let h_k count the zeros of F in the class less the number of poles there, all counted with multiplicity. Write c(x)=floor(19x)+floor(20x)-3 floor(13x) for x=n/Pwr. If -j is a double pole, the contribution from Pwr to the valuation of C A_j is exactly c(x)+h_(-j)+2, by factor counting, with the two zero differences omitted. For simple poles the corresponding contribution to C B_j is c(x)+h_(-j)+1. At double poles B_j is A_j times the sum of reciprocals of its nonzero signed differences to all other factors. Taking a single term can cost at most one power per prime-power level.

Here and below interval counting is exact. In any congruence class k with y=k/Pwr in [0,1), the zeros at scale (L,U] correspond to integers from floor(Lx-y)+1 to floor(Ux-y). The poles at scale [L,U] start at ceil(Lx-y) and end at floor(Ux-y). Their possible endpoints are the residues of 0,2,4,13,15,17,-2,-3,-21,-23 times x. The difference between any two slopes has magnitude ≤40. Consequently their order, and all interval counts within the resulting y-strata, are fixed on each open Farey-40 x-cell, apart from the explicit integer-period increments. Both sides and open intervals in y are tested. If x increases by one, the zero and pole lengths both gain 39 in total, and c is invariant. The checker enumerates the 490 open x-cells and *all* x-boundaries, proving

    c(x)+2+min_k h_k ≥ 0.

For Pwr≤25n the one loss for a simple pole, or for deleting a factor in a derivative, is paid by d. For Pwr>25n no nonzero difference of two poles reaches Pwr and c=0 at that level. The numerator terms of the derivative have one of their factors removed and remain integral at that level. Thus C A_j and d C B_j are integral. The harmonic denominators for η=2n divide the appropriate powers of d, proving the unconditional 2 C d³ clearing.

Now assume p eligible. There is just one possible positive-power level among differences of size ≤40n. For x≥1 the periodic exponent c(x)+2+min h_k is paid even after including d³ in the row: at simple poles one loses one, but a factor H^(2) costs at most two, and at double poles H^(3) costs at most three. This is column b.

When x<1 the finite range 2n≤j≤23n matters. Put h=floor((j+2n)/p). At a double pole let v=c+h_(-j)+2. The reduction of p B_j/A_j modulo p is the ordinary harmonic combination

    L = sum_(u=0,2,4) (H_floor((j+un)/p) - H_floor((j+(u+13)n)/p))
        + H_floor((j-2n)/p) + H_floor((j-3n)/p)
        - H_floor((21n-j)/p) - H_floor((23n-j)/p).

Here all H have p-integral denominator and A_j is nonzero at every double pole. If h=0, the termwise bound on the normalized row after multiplication by d³ is v+3 minus one if L is a nonzero rational. If h>0 the basic bound is v, and it improves to v+1 if H_h^(3)+L H_h^(2)/2=0 over the rationals: this expression is precisely the reduction of p³ times the entire harmonic readout A_j H_(j+2n)^(3) + B_j H_(j+2n)^(2)/2, divided by A_j. The Q column has valuation v+3 and imposes no further restriction. At a simple pole the bound is c+h_(-j)+1+3−2·1_(h>0). Column q is the minimum of these termwise bounds, supplemented by unconditional integrality. The function `first` enumerates all y-strata modulo one and their integer translates restricted to [2n/p,23n/p]. Pole-range membership and the harmonic cutoff are fixed there, since the extra cuts have slopes already listed. The period-zero cells with x<1/25 are inaccessible for eligible primes.

## Coupling the residue classes through a polynomial trace

The following elementary interpolation argument proves the enhancements f and t without a matrix identity. Fix η as above and use the representatives k=η-p+1,...,η. At a zero or pole k+pℓ of F record its high coordinate ℓ. Let U_k(V) be the monic quotient of linear factors V-ℓ thus obtained, of degree h_k. Suppose min h_k=-1 and that all classes of degree -1 have the same U_k=U. For the stronger conclusion assume additionally that every degree-zero class has U_k/U equal to a monic linear polynomial. Let a=1 in the first case and a=2 in the stronger case.

For each root or pole ℓ of U, put S_ℓ(t)=product_k(t-k-pℓ), and form the rational product Ufull(t) of S_ℓ(t) with the signed multiplicities of U. Write G=F/Ufull, of degree p-2. Its packet at residue k has degree d_k=h_k+1≥0. We construct a monic polynomial g of degree p-2 which agrees with G at each k+pV modulo p^a, where the valuation of a rational function of V is its Gauss valuation (the minimum coefficient valuation on polynomials, extended multiplicatively). For a=1 replace every packet by (t-k)^d_k. A packet of degree zero is precisely 1. At its own class a packet of positive degree, and its replacement, have positive valuation; at all other classes their reductions agree. For a=2, keep packets of degree zero or one exactly. If d_k≥2 let L_k be the signed sum of high roots of its packet and replace it by

    (t-k)^d_k - p L_k (t-k)^(d_k-1).

At k+pV the packet and its approximation have valuation at least two. In every other class the binomial expansion in p agrees through first order, since its first-order term uses exactly L_k. These replacements establish the asserted simultaneous congruences.

Set D_k=product_(h≠k)(k-h), a p-unit. The identity sum_(h≠k)1/(k-h)=0 modulo p follows by permuting the nonzero residues modulo p and inverting. Thus

    S_ℓ(k+pV) = p(V-ℓ) D_k (1+O(p²))

in Gauss valuation. Since deg U=-1, we obtain
p F(k+pV) = U(V) g(k+pV)/D_k modulo p^a. Lagrange interpolation gives sum_k g(k+pV)/D_k=0 identically in V: it is the coefficient of degree p-1 in the degree p-2 polynomial g(T+pV) interpolated at T=k. Consequently the high-pole trace sum_k F(k+pV) has Gauss valuation at least a-1.

To justify reading that congruence at the poles, the high coordinates ℓ of *integral* poles are consecutive integers in [-floor((23n+η)/p),0], of width <p since 23n+η≤38n<p². All other factors in the denominator in every term become units modulo p independent of V after extracting content. Multiplying the trace by the monic product of its distinct integral high pole factors with their maximum multiplicities therefore makes it regular at each such pole modulo p. Distinct high poles have p-unit differences. The coefficients of both orders in its principal parts consequently have valuation at least a-1 (evaluate and differentiate the remaining p-integral rational function). A principal coefficient at ℓ of the trace is the sum of A_j/p² or B_j/p over those j with -j=k+pℓ. Hence Q as a sum of double-pole coefficients of the trace times p² is divisible by p^(a+1). In P the summands of the harmonic numbers with p dividing the index contribute exactly p^{-1} times the same trace principal coefficients weighted by H_(-ℓ)^(3) or H_(-ℓ)^(2)/2, because floor((j+η)/p)=-ℓ for these representatives. The complementary index terms have integral valuation: before multiplying by C, all A_j and B_j have order at least h_min+2 and h_min+1 respectively. It follows that v_p(P)≥a-2, since a≤2. Multiplication by C d³ establishes the enhanced exponent c+1+a. In each eligible first-period cell the best of the independent termwise and trace lower bounds gives v0=max(q,b+f). In later periods v1=b+t. The ordinary bound b applies in both cases when there is no trace gain.

## Exact finite geometry

`trace.py` stores a quotient of roots by the signed discrete derivative of its multiplicity function on integer high coordinates. An interval [v,w] of weight z contributes +z at v and -z at w+1. Two such lists give identical monic quotients when they agree after combining equal endpoints. A positive atom at v and a negative atom at v+1 encode one linear factor. For n/p=N+x, x in (0,1), a high endpoint v is stored as a pair (slope,constant) representing its integer value slope*N+constant. Exact agreement of symbolic lists proves agreement at every N≥1, including values where more terms cancel. N=0 is checked independently. Choosing η shifts every class beyond its cutoff backwards by one full period, hence increases the corresponding high coordinates by one, apart from a common shift that is immaterial. The program tries boundaries k ≡ slope*n (mod p) and the integer directly before each, accepting a cutoff only when some representative is in [2n,15n]. At N≥1 this interval contains all residues, and at N=0 the affine comparisons are constant on the Farey cells. When a coordinate cut equals the actual η, its own residue is kept on the unshifted side. When the cut is one integer earlier, the boundary residue is included on the shifted side. The certificate only needs one suitable cutoff for each nonzero flag.

There are 490 open cells. In each of the first and periodic regimes, 88 cells pass first-order interpolation and 14 of them pass second order. The maximum of v0 and v1 is four. `check.py` regenerates the entire file from scratch.

## Exact ceiling of the trace lemma

For any odd prime p consider F(t)=1/(t(t−1)) and the representatives 0 through p−1. The two minimal packets are both U(V)=1/V. Each other packet is 1, so every next quotient U_k/U is exactly V, and the packet-polynomial approximation itself has no error. The telescoping identity

    sum_(k=0)^(p−1) F(k+pV) = p / ((pV−1)(pV+p−1))

has Gauss valuation exactly one. Thus the second-order interpolation conclusion cannot in general be increased to valuation two even with exact linear packets. A third-order result would need an additional cancellation particular to the family.

## Additional finite search

On the first period the diagnostic `anchor_search.py` allows every residue-order type of a harmonic cutoff in [2n,15n]. It also tests subtracting a common rational from the leading p-scaled second harmonic, using sum B_j=0. The exact rational leading coefficient at a double pole is H_h^(3) + L (H_h^(2)−c)/2, and the corresponding simple-pole condition is H_h^(2)=c. The run found no cell with increased guaranteed valuation. This negative finite search is not needed for the positive theorem.
