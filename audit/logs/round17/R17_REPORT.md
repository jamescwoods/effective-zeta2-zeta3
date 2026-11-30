**Round 17 verdict: Pass on every headline claim. I found no error, and both records now stand without Leibtag et al.** μ(ζ(2)) ≤ 4.589896841394 and μ(ζ(3)) ≤ 5.303681513442 no longer use Lemma 6.20 or Appendix B.4. The only outside inputs left are the published prime bounds of Broadbent et al. and Rosser-Schoenfeld. Against the literature I could find today, both beat Leibtag et al.'s 4.62675 and 5.4197. Two limits on that verdict: several ζ(3) constants are thin by design, and my check is a line-by-line reading plus independent tests, not a formal proof check.

**1. Verdict by claim**

| Claim | Verdict |
|---|---|
| ζ(2): ℓ(12n) ℓ(13n) (A, B) integral at every prime; carry h for p > √(50n) | Pass |
| ζ(2): one extra factor on all six intervals, in every period | Pass |
| \|qζ(2) − p\| > 2^(−2^199) q^(−3.589896841394) | Pass |
| \|qζ(2) − p\| ≥ (2 − ζ(2)) q^(−3.598943) | Pass (mesh replayed and sample-tested) |
| Whipple: 144 orientations, 12 alignments, 2 normalized mates | Pass |
| Mate coincidence from n = 1 via Marcovecchio Thm 3.7 | Flag: citation confirmed, substitutions not re-derived, not used for the bound |
| 25,961 rays searched | Pass (count reproduced; scores are diagnostics) |
| New ζ(3) kernel: U_n = A_n ζ(3) − B_n; 2 d(25n)³ clears | Pass |
| 490-cell divisor, mod p and mod p² | Pass |
| Saddle bounds; independence in {n, n+2, n+4} for n ≥ 1000 | Pass, thin constants |
| \|qζ(3) − p\| > 2^(−2^200) q^(−4.303681513442) | Pass |
| \|qζ(3) − p\| ≥ (ζ(3) − 1) q^(−4.314329691) | Pass, margin 2e-11 (mesh sample-tested) |
| Prime sums, CF joins, π² and π√d corollaries | Pass |
| No unrefereed Leibtag result in either proof | Pass |

**2. Recomputation**

Replay: 150/150 hashes; `--full` passes in 17 minutes, including both meshes, the 1,454-witness reconstruction and the CF bridges (31 slabs each, surplus 88 and 92). GMP/MPFR headers were present and the old build bug is fixed, so no fallback was needed. My own Arb + half-GCD certificates from Round 15 cover the same bridge statement (surplus 104 and 106).

**ζ(2), six shells in every period**
- **Proof:** read line by line; the PDF appendix and the archive file carry the same text. Vandermonde clearing, the step at p^v in (12n, 13n], the Gauss valuation ρ − 1, the residues and polynomial part, the harmonic readout at η = Cp and the Lucas step for the Newton readout all check. Nothing uses p > n. The baseline carry is proved here as well, so the Round 16 dependence on Lemma 6.20 is gone, not hidden.
- **Chamber certificate:** single signature and deg Q < p − 1 hold on all 464 Farey-120 gaps and 458 Farey points inside E, and digit by digit at all 14,947 pairs (n, p) with p ≤ 500 inside E (periods up to 9). Outside E both hold on 0 of 3,922 gaps, so E is exactly where the argument applies.
- **Exact rows n = 1..150:** the row is the Round 16 row, so the inherited analytic bounds apply. Clearing holds with no factor 2. 21,810 prime tests, 0 violations, bound attained in 21,682; in period 1 inside E, 80 of 80.
- **Deeper periods:** my own p-adic evaluator (0 disagreements with exact rows on 2,234 pairs) gives 488 more tests in periods 2 to 10, n up to 5,410: 0 violations. In periods 5 to 10 inside E the bound is attained in 30 of 30.
- **Witnesses:** (82, 67) gives (5, 3). The other three table rows and all 183 chamber witnesses reproduce.
- **Rates:** ideal cost 10.821222773; my rigorous bound 10.821222780619, below the claimed 10.821222783833; exponent 3.58989684139396; loss 2^198.15; practical 3.5989424, least n 853,834 (mesh starts at 840,000). At 131 sampled n my sieve cost peaks at 10.834113, under 10.848.
- **Whipple and search:** 12 of 144 align, six at T = 10 and six at T = 11, with the two stated factorial classes. Marcovecchio's Theorem 3.7 reads as cited. My re-enumeration gives exactly 25,961 rays.

**ζ(3), new kernel**
- **Rows:** brute-force partial fractions equal the closed forms; the row is the same for every η in [2n, 15n]; rows n = 1..40 clear with 2 d³ and have A_n > 0. My quadrature on two vertical lines agrees with the exact rows to at least 189 digits (n = 1) and 198 digits (n = 2).
- **Proof:** the termwise bounds, the first-period harmonic readout, the trace argument and the principal-part reading all check. The mod p² step is sound: packets of degree 0 and 1 are exact by hypothesis, higher packets vanish to order two in their own class and agree to first order elsewhere, and Σ 1/(k − h) ≡ 0 removes the first-order term of the full blocks. The cutoff p² > 40n is exactly what the one-level counting needs (largest difference 40n, pole heights below 38n).
- **Table:** my own pointwise replay of the proof's hypotheses (own class bookkeeping, every η tried) reproduces every column at all 10,018 eligible (n, p) with p ≤ 181 and at 408 sampled pairs in periods 5 to 13. Valuations from my p-adic evaluator: 19,457 tests (every pair to p ≤ 200, a sample to p ≤ 900, periods up to 22), 0 violations, table value attained in every sampled cell.
- **Witnesses:** all 1,454 reproduce exactly, plus the 16 exterior cells. (17578, 839) has cleared valuations (7, 4), so exactly 4. It sits 801 inside the cutoff (839² = 703,921 against 40n = 703,120).
- **Contour:** re-derived by hand (reflection sign, n^(−3/2), Binet 0.1451/n, Re F″ > 0, both tails). Re F* = −63.24750898037256; error 0.1065 < 0.12; phase step −2.81985, inside (−2.84, −2.80); growth rate 87.05351286275768.
- **Exponents:** ideal cost 34.908510580782; my rigorous bound 34.908510595528; exponent 4.303681513441; loss 2^199.46; practical 4.31432969098, least n 411,176 (mesh starts at 400,000). Sampled cost peaks at 34.940222, under 34.965.

**Prime sums, joins, corollaries**
- **Sources:** Broadbent et al. re-read today. Cor. 2.1 holds for all x ≥ 0; Cor. 15.1 for log 11 < b ≤ 19 log 10; Table 8 gives 2.45299e-12 at b = 100 (later rows are smaller, checked in Round 14); 4.60e-14 from e^3000. Both meshes use them as stated.
- **Overflow:** none. 64-bit values stay below 4e16 and 128-bit products below 1e27 (limit 1.7e38).
- **Corollaries:** the π² and π√d algebra checks, including p/q ≤ 0.

**Self-containment:** Leibtag et al. appear only as the source of the ζ(2) row and as motivation. Neither proof chain reads their lemma, their table or their supplement.

**3. Flags**

No bug found. Fragile constants, assumptions and things I did not do:

1. **Thin by design (ζ(3)).** sup |(log A)′| is 0.70382 against 0.71; the Gaussian constant is 3.19375 against 3.2; growth and decay are rounded with 3e-13 and 6e-13 to spare; the sharp cost has 1e-12; the practical exponent 2e-11. All true, none generous.
2. **Appendix F does not carry the last digits.** Its cost 34.9085106157 (ε = 3e-12) gives 5.303681517217. The headline needs the ε = 2.46e-12 accounting in `win.py`, which I reproduced. The PDF says this in one line only.
3. **"Self-contained" means up to published prime bounds.** Table 8 and Cor. 15.1 of Broadbent et al. and Rosser-Schoenfeld (3.36) carry every prime sum. I did not fetch Rosser-Schoenfeld; its 1.4262 agrees with my sieve (1.42619).
4. **The mates no longer matter.** Coincidence at every n rests on Marcovecchio's theorem plus twelve substitutions I did not re-derive. Round 16 numerics covered n ≤ 44.
5. **Meshes.** The 247,647 and 365,430 interval covers were replayed, read and sample-tested, not rebuilt independently. An onset is needed: below the stated ones the caps fail in places (10.852 at n = 200,000; 34.966 at n = 110,956).
6. **Search claims are descriptive.** I checked the ray count, not the 21,832 scored rays or the 40,618 ζ(3) candidates. The ζ(3) screen score 5.29213 is more optimistic than what is proved. No optimality is claimed.
7. **Tests are finite.** Divisibility in every period rests on the two proofs. My tests reach period 10 for ζ(2) and 22 for ζ(3).
8. **Replayed only:** appendices H and I (the original ζ(3) kernel, its 270 cells, the ₅F₄ obstruction).
9. **Cosmetic.** `r16/cmf2/arch/proof.md` still says Leibtag's divisor applies to (2a_n, 2b_n); the mesh sources still say Round 16; κ = 2 and κ = 6 are conservative.

Sources:
- [Broadbent, Kadiri, Lumley, Ng, Wilk, arXiv:2002.11068](https://arxiv.org/pdf/2002.11068)
- [Marcovecchio, Two integral transformations related to ζ(2), Moscow J. Combin. Number Theory 9 (2020)](https://msp.org/cnt/2020/9-4/moscow-v9-n4-p09-s.pdf)
- [Leibtag et al., New Directions in Irrationality, arXiv:2610.27799](https://arxiv.org/pdf/2610.27799)
- [Giraudin, arXiv:2609.26980](https://arxiv.org/pdf/2609.26980)
