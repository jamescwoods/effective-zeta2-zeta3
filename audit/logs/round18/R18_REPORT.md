**Round 18 verdict: Pass, with zero mathematical errors. One build bug has come back.** All four load-bearing pieces reproduce from my own code. The `--full` replay stops at the continued-fraction bridge because `core/zeta_cf.cpp` is again the old file without the MPFR define; with that one define the bridge reproduces both logs.

**1. Verdict by piece**

| Piece | Verdict |
|---|---|
| Replay: 100/100 hashes; default `verify_r18.py` | Pass (22 checks, 45 s) |
| `--full` | Flag: 31 checks pass, then `core/bridge.py` fails to compile (build bug, fixed by `-DHAS_MPFR_H=1`) |
| (a) c ≤ 10.821222776561056, μ(ζ(2)) ≤ 4.589896838948116 | Pass |
| (a) c ≤ 34.908510589923184, μ(ζ(3)) ≤ 5.303681512391999 | Pass |
| (b) ζ(2): a₀ = 0.082, e₀ = 0.09, N₀ = 853000, exponent 3.598933190332 | Pass |
| (b) ζ(3): a₀ = 8, e₀ = 0.01, N₀ = 411170, exponent 4.314314718127 | Pass, thin onset |
| (c) \|qπ² − p\| ≥ (10 − π²) q^(−3.5989337); the 1/2000000 correction | Pass |
| (d) 10,855 of 10,877 census; 99-gap and 336-gap bounds | Pass |
| (d) odd-reflection and split-pole obstructions | Pass |

**2. Recomputation**

- **(a) Sharp costs.** I replaced their convexity tail by exact period sums (digamma differences in Arb ball arithmetic). ζ(2): 26 arcs of total length 439/455 from my own weights; c ≤ 10.82122277656095, under the claimed 10.821222776561056; exponent 4.58989683894811598. ζ(3): c ≤ 34.90851058971704, under 34.908510589923184; exponent 5.30368151239199894. Losses 2^198.14 and 2^199.46. The ε = 2.46e-12 envelope is justified in `sharp2.md` from Table 8 alone plus a trivial bound on ψ − θ.
- **(b) Prefactors.** Read both proofs line by line: the Fourier bound max P(Bin(N,p) = k) ≤ √(π/(8Np(1−p))), the conditioning argument for ζ(2), G″ < −2/5 and the lattice sum ≤ 8√j for ζ(3), and both determinant joins. Constants: 0.08156 < 0.082; 0.08849 < 0.09; 0.00713 < 0.01. Joins: 3.59893319033158 and 4.31431471812649, both under the claims. Least indices 853,832 and 411,174.
- **(c) π².** T − t = 5.097e-7, above 1/2000000 and not above 1/200000, so your correction is necessary and right. The PDF, `core/report.tex`, `core/theory.md` and `core/check.py` all carry 1/2000000 already. (2^24 − 3)/2000000 = 8.3886; 6^t = 631.7 < 640; 256(2 − ζ(2)) = 90.90 > 640(10 − π²) = 83.45. Direct check for 2 ≤ q ≤ 200,000 passes; equality only at (10, 1).
- **(d) Obstruction.** My own p-adic evaluator on all 10,877 pairs (n ≤ 280): 10,855 attain the Round 17 guarantee, 22 gain one, none gain two; per-shell counts 8147, 974, 502, 417, 534, 281; the 22 surplus cases match theirs. Exact gap masses: 99 largest 0.119414882 (bound 0.119430671, needed 0.119660870); 336 largest 0.272310582 (bound 0.272341625, needed 0.272619539). With 100 or 337 gaps the bound fails, so the counts are sharp for this census.
- **Reflection and split poles.** A_{c−k} = −A_k under odd reflection, so the ζ(3) coefficient vanishes; the example gives 2ζ(2) + 13/16 by hand. The split-pole bound π/(32 b*) follows as written.

**3. Flags**

1. **Build bug, again.** `core/zeta_cf.cpp` is the pre-Round-17 file. `--bridge` and `--full` fail on a machine with the MPFR header. With the define both bridges match the shipped logs (31 slabs, surplus 88 and 92).
2. **Thin by design.** N₀ = 411170 against a least index of 411,174.7; a₀ = 0.082 against 0.08156; both practical exponents and both sharp exponents are ceilings with under 1e-12 to spare; the 99-gap bound has 2.3e-4 to spare.
3. **Scope of the obstruction.** It rules out one extra prime on at most 99 intervals inside the six shells, valid at every eligible index, with the analytic rates fixed. An eventual rule, a second extra power, or a change outside the shells is not covered. The text says so.
4. **Inherited inputs.** The practical joins rest on the Round 17 meshes (replayed and sample-tested, not rebuilt) and the continued-fraction bridge.
5. **Replayed only.** The kernel searches (2,167, 2,575 and 4,003 profiles), the third-order trace test, the even family through n = 32, and the 168-row cross-check.
