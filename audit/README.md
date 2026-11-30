# Independent audit programs

These programs were written by the auditing system (Claude Fable 5.2, Anthropic) separately from the certificate programs in `certificates/`. They read the certificate tables as data only and recompute the claims with their own code. `AUDIT.md` in the repository root summarizes the results. Nothing in this directory is part of a proof.

Run them with

```
python3 audit/run_audit.py          # quick set: 15 programs, about 5 minutes
python3 audit/run_audit.py --long   # all 23 runs, about 35 minutes
python3 audit/run_audit.py --list   # what each program checks
```

The runner compiles the two C++ evaluators in a temporary directory and runs each program there. Requirements: Python 3.10 or later with `mpmath`, `python-flint`, `numpy` and `sympy`; a C++17 compiler.

Logs:

- `logs/round17/`, `logs/round18/`: outputs of the original audit runs and the two audit reports as they were delivered. The reports also discuss material of the audited archives that is not part of this release (the Whipple mates, the original ζ(3) kernel, the kernel searches).
- `logs/release/`: outputs of `verify.py --full` and of `run_audit.py --long` on this repository.

## Programs

Names starting with `r17_` belong to the audit of Round 17 (divisibility theorems, kernels, contour arguments, meshes). They print the Round 17 values of the clearing rates and exponents, which Round 18 later sharpened. Names starting with `r18_` belong to the audit of Round 18 and use the final constants of the paper.

| Program | What it checks |
|---|---|
| `r16lib.py` | Shared library: exact rational rows by partial fractions, harmonic numbers, primes. |
| `z2padic.cpp`, `z3padic.cpp` | p-adic evaluators of the two rows modulo p^6 (64-bit modular arithmetic, no big numbers). Input lines `n p`; output the valuations of the two coordinates. |
| `check_z2_formula.py` | Proposition 2.1 as printed: exact row from the definition, independence of η, and the Barnes integral on two lines, n = 1, 2. |
| `r17_z2rows.py [NMAX]` | ζ(2): exact rows from the definition, baseline clearing at every prime, and the exponent h + [f in E] for every prime p > √(50n). Default NMAX = 150 (long). |
| `r17_z2cert.py [PMAX]` | ζ(2): the two chamber conditions (single signature, deg Q < p − 1) on the Farey partition of order 120 and digit by digit for all pairs with p ≤ PMAX. |
| `r17_z2deep.py`, `r17_z2deeper.py` | ζ(2): valuations in deep periods with the p-adic evaluator. |
| `r17_z2rate.py` | ζ(2): growth and decay of exact rows against the analytic rates. |
| `r17_z3.py [NROW]` | ζ(3): exact rows, baseline clearing, saddle constants, coefficient rate, quadrature, cross-check of the p-adic evaluator. |
| `r17_z3quad.py` | ζ(3): quadrature of the Barnes integral on two lines in ball arithmetic, n = 1, 2. |
| `r17_z3replay.py ARCH PMAX`, `r17_z3replay_deep.py` | ζ(3): pointwise replay of the hypotheses of the termwise and trace tests for actual pairs (n, p), every cutoff tried, compared with the 490-cell table and with p-adic valuations. |
| `r17_z3table.py ARCH PMAX` | ζ(3): the table against p-adic valuations of the cleared rows. |
| `r17_wit.py ARCH` | All witness tables of both kernels against the independent evaluators. |
| `r17_mass.py ARCH` | Prime masses, clearing rates and exponents with independent accounting (Round 17 values). |
| `r17_mesh.py ARCH [NS]` | Sampled exact clearing costs with an independent sieve to 2^29, against the practical caps 10.848 and 34.965. The default NS = 60 gives the 131 sampled indices quoted in the paper. |
| `r17_resid.py` | ζ(3): exact residuals of small rows. |
| `r18_sharp.py ARCH` | Both sharp clearing rates of Proposition 5.2 with exact period sums (digamma differences in ball arithmetic), and the exponents of Theorems 1.1 and 1.2. |
| `r18_joins.py` | The polynomial prefactors, both joins of Theorem 1.3 and the π² statement, including a direct test for 2 ≤ q ≤ 200000. |
| `r18_census.py [NMAX]` | The census of Theorem 7.1 with the p-adic evaluator and exact gap masses. Default NMAX = 280. |
| `cfbridge13.py TOP zeta2\|zeta3`, `myhgcd.py` | Independent certificate for Proposition 6.2: enclosure from Arb, fractions from a separately written half-GCD, every fraction re-verified exactly. TOP = 16777216 gives the full statement (about a minute for each constant). |
| `appendix_lemma_A5.py [NMAX]` | Lemma A.5 and Corollary A.6 of the appendix as printed, on every residue class for n ≤ NMAX. |
| `contour_numeric.py` | Numerical check of the contour identities and Gaussian comparisons of Appendix C. |
| `make_provenance.py DIR17 DIR18` | Regenerates `PROVENANCE.tsv` from the two audited archives (needs the archives). |

`ARCH` is `certificates/round17` for the `r17_` programs and `certificates/round18` for `r18_sharp.py`.
