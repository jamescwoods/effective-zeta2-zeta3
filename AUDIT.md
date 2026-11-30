# Independent audit record

This file records what the independent audit of this work checked, what it did not check, which flags it raised, and how each flag is handled in this release. The audit was carried out by Claude Fable 5.2 (Anthropic; sessions configured as `claude-fable-5-2`), an AI system that did not produce the proofs or the certificates. It is not a formal verification, and no human mathematician has checked the proofs.

## 1. What was audited

The proofs and certificates were produced by GPT-6.2 Astra (OpenAI) in two rounds and audited round by round.

| Round | Material | SHA-256 |
|---|---|---|
| 17 | `Round_17_Verification.zip` | `6bfb78cc4c7b3c954f0d11ae868deb962f755fde98dc7db434b94b32f3124116` |
| 17 | `Round_17_Barnes_Bounds.pdf` | `b5b0996d548c3b4224243317ea5d609c69ea4696bf02fa5740e5fdcf6db149f9` |
| 17 | `Round_17_Proof_Appendix.pdf` | `658fe898ac4f510a5a9b845483d475eabf6b8b8fdb0fc1d17f900ea5e4c7c66f` |
| 18 | `Round_18_Verification.zip` | `10826066dc548cad59b7eb8268a80998b7823ffc2f99d802345b9d61e4dc7092` |
| 18 | `Round_18_Barnes_Audit.pdf` | `50dfc19fe6f5fa3ae65ad614fc8bae683497483ba9fe841e129f8965c9c16d2c` |

Round 17 contained the two divisibility theorems (Theorems A and B of the paper), the new ζ(3) kernel, both contour arguments, the prime meshes and the continued-fraction bridge. Round 18 contained the sharp prime sums behind Theorems 1.1 and 1.2, the polynomial prefactors and joins behind Theorem 1.3, the π² statement, and the three obstructions of Section 7.

## 2. Method

For every claim the audit (a) read the proof line by line, (b) replayed the supplied verifier on a copy after checking the archive hashes and scanning the code, and (c) recomputed the claim with separately written code, reading the supplied tables as data only. The audit programs are in `audit/`.

## 3. Verdicts

**Round 17: pass on every headline claim, no error found.** Both records stand without any result of Leibtag et al.

**Round 18: pass, with zero mathematical errors.** One build error had returned (flag R18-1 below).

## 4. Independent recomputation

Arithmetic, ζ(2) (Theorem A)
- Exact rational rows for n = 1..150: clearing by lcm(1..12n) lcm(1..13n) holds; 21,810 prime tests of the exponent h + [f in E], no violation, bound attained in 21,682.
- A separate p-adic evaluator, in agreement with the exact rows on 2,234 pairs, gives 488 further tests in periods 2 to 10 (n up to 5,410): no violation; attained in 30 of 30 sampled pairs in periods 5 to 10 inside E.
- The two chamber conditions (single signature, deg Q < p − 1) hold on all 464 gaps and 458 points of the Farey partition of order 120 inside E, and digit by digit at all 14,947 pairs (n, p) with p ≤ 500 inside E. Outside E they hold on none of 3,922 gaps.
- All 183 witnesses reproduce.

Arithmetic, ζ(3) (Theorem B)
- Brute-force partial fractions equal the closed forms; rows n = 1..40 clear with 2 lcm(1..25n)³ and have A_n > 0.
- A pointwise replay of the hypotheses of the termwise and trace tests, with independent bookkeeping and every cutoff tried, reproduces every column of the 490-cell table at all 10,018 eligible pairs with p ≤ 181 and at 408 sampled pairs in periods 5 to 13.
- 19,457 valuation tests with a separate p-adic evaluator (every pair to p ≤ 200, a sample to p ≤ 900, periods up to 22): no violation, table value attained in every sampled cell.
- All 1,454 witnesses and the 16 exterior cells reproduce.

Analysis
- Quadrature of both Barnes integrals on two vertical lines at n = 1, 2 agrees with the exact rows to more than 100 digits.
- ζ(3) contour argument re-derived by hand; every constant of both contour arguments recomputed in high precision.
- Both coefficient bounds, the Fourier bound for binomials, and the polynomial prefactors 0.082, 0.09, 8 and 0.01 checked (actual values 0.08156, 0.08849, lattice sum at most 8√j, 0.00713).

Prime sums and joins
- Statements of Broadbent et al. checked at the source (Table 8, Corollaries 2.1 and 15.1, the bound 4.60e-14 from e^3000).
- Both sharp clearing rates recomputed with exact period sums (digamma differences in ball arithmetic): 10.82122277656095 and 34.90851058971704, below the claimed 10.821222776561056 and 34.908510589923184.
- Practical clearing rates sampled at 131 indices each with an independent sieve to 2^29: largest 10.834113 (n = 894178) against 10.848, and 34.940222 (n = 427089) against 34.965. No 64-bit or 128-bit overflow in the mesh programs.
- Both joins of Theorem 1.3 recomputed (3.59893319033158 and 4.31431471812649; least indices 853,832 and 411,174). The π² statement checked, including a direct test for 2 ≤ q ≤ 200,000.
- Continued-fraction bridge: an independent certificate with Arb enclosures and a separately written half-GCD (minimum surplus 104 and 106 against the certificate's 88 and 92).

Limits of the method
- The census of Theorem 7.1 repeated with the independent p-adic evaluator: the same 10,877 pairs, 10,855 attaining the bound, the same 22 exceptions, the same per-shell counts. Exact gap masses 0.119414882 (99 gaps) and 0.272310582 (336 gaps).
- Propositions 7.2 and 7.3 checked by hand.

## 5. Flags and their resolution

| Flag | Raised | Resolution in this release |
|---|---|---|
| R17-1. Several ζ(3) constants are thin by design (for example sup of the amplitude derivative 0.70382 against 0.71; Gaussian constant 3.19375 against 3.2). | Round 17 | Unchanged. Appendix C prints the recomputed value next to each certified bound. |
| R17-2. The Round 17 appendix computed the ζ(3) clearing rate with ε = 3e-12, which does not give the last digits of the headline. | Round 17 | Fixed. The paper states ε = 2.46e-12 and derives it (Section 5, Appendix D.1); Appendix D.2 gives the full accounting for both constants, and the headline exponents come from that accounting. |
| R17-3. "Self-contained" means up to published prime bounds. Rosser-Schoenfeld was not consulted at the source. | Round 17 | Stated in the abstract and in Section 1.2, which lists every external input. The Rosser-Schoenfeld inequality (3.36) was confirmed against a secondary source (the Metamath database entry `ax-ros336`, quoting Theorem 13 on p. 71) and against a sieve to 2^29; the paper itself was still not opened. |
| R17-4. The coincidence of the two Whipple mates at every n rests on Marcovecchio's Theorem 3.7 plus substitutions that were not re-derived. | Round 17 | Removed. The mates are not used in any proof and are not part of the paper or the repository. |
| R17-5. The two interval covers behind Proposition 6.1 were replayed, read and sampled, not rebuilt independently. | Rounds 17, 18 | Unchanged. Stated in Section 8 and Appendix D.3. |
| R17-6. Kernel-search claims are descriptive. | Rounds 17, 18 | The paper says the searches are heuristic and not part of the results. The search files are not included. |
| R17-7. Numerical tests are finite (period 10 for ζ(2), period 22 for ζ(3)). | Round 17 | Stated in Section 8. Divisibility in every period rests on the proofs. |
| R17-8. The original ζ(3) kernel and its obstruction were replayed only. | Round 17 | Removed; not used. |
| R17-9. Stale notes: a sentence about Leibtag's divisor in `r16/cmf2/arch/proof.md`; "Round 16" labels in the mesh sources. | Round 17 | Fixed in three files (Section 6 below). |
| R18-1. `core/zeta_cf.cpp` in the Round 18 archive lacked the MPFR define, so its `--full` run stopped at the bridge. | Round 18 | Fixed. The repository uses the corrected Round 17 program through `certificates/round17/r17/audit/run_bridge.py`; the Round 18 copies are not included. `verify.py --full` passes with the bridge (31 slabs each, surplus 88 and 92). |
| R18-2. Thin margins: threshold 411170 against a least index 411,174.7; 0.082 against 0.08156; exponents are ceilings with under 1e-12 to spare; the 99-gap bound has 2.3e-4 to spare. | Round 18 | Unchanged by design. |
| R18-3. Scope of the six-shell obstruction. | Round 18 | Stated after Theorem 7.1: a rule valid only for large n, a second extra power, or a change outside the six intervals is not excluded. |
| R18-4. The even family through n = 32 and the 168-row cross-check were replayed only. | Round 18 | Unchanged; they remain as checks `limits/even-family` and `limits/whole-rows`. |
| Misprint 1/200000 for 1/2000000 in the π² argument (caught by hand before Round 18). | Round 18 | The paper uses 1/2000000; Appendix E.2 notes that the larger constant would be false. |

## 6. Differences from the audited archives

`PROVENANCE.tsv` lists every certificate file with its SHA-256 and status. Of the 103 certificate files, 100 are byte-identical to the audited files and 3 were edited:

- `certificates/round17/r16/cmf2/arch/proof.md`: the opening paragraph now defines the row by its finite formulas and says that no result of Leibtag et al. is used; the sentence about their divisor is replaced by a pointer to the divisibility proof in `r17/z2base/proof.md`.
- `certificates/round17/r17/join/prime_mesh.cpp` and `winning_mesh.cpp`: the first comment line only (stale "Round 16" description). No code changed.

149 archive files were not carried over: the Whipple mates and their coincidence proof, the original ζ(3) kernel, the kernel searches and perturbation screens, the Round 16 files that depended on Lemma 6.20 of Leibtag et al., duplicated inputs, the Round 18 copies of the bridge program, logs, and the per-round manuscripts and verifiers. None of them is used by any proof in the paper. `verify.py` replaces the two per-round verifiers.

New in this release: `paper.pdf`, `appendix.pdf` and their sources, `verify.py`, `README.md`, this file, `PROVENANCE.tsv`, the `audit/` directory, the licence files (`LICENSE`, `LICENSE-CC-BY-4.0`, `LICENSE-MIT`), `.zenodo.json` and `.gitattributes`. `LICENSE-CC-BY-4.0` is the legal code as published by Creative Commons, copied from the plain-text copy shipped with the TeX Live `doclicense` package.

## 7. Checks added during consolidation

While writing the paper and the appendix, the auditing system added the following checks of the consolidated text. They are in `audit/` and run with `python3 audit/run_audit.py`.

- `appendix_lemma_A5.py`: the local factorization of Lemma A.5 as printed (valuation, roots, the unit κ and the polynomial Q) on all 327,247 residue classes for n ≤ 40, and on the 297 pairs (n, p) inside E the conditions deg Q < p − 1, Σ Q(k) = 0 and a single signature.
- `contour_numeric.py`: the identities (C.2) and (C.4) of the appendix, with their signs, against the exact rows at n = 1, 2; the Stirling form with n|E_n| below 0.1; the Gaussian comparisons (C.3) and (C.5) at eight indices from 1000 to 20000, where the observed deviation is at most 2.3e-4 against the proved bounds 0.2 and 0.12; the refined bounds of Propositions 4.1(ii) and 4.2(ii) at those indices.
- `check_z2_formula.py`: Proposition 2.1 as printed, at n = 1, 2.
- Every witness quoted in the appendix was recomputed with the independent evaluators.

## 8. Runs made on this repository

- `python3 verify.py --full`: all 36 checks passed (994 s on two cores), on a fresh copy of the repository. The log is `audit/logs/release/verify_full.log`. The run was made before the release logs, the licence files and the final wording of the byline and of Section 8 were added; the certificate files and `verify.py` did not change afterwards, and the default run was repeated on the final tree.
- `python3 audit/run_audit.py`: all 15 programs of the quick set passed. The log is `audit/logs/release/run_audit_quick.log`, with one output file per program next to it.
- The eight longer runs of `run_audit.py --long` were executed one by one with the same arguments, and the pass criteria of the runner were checked against their outputs (`audit/logs/release/long_*.log`).

## 9. Limits of this record

- The audit is not a formal proof check and was carried out by an AI system.
- The paper and the appendix were written by the auditing system from the audited proof files. The consolidated text follows those files, but it has not been checked by a party independent of its author.
- Propositions 6.1 and 6.2 rest on long exact computations. The first was replayed and sampled; the second was certified independently.
- The external inputs (Broadbent et al., Rosser-Schoenfeld, the Amdeberhan-Zeilberger series) are taken as published.

## 10. Running the audit programs

```
python3 audit/run_audit.py          # quick set: 15 programs, about 5 minutes
python3 audit/run_audit.py --long   # all 23 runs, about 35 minutes
```

The runner compiles `z2padic.cpp` and `z3padic.cpp` in a temporary directory and runs each program against `certificates/`. Requirements: `mpmath`, `python-flint`, `numpy`, `sympy`, a C++17 compiler. The outputs of the original audit runs are in `audit/logs/round17` and `audit/logs/round18`; the outputs of the runs made on this repository are in `audit/logs/release`.
