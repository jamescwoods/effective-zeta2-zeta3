#!/usr/bin/env python3
"""Unified verifier for the certificates behind

    Effective irrationality measures for zeta(2), pi^2 and zeta(3)
    from periodic prime cancellation in Barnes-type integrals.

Usage (from any directory, Python 3.10+, without -O):

    python3 verify.py            22 fast checks (about one minute)
    python3 verify.py --full     all 36 checks: adds the witness tables, quadratures, both prime
                                 meshes and the continued-fraction bridges (about 20 minutes)
    python3 verify.py --list     list the checks and the statement each one supports
    python3 verify.py --only z3  run the checks whose label contains the given text
    python3 verify.py --audit    afterwards run the independent audit programs (audit/run_audit.py)

Every check runs a certificate program from certificates/ and requires both a zero exit
status and the presence of the listed strings in its output.  SHA256SUMS is checked before
and after the run.  Requirements: a C++17 compiler with GMP (gmpxx); for --full also the MPFR
development headers and the Python package mpmath; for --audit also python-flint, numpy and
sympy.  No network access is used.  Statement numbers refer to paper.pdf.
"""
import argparse
import hashlib
import os
from pathlib import Path
import subprocess
import sys
import time
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
R17 = ROOT / "certificates" / "round17"
R18 = ROOT / "certificates" / "round18"
ENV = {**os.environ, "PYTHONDONTWRITEBYTECODE": "1", "PYTHONUNBUFFERED": "1",
       "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1"}

# (label, level, tree, script, arguments, required output, what it certifies)
#   tree 17: run from certificates/round17 (its scripts locate their inputs from that root)
#   tree 18: run from the directory of the script
CHECKS = [
    # ---------------------------------------------------------------- published prime bounds
    ("primes/table8", "default", 17, "r16/legacy/prime/prime_join.py", [],
     ["relative theta error <2.46e-12"],
     "Inequality (6): Table 8 of Broadbent et al. gives |psi(x)-x|, |theta(x)-x| < 2.46e-12 x for x >= e^100"),
    # ---------------------------------------------------------------- zeta(2): arithmetic
    ("z2/shells", "default", 17, "r17/z2base/periodic.py", [],
     ["six one-digit clauses extend to every positive integer period"],
     "Theorem A, chamber certificate: single signature and deg Q < p-1 on the six intervals"),
    ("z2/rows-small", "default", 17, "r17/audit/z2_small_divisor.py", [],
     ["8 combined periodic deletion 2098672134233255862001788961289336179"],
     "Theorem A: exact rows n = 1..8 stay integral after the full prime deletion"),
    ("z2/witnesses", "full", 17, "r17/z2base/cell_sharpness.py", [],
     ["exact sharpness witnesses in cycle-zero and first translated chamber cells: 183 maximum n 209"],
     "Section 3.5: 183 exact witnesses, the exponent of Theorem A is attained on every cell in periods 0 and 1"),
    # ---------------------------------------------------------------- zeta(2): analytic
    ("z2/contour", "default", 17, "r16/cmf2/arch/verify_cmf2_arch.py", [],
     ["exp(-24.46784213193003 n)", "exp(38.16873290960620 n)", "block rank {n,n+2,n+4}"],
     "Proposition 4.1: growth, decay and three-index independence for the zeta(2) row"),
    ("z2/quadrature", "full", 17, "r16/cmf2/arch/check_cmf2_integrals.py", [],
     ["relative test exceeds 100 digits"],
     "Proposition 2.1: exact zeta(2) rows against direct quadrature of the Barnes integral (n = 1, 2)"),
    ("z2/quadrature-digits", "full", 17, "r17/audit/z2_digits.py", [],
     ["105 certified matching digits at n= 2"],
     "rational enclosure of the printed zeta(2) contour values"),
    # ---------------------------------------------------------------- zeta(3): arithmetic
    ("z3/cells", "default", 17, "r17/z3winner/native/check.py", [],
     ["Native chambers 490 first-period flags 88 14 periodic flags 88 14 max weight 4"],
     "Theorem B: regenerates the 490-cell table from the kernel and compares it with cells.tsv"),
    ("z3/periods", "default", 18, "z3search/periods.py", [],
     ["period 8 : 490 exact weights agree."],
     "Theorem B: exact substitution in periods 1..8 reproduces all 490 periodic weights"),
    ("z3/rows-small", "default", 17, "r17/z3winner/rows.py", ["--cells", "r17/z3winner/native/cells.tsv"],
     ["8 Qbits 988 den(P)bits 423 deleted 5815720026928735435832242579353883858071350709878770244434871952659113571317209624345251602256732755305236058737"],
     "Theorem B: exact rows n = 1..8 stay integral after the full prime deletion"),
    ("z3/trace-sharpness", "default", 17, "r17/z3winner/sharp_trace.py", [],
     ["exact spectral-parameter evaluations verified"],
     "Appendix B.5: the second-order trace lemma cannot be raised to third order in general"),
    ("z3/witnesses", "full", 17, "r17/z3winner/witness/witness.py", [],
     ["stripped-factorial prime-power checks 1454", "exterior head cells, raw Q unit 16"],
     "Section 3.5: 1,454 witnesses, the exponent of Theorem B is attained on every cell in periods 0, 1, 2"),
    ("z3/witnesses-exact", "full", 17, "@exact_rows", [],
     ["Full exact integer reconstruction: 438 distinct indices, 1454 prime witnesses."],
     "Section 3.5: the same witnesses from whole exact integer rows (GMP)"),
    ("z3/anchors", "full", 17, "r17/audit/check_anchors.py", [],
     ["478 Counter"],
     "independent finite anchor test of the trace hypotheses"),
    ("z3/cells-independent", "full", 17, "r17/audit/z3_cells_independent.py", [],
     ["eligible prime checks 205"],
     "independent partial-fraction rows n = 1..10 against the table"),
    ("z3/deep-periods", "full", 17, "r17/audit/deep_periods.py", [],
     ["20 2 (19/20,20/21) 17578 839 4 7 4"],
     "exact p-adic valuations in periods 3, 5, 8, 12 and 20"),
    ("z3/quadrature", "full", 17, "r17/z3winner/rows.py", ["--quad", "--cells", "r17/z3winner/native/cells.tsv"],
     ["independent contour 2", "relative matching decimal digits 111"],
     "Proposition 2.2: exact zeta(3) rows against direct quadrature of the Barnes integral (n = 1, 2)"),
    ("z3/quadrature-digits", "default", 17, "r17/z3winner/directed_series.py", [],
     ["2 105"],
     "rational enclosure of the printed zeta(3) contour values"),
    # ---------------------------------------------------------------- zeta(3): analytic
    ("z3/contour", "default", 17, "r17/z3search/candidate_arch.py", [],
     ["rate -63247508980373 -63247508980372", "coefficient upper mesh 87053512862757 87053512862758",
      "step /2pi -10448793356907 -10448793356906"],
     "Proposition 4.2: growth, decay and three-index independence for the zeta(3) row"),
    # ---------------------------------------------------------------- sharp prime sums (Theorems 1.1 and 1.2)
    ("z2/sharp-join", "default", 18, "core/sharp2.py", [],
     ["clearing c ceiling times 10^15 10821222776561056", "measure ceiling times 10^15 4589896838948116"],
     "Theorem 1.1 and Proposition 5.2: clearing rate c <= 10.821222776561056, mu(zeta(2)) <= 4.589896838948116"),
    ("z3/sharp-join", "default", 18, "core/refine.py", [],
     ["c directed numerator/10^15 34908510589923184", "mu directed numerator/10^15 5303681512391999"],
     "Theorem 1.2 and Proposition 5.2: clearing rate c <= 34.908510589923184, mu(zeta(3)) <= 5.303681512391999"),
    # ---------------------------------------------------------------- optimal-prefactor laws (Theorem 1.3)
    ("z2/coefficient", "default", 18, "padic/coefficient_bound.py", [],
     ["all-n upper log |A_n|/n < 38168732909607 / 10^12"],
     "Proposition 4.1(i): positive-coefficient bound for the zeta(2) row"),
    ("z2/practical-join", "default", 18, "padic/practical_join.py", [],
     ["optimal-prefactor power < 3598933190332 / 10^12"],
     "Theorem 1.3: linear exponent 3.598933190332 for zeta(2) at the optimal prefactor"),
    ("z3/practical-join", "default", 18, "core/joins3.py", [],
     ["zeta3 optimal-prefactor linear exponent upper = 4.314314718127"],
     "Theorem 1.3: linear exponent 4.314314718127 for zeta(3) at the optimal prefactor"),
    ("z2/mesh", "full", 17, "r17/join/run_mesh.py", ["840000", "10000000000", "260", "108480"],
     ["covered 840000 through 9999999999", "max upper(1e-6) 10848000", "tail cap x1e9: 10842303905"],
     "Proposition 6.1: practical clearing rate c <= 10.848 for every n >= 840000 (integer sieve and tail)"),
    ("z3/mesh", "full", 17, "r17/join/win.py", ["200", "349650", "400000", "10000000000"],
     ["analytic cap x1e9 34948245089", "covered 400000 through 9999999999", "max upper(1e-6) 34965000"],
     "Proposition 6.1: practical clearing rate c <= 34.965 for every n >= 400000 (integer sieve and tail)"),
    ("bridge/cf", "full", 17, "r17/audit/run_bridge.py", [],
     ["minimum doubled size surplus 88", "minimum doubled size surplus 92"],
     "Proposition 6.2: |q xi - p| > 1/(2 q^(5/2)) for 2 <= q <= 2^(2^24), xi = zeta(2), zeta(3)"),
    ("bridge/witness-2", "full", 18, "core/bridge_witness.py", ["2", "128", "bridge2_small.hex"], [],
     "independent check of exported continued-fraction witnesses for zeta(2)"),
    ("bridge/witness-3", "full", 18, "core/bridge_witness.py", ["3", "128", "bridge3_small.hex"], [],
     "independent check of exported continued-fraction witnesses for zeta(3)"),
    # ---------------------------------------------------------------- pi^2 (Theorem 1.3)
    ("pi2/prefactor", "default", 18, "core/check.py", [],
     ["pi^2 optimal prefactor 10-pi^2, linear exponent 35989337/10000000"],
     "Theorem 1.3 for pi^2: the finite comparisons for |q pi^2 - p| >= (10 - pi^2) q^(-3.5989337)"),
    # ---------------------------------------------------------------- limits of the method (Section 7)
    ("limits/six-shell-census", "default", 18, "padic/mesh_certificate.py", [],
     ["exact test histogram (extra factors above the Round 17 law): [(0, 10855), (1, 22)]",
      "target 91/20 saturated-gap component cap 99", "target 9/2 saturated-gap component cap 336"],
     "Theorem 7.1: whole-row valuations for n <= 280 and the 99- and 336-interval bounds"),
    ("limits/whole-rows", "default", 18, "padic/crosscheck_refined.py", [],
     ["168 residue pairs"],
     "whole integer rows against 168 independent p-local residue pairs"),
    ("limits/odd-reflection", "default", 18, "symmetry/symmetry_derivative.py", ["@quad"],
     ["primitive normalization rate sample"],
     "reflection identities and the differentiated kernel (Proposition 7.2)"),
    ("limits/even-family", "default", 18, "symmetry/even_control.py", ["@quad"],
     ["Primitive even-family linear forms larger than 1 for all n=1..32"],
     "the explicit even family has no small linear forms for n <= 32"),
    ("limits/split-poles", "default", 18, "disjoint/check_split.py", ["@quad"],
     ["row 2 2 clear"],
     "exact rows for the mirror-split family (Proposition 7.3)"),
    ("limits/row-engine", "default", 18, "rows/barnes_rows.py", ["@quad"],
     ["four_simple"],
     "independently derived row engine on seven kernel profiles"),
]


def manifest_check(tag):
    lines = (ROOT / "SHA256SUMS").read_text().splitlines()
    for line in lines:
        digest, name = line.split("  ", 1)
        if hashlib.sha256((ROOT / name).read_bytes()).hexdigest() != digest:
            raise SystemExit(f"SHA256 mismatch for {name} ({tag})")
    print(f"SHA256SUMS: {len(lines)} files verified ({tag})", flush=True)


def run_check(check, quad):
    label, level, tree, script, args, expected, what = check
    args = [a for a in args if a != "@quad"] + (["--quad"] if quad and "@quad" in args else [])
    if script == "@exact_rows":
        with TemporaryDirectory() as tmp:
            exe = str(Path(tmp) / "exact_rows")
            src = R17 / "r17/z3winner/witness/exact_rows.cpp"
            build = subprocess.run([os.environ.get("CXX", "c++"), "-O3", "-std=c++17", str(src), "-lgmpxx", "-lgmp", "-o", exe],
                                   stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
            if build.returncode:
                return False, build.stdout
            result = subprocess.run([exe, str(R17 / "r17/z3winner/witness/witnesses.tsv")],
                                    stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, env=ENV)
    else:
        base = R17 if tree == 17 else R18
        file = base / script
        cwd = base if tree == 17 else file.parent
        result = subprocess.run([sys.executable, str(file), *args], cwd=cwd, env=ENV,
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    out = result.stdout
    if result.returncode:
        return False, out
    if script == "z3search/periods.py":
        if out.strip() != (R18 / "z3search/periods.out").read_text().strip():
            return False, out + "\n[transcript differs from periods.out]"
    missing = [s for s in expected if s not in out]
    if missing:
        return False, out + "\n[missing expected output: %s]" % missing
    return True, out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--full", action="store_true", help="also run witnesses, quadratures, prime meshes and CF bridges")
    ap.add_argument("--list", action="store_true", help="list the checks and exit")
    ap.add_argument("--only", metavar="TEXT", help="run only the checks whose label contains TEXT")
    ap.add_argument("--verbose", action="store_true", help="print the full output of every check")
    ap.add_argument("--audit", action="store_true", help="afterwards run the independent audit programs in audit/")
    args = ap.parse_args()
    if not __debug__:
        raise SystemExit("run without -O: the certificate programs use assertions")
    selected = [c for c in CHECKS if (args.full or c[1] == "default") and (not args.only or args.only in c[0])]
    if args.list:
        for label, level, tree, script, a, expected, what in CHECKS:
            print(f"{label:26s} [{level:7s}] round{tree}/{script} {' '.join(x for x in a if x != '@quad')}\n{'':26s} {what}")
        return
    manifest_check("before")
    failed = []
    start = time.time()
    for check in selected:
        t0 = time.time()
        ok, out = run_check(check, args.full)
        status = "PASS" if ok else "FAIL"
        print(f"{status}  {check[0]:26s} {time.time() - t0:7.1f} s   {check[6]}", flush=True)
        if args.verbose or not ok:
            print(out[-6000:], flush=True)
        if not ok:
            failed.append(check[0])
    manifest_check("after")
    if failed:
        raise SystemExit(f"FAILED: {failed}")
    mode = "full" if args.full else "default"
    print(f"All {len(selected)} checks passed ({mode} mode, {time.time() - start:.0f} s).", flush=True)
    if args.audit:
        raise SystemExit(subprocess.run([sys.executable, str(ROOT / "audit" / "run_audit.py")], env=ENV).returncode)


if __name__ == "__main__":
    main()
