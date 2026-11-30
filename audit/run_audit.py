#!/usr/bin/env python3
"""Run the independent audit programs against the certificates in this repository.

    python3 audit/run_audit.py          quick set (a few minutes)
    python3 audit/run_audit.py --long   adds the longer runs (about an hour)
    python3 audit/run_audit.py --list   list the programs and what they check
    python3 audit/run_audit.py --only TEXT

The two C++ evaluators are compiled in a temporary directory and every program is run there, so
nothing is written into the repository.  A run passes if the program exits with status zero and
its output contains every expected string and matches none of the forbidden patterns.  Requirements: mpmath,
python-flint, numpy, sympy and a C++17 compiler.  Nothing here is part of a proof; these programs
recompute the claims of the paper independently of the certificate programs.
"""
import argparse
import os
import re
from pathlib import Path
import subprocess
import sys
import time
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
A17 = str(ROOT / "certificates" / "round17")
A18 = str(ROOT / "certificates" / "round18")
ENV = {**os.environ, "PYTHONDONTWRITEBYTECODE": "1", "PYTHONUNBUFFERED": "1",
       "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1"}

# (label, level, program, arguments, expected strings, forbidden strings, what it checks)
RUNS = [
    # ------------------------------------------------------------------ consolidated text (paper and appendix)
    ("formula/z2-row", "quick", "check_z2_formula.py", [],
     ["n = 2: a_n = 3100028861412579395135094199326 (sign (-1)^n a_n > 0: True)", "agrees with r_n (sign included)"], [],
     "Proposition 2.1 as printed: exact row and Barnes integral on two lines, n = 1, 2"),
    ("appendix/lemma-A5", "quick", "appendix_lemma_A5.py", ["24"],
     ["ALL PASSED"], [],
     "Lemma A.5 and Corollary A.6 as printed, every residue class for n <= 24"),
    ("appendix/lemma-A5-40", "long", "appendix_lemma_A5.py", ["40"],
     ["327247 residue classes checked for n <= 40; 297 pairs", "ALL PASSED"], [],
     "the same for n <= 40"),
    ("appendix/contour", "quick", "contour_numeric.py", [],
     ["ALL CHECKS PASSED"], [],
     "Appendix C: contour identities with signs at n = 1, 2; Gaussian comparisons at eight n >= 1000"),
    # ------------------------------------------------------------------ zeta(2), Theorem A
    ("z2/chambers", "quick", "r17_z2cert.py", ["200"],
     ["open gaps inside E: 464, failures 0", "Farey points inside E (singletons): 458, failures 0",
      "happen to hold: 0 of 3922", "failures 0; digit minimum differs from the real minimum in 0"], [],
     "chamber conditions on the Farey partition of order 120 and for all pairs with p <= 200"),
    ("z2/chambers-500", "long", "r17_z2cert.py", ["500"],
     ["open gaps inside E: 464, failures 0", "14947 pairs", "failures 0; digit minimum differs from the real minimum in 0"], [],
     "the same for all 14,947 pairs with p <= 500"),
    ("z2/exact-rows", "quick", "r17_z2rows.py", ["80"],
     ["exact rows n = 1..80: lcm(1..12n) lcm(1..13n) (A,B) integral in all but 0 rows", "6641 tests, 0 violations"],
     [r"violations [1-9]", r"baseline failures [1-9]"],
     "exact rows n <= 80: eta-independence, baseline clearing, exponent h + [f in E] at every prime"),
    ("z2/exact-rows-150", "long", "r17_z2rows.py", ["150"],
     ["exact rows n = 1..150: lcm(1..12n) lcm(1..13n) (A,B) integral in all but 0 rows", "21810 tests, 0 violations"],
     [r"violations [1-9]", r"baseline failures [1-9]"],
     "the same for n <= 150, as in the audit"),
    ("z2/rates", "quick", "r17_z2rate.py", [],
     ["n = 120: log|A_n|/n = 38.0666486464", "A_n integer: True"], [],
     "growth and decay of exact rows up to n = 120 against the analytic rates"),
    # ------------------------------------------------------------------ zeta(3), Theorem B
    ("z3/exact-rows", "quick", "r17_z3.py", ["40"],
     ["2 d_{25n}^3 (A_n, B_n) integral in 40 rows", "A_n > 0 always",
      "3280 eligible (n,p) with n <= 40: 0 disagreements"], [],
     "exact rows n <= 40: clearing, positivity, saddle constants, p-adic evaluator against exact rows"),
    ("z3/quadrature", "quick", "r17_z3quad.py", [],
     ["agrees with the exact row to"], [],
     "Proposition 2.2: quadrature in ball arithmetic on two lines, n = 1, 2"),
    ("z3/table", "quick", "r17_z3table.py", [A17, "100"],
     ["period 0: tests 823, violations 0", "period 1: tests 592, violations 0", "period 2: tests 67, violations 0"],
     [r"violations [1-9]"],
     "the 490-cell table against p-adic valuations, every eligible pair with p <= 100"),
    ("z3/table-200", "long", "r17_z3table.py", [A17, "200"],
     ["tests 13777, violations 0"], [r"violations [1-9]"],
     "the same for every eligible pair with p <= 200"),
    ("z3/replay", "quick", "r17_z3replay.py", [A17, "73"],
     ["pointwise replay for all 740 eligible (n,p)",
      "below the table in 0 cases, above the table in 0; actual valuation below my replayed exponent in 0; "
      "column mismatches b 0, q 0 (first period), trace flag 0"], [],
     "pointwise replay of the termwise and trace hypotheses, every cutoff, p <= 73"),
    ("z3/replay-181", "long", "r17_z3replay.py", [A17, "181"],
     ["pointwise replay for all 10018 eligible (n,p)",
      "below the table in 0 cases, above the table in 0; actual valuation below my replayed exponent in 0; "
      "column mismatches b 0, q 0 (first period), trace flag 0"], [],
     "the same for all 10,018 eligible pairs with p <= 181"),
    ("witnesses/all", "long", "r17_wit.py", [A17],
     ["zeta(3) witnesses.tsv: 1454 rows", "exterior.tsv: 16 rows", "zeta(2) local_sharpness.tsv: 183 rows", "failures 0"],
     [r"failures [1-9]"],
     "all witness tables of both kernels against the independent evaluators"),
    # ------------------------------------------------------------------ prime sums, joins, bridge
    ("primes/masses-r17", "quick", "r17_mass.py", [A17],
     ["ideal clearing 34.908510580782", "ideal clearing 10.821222773129"], [],
     "prime masses and clearing rates with independent accounting (Round 17 values)"),
    ("sharp/clearing-rates", "quick", "r18_sharp.py", [A18],
     ["(claimed 26 and 439/455)", "(claimed ceiling 10.821222776561056: True)", "(claimed ceiling 4.589896838948116: True)",
      "(claimed ceiling 34.908510589923184: True)", "(claimed ceiling 5.303681512391999: True)"], [r": False"],
     "Proposition 5.2 and Theorems 1.1, 1.2: exact period sums in ball arithmetic"),
    ("joins/prefactors", "quick", "r18_joins.py", [],
     ["(claimed 3.598933190332: True)", "(claimed 4.314314718127: True)", "for 2 <= q <= 200000: True",
      "(and not > 1/200000 = 5e-6: False)"], [],
     "Theorem 1.3: prefactor constants, both joins, and the pi^2 statement"),
    ("primes/mesh-samples", "long", "r17_mesh.py", [A17],
     ["131 sampled n in [400000, 21474835]: largest exact cost (with the factor 6) 34.940222 at n = 427089",
      "131 sampled n in [840000, 41297761]: largest exact cost (with the factor 2) 10.834113 at n = 894178"], [],
     "Proposition 6.1: exact clearing costs at 131 sampled indices each, independent sieve to 2^29"),
    ("bridge/zeta2", "quick", "cfbridge13.py", ["16777216", "zeta2"],
     ["2 <= q <= 2^64 for zeta2:", "certified slabs 31, minimum doubled size surplus 104, contiguous 2^64 -> 2^16777216"], [],
     "Proposition 6.2 for zeta(2): independent certificate (Arb enclosure, own half-GCD)"),
    ("bridge/zeta3", "quick", "cfbridge13.py", ["16777216", "zeta3"],
     ["2 <= q <= 2^64 for zeta3:", "certified slabs 31, minimum doubled size surplus 106, contiguous 2^64 -> 2^16777216"], [],
     "Proposition 6.2 for zeta(3): independent certificate (Arb enclosure, own half-GCD)"),
    # ------------------------------------------------------------------ limits of the method
    ("limits/census", "long", "r18_census.py", [],
     ["pairs: 10877", "(Round 17 guarantee): [(0, 10855), (1, 22)]", "[8147, 974, 502, 417, 534, 281] (claimed",
      "99 gaps: 0.119414881850 < 0.119430671 (claimed bound): True", "336 gaps: 0.272310582499 < 0.272341625: True"], [],
     "Theorem 7.1: census for n <= 280 with the p-adic evaluator; exact gap masses"),
]


def build(tmp):
    cxx = os.environ.get("CXX", "c++")
    for name in ("z2padic", "z3padic"):
        r = subprocess.run([cxx, "-O2", "-std=c++17", str(HERE / (name + ".cpp")), "-o", str(Path(tmp) / name)],
                           stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        if r.returncode:
            raise SystemExit("could not compile %s.cpp:\n%s" % (name, r.stdout))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--long", action="store_true", help="also run the longer programs")
    ap.add_argument("--list", action="store_true", help="list the programs and exit")
    ap.add_argument("--only", metavar="TEXT", help="run only the programs whose label contains TEXT")
    ap.add_argument("--logs", metavar="DIR", help="write the full output of every program to DIR")
    args = ap.parse_args()
    if args.list:
        for label, level, prog, a, exp, forb, what in RUNS:
            shown = " ".join(x.replace(str(ROOT) + os.sep, "") for x in a)
            print(f"{label:24s} [{level:5s}] audit/{prog} {shown}\n{'':24s} {what}")
        return
    selected = [r for r in RUNS if (args.long or r[1] == "quick") and (not args.only or args.only in r[0])]
    failed = []
    start = time.time()
    with TemporaryDirectory() as tmp:
        build(tmp)
        for label, level, prog, a, exp, forb, what in selected:
            t0 = time.time()
            r = subprocess.run([sys.executable, str(HERE / prog), *a], cwd=tmp, env=ENV,
                               stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
            out = r.stdout
            ok = r.returncode == 0 and all(s in out for s in exp) and not any(re.search(pat, out) for pat in forb)
            print(f"{'PASS' if ok else 'FAIL'}  {label:24s} {time.time() - t0:7.1f} s   {what}", flush=True)
            if args.logs:
                Path(args.logs).mkdir(parents=True, exist_ok=True)
                (Path(args.logs) / (label.replace("/", "_") + ".log")).write_text(out)
            if not ok:
                print(out[-4000:], flush=True)
                failed.append(label)
    if failed:
        raise SystemExit(f"FAILED: {failed}")
    print(f"All {len(selected)} audit programs passed ({'long' if args.long else 'quick'} set, {time.time() - start:.0f} s).")


if __name__ == "__main__":
    main()
