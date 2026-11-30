#!/usr/bin/env python3
"""Generate the two tables of the appendix from the certificate data.

    python3 tex/make_tables.py

writes tex/carry_table.tex (the carry h of Theorem A, from
certificates/round18/core/r17_z2_carry.tsv) and tex/cells_table.tex (the
weights v0, v1 of Theorem B, from certificates/round17/r17/z3winner/native/
cells.tsv, merged into runs of constant (v0, v1)).  Standard library only.
"""
from fractions import Fraction as Fr
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CARRY = ROOT / "certificates/round18/core/r17_z2_carry.tsv"
CELLS = ROOT / "certificates/round17/r17/z3winner/native/cells.tsv"
OUT = Path(__file__).resolve().parent


def tex(x):
    x = Fr(x)
    if x.denominator == 1:
        return str(x.numerator)
    return r"\frac{%d}{%d}" % (x.numerator, x.denominator)


def columns(items, ncol):
    """Split items into ncol columns, filled top to bottom."""
    nrow = -(-len(items) // ncol)
    return [[items[c * nrow + r] if c * nrow + r < len(items) else None
             for c in range(ncol)] for r in range(nrow)]


def carry_table():
    rows = [line.split() for line in CARRY.read_text().split("\n") if line.strip()]
    rows = [(Fr(a), Fr(b), int(h)) for a, b, h in rows]
    assert rows[0][0] == 0 and rows[-1][1] == 1
    assert all(rows[i][1] == rows[i + 1][0] for i in range(len(rows) - 1))
    assert all(rows[i][2] != rows[i + 1][2] for i in range(len(rows) - 1))
    ncol = 5
    out = [r"\begin{table}[ht]\centering\small",
           r"\begin{tabular}{@{}" + "ll@{\\qquad}" * (ncol - 1) + "ll@{}}",
           r"\toprule",
           " & ".join([r"interval & $h$"] * ncol) + r"\\",
           r"\midrule"]
    for line in columns(rows, ncol):
        cells = []
        for item in line:
            if item is None:
                cells.append(" & ")
            else:
                a, b, h = item
                cells.append(r"$(%s,%s)$ & %d" % (tex(a), tex(b), h))
        out.append(" & ".join(cells) + r"\\[1pt]")
    out += [r"\bottomrule", r"\end{tabular}",
            r"\caption{The carry $h(f)$ on $(0,1)$: %d intervals, from "
            r"\texttt{round18/core/r17\_z2\_carry.tsv}.}\label{tab:carry}" % len(rows),
            r"\end{table}"]
    (OUT / "carry_table.tex").write_text("\n".join(out) + "\n")
    return len(rows)


def cells_table():
    rows = [line.split() for line in CELLS.read_text().split("\n") if line.strip()]
    assert len(rows) == 490
    cells = []
    for l, r, v0, v1, q, b, f, t in rows:
        v0, v1, q, b, f, t = map(int, (v0, v1, q, b, f, t))
        assert v0 == max(q, b + f) and v1 == b + t
        cells.append((Fr(l), Fr(r), v0, v1))
    assert cells[0][0] == 0 and cells[-1][1] == 1
    assert all(cells[i][1] == cells[i + 1][0] for i in range(489))
    runs = []
    for l, r, v0, v1 in cells:
        if runs and runs[-1][2:] == (v0, v1):
            runs[-1] = (runs[-1][0], r, v0, v1)
        else:
            runs.append((l, r, v0, v1))
    ncol = 4
    out = [r"\begin{table}[p]\centering\footnotesize",
           r"\begin{tabular}{@{}" + "lcc@{\\qquad}" * (ncol - 1) + "lcc@{}}",
           r"\toprule",
           " & ".join([r"interval & $v_0$ & $v_1$"] * ncol) + r"\\",
           r"\midrule"]
    for line in columns(runs, ncol):
        cs = []
        for item in line:
            if item is None:
                cs.append(" & & ")
            else:
                l, r, v0, v1 = item
                cs.append(r"$(%s,%s)$ & %d & %d" % (tex(l), tex(r), v0, v1))
        out.append(" & ".join(cs) + r"\\[1.5pt]")
    out += [r"\bottomrule", r"\end{tabular}",
            r"\caption{The weights of Theorem~B: $v_0$ for $n<p$ and $v_1$ for $n>p$, as functions of "
            r"$\fr{n/p}$. The $490$ cells of \texttt{cells.tsv} are merged into %d runs on which "
            r"$(v_0,v_1)$ is constant; the endpoints are Farey fractions of order $40$.}"
            r"\label{tab:cells}" % len(runs),
            r"\end{table}"]
    (OUT / "cells_table.tex").write_text("\n".join(out) + "\n")
    return len(runs)


if __name__ == "__main__":
    print("carry intervals:", carry_table())
    print("cell runs:", cells_table())
