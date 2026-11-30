#!/usr/bin/env python3
"""Compare the certificate trees with the two audited archives and write PROVENANCE.tsv.

    python3 audit/make_provenance.py DIR17 DIR18

DIR17 and DIR18 are the extracted Round 17 and Round 18 verification archives (their SHA-256 values
are recorded in AUDIT.md).  Every file under certificates/round17 and certificates/round18 is compared
byte for byte with the file at the same relative path in the corresponding archive.  The output lists,
for each file, its SHA-256 and whether it is identical to the audited file or was edited for this
release; it also lists the archive files that were not carried over.  Standard library only.
"""
import hashlib
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main(dir17, dir18):
    lines = ["# path\tstatus\tsha256\tsha256 of the audited file (if different)"]
    counts = {}
    dropped = []
    for tree, src in (("round17", Path(dir17)), ("round18", Path(dir18))):
        base = ROOT / "certificates" / tree
        kept = set()
        for f in sorted(p for p in base.rglob("*") if p.is_file()):
            rel = f.relative_to(base)
            kept.add(rel.as_posix())
            g = src / rel
            if not g.is_file():
                status, other = "new", ""
            elif g.read_bytes() == f.read_bytes():
                status, other = "identical", ""
            else:
                status, other = "edited", sha(g)
            counts[(tree, status)] = counts.get((tree, status), 0) + 1
            lines.append(f"certificates/{tree}/{rel.as_posix()}\t{status}\t{sha(f)}\t{other}")
        for g in sorted(p for p in src.rglob("*") if p.is_file()):
            rel = g.relative_to(src).as_posix()
            if rel not in kept:
                dropped.append(f"{tree}/{rel}")
    lines.append("# archive files not carried over")
    lines += [f"# {d}" for d in dropped]
    (ROOT / "PROVENANCE.tsv").write_text("\n".join(lines) + "\n")
    for key in sorted(counts):
        print(key, counts[key])
    print("dropped:", len(dropped))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
