#!/usr/bin/env python3
"""Run the bundled test cases with any cojo_fast command and compare with the stored results
of stock GCTA 1.95.4 (tests/expected/manifest.tsv), with --gcta-compat. The same check as `cargo test`, for a
binary that was built elsewhere: a container image, another machine, another C library.

  python3 tests/check_binary.py bin/cojo_fast
  python3 tests/check_binary.py apptainer run --bind "$PWD" cojo_fast.sif

Exit status 0 if every case agrees.
"""
import hashlib
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
EXPECTED_CASES = 145  # Update with tests/golden.rs when adding cases.
EXTS = ["jma.cojo", "ldr.cojo", "cma.cojo", "given.cojo", "badsnps", "freq.badsnps"]


def md5(b):
    return hashlib.md5(b).hexdigest()


def main():
    cmd = sys.argv[1:]
    if not cmd:
        sys.exit(__doc__)
    if os.path.exists(cmd[0]):
        cmd[0] = os.path.abspath(cmd[0])
    with open(os.path.join(HERE, "expected", "manifest.tsv")) as manifest:
        rows = [l.rstrip("\n").split("\t") for l in manifest][1:]
    names = {row[0] for row in rows}
    if len(rows) != EXPECTED_CASES or len(names) != EXPECTED_CASES or "" in names:
        sys.exit(f"manifest.tsv must contain {EXPECTED_CASES} distinct named cases")
    out = tempfile.mkdtemp(prefix="cojo_fast_check_", dir=os.environ.get("TMPDIR"))
    bad = 0
    for case, panel, ma, opts, code, message, *rest in rows:
        want, head, defined = rest[:6], rest[6], rest[7] == "1"
        prefix = os.path.join(out, case)
        p = subprocess.run(cmd + ["--bfile", panel, "--cojo-file", ma + ".ma", "--out", prefix] + opts.split() + ["--gcta-compat"], cwd=DATA, capture_output=True)
        text = (p.stdout + b"\n" + p.stderr).decode(errors="replace")
        msg = next((l for l in text.splitlines() if l.startswith("Error")), "-")
        diff = []
        if p.returncode != int(code):
            diff.append(f"exit status {p.returncode} (GCTA: {code})")
        if msg != message:
            diff.append("message: " + msg)
        for k, e in enumerate(EXTS):
            path = prefix + "." + e
            d = open(path, "rb").read() if os.path.exists(path) else None
            if e == "cma.cojo" and not defined:
                h = md5(b"\n".join(b"\t".join(l.split(b"\t")[:10]) for l in d.split(b"\n"))) if d is not None else "-"
                if h != head:
                    diff.append("first ten columns of ." + e)
            elif (md5(d) if d is not None else "-") != want[k]:
                diff.append("." + e)
        if diff:
            bad += 1
            print(f"DIFFERENT {case} [{opts}]: {', '.join(diff)}")
    print(f"{len(rows)} cases, {len(rows) - bad} agree with stock GCTA 1.95.4, {bad} differ (outputs in {out})")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
