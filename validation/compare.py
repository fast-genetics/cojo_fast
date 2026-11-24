#!/usr/bin/env python3
"""Compare the digests of two tools over a job list.

  compare.py --jobs JOBS.tsv --a DIR:LABEL --b DIR:LABEL [--b-batch PREFIX.jobs.tsv]
             [--out PREFIX] [--show N]

DIR:LABEL names the result files DIR/LABEL.*.tsv written by run_jobs.py. With --b-batch the
second set is the PREFIX.jobs.tsv of `cojo_fast batch --digest` instead.

Every job falls into one class:
  identical          same status and message, every output file has the same MD5
  cma_undefined      the run selects with --cojo-top-SNPs or --cojo-p above 1e-3: GCTA's
                     .cma.cojo holds memory garbage in its last three columns there; every
                     other file and the first ten columns of the .cma.cojo are identical
  zero_variance      the first SNP of the model has one genotype in the whole panel: GCTA
                     reads memory that was never written (docs/GCTA_NOTES.md); cojo_fast stops
  different          anything else; listed with the files that differ
  a_missing / b_missing / a_timeout / b_timeout / prep_failed    not comparable

Writes PREFIX.classes.tsv (job, class, differing files) and prints the counts, overall and
per option set.
"""
import argparse
import csv
import glob
import os
import sys
from collections import Counter, defaultdict

FILES = ["jma_cojo", "ldr_cojo", "cma_cojo", "given_cojo", "badsnps", "freq_badsnps"]


def load(spec):
    d, label = spec.rsplit(":", 1)
    out = {}
    for path in sorted(glob.glob(os.path.join(d, label + ".[0-9]*.tsv"))):
        with open(path, newline="") as f:
            for r in csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE):
                out[r["job_id"]] = r
    return out


def load_batch(path):
    out = {}
    with open(path, newline="") as f:
        for r in csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE):
            r["exit"] = "0" if r["status"] == "ok" else "1"
            out[r["job_id"]] = r
    return out


def stock_cma_undefined(opts):
    """GCTA overwrites its conditional results before printing them in these modes."""
    t = opts.split()
    if "--cojo-top-SNPs" in t:
        return True
    if "--cojo-p" in t and ("--cojo-slct" in t or "--cojo-stepwise" in t or "--cojo-forward" in t):
        try:
            return float(t[t.index("--cojo-p") + 1]) > 1e-3
        except (ValueError, IndexError):
            return False
    return False


def classify(job, a, b):
    if a is None:
        return "a_missing", ""
    if b is None:
        return "b_missing", ""
    if a["status"] == "prep_failed" or b["status"] == "prep_failed":
        return "prep_failed", ""
    if a["status"] == "timeout":
        return "a_timeout", ""
    if b["status"] == "timeout":
        return "b_timeout", ""
    if "has no variance in the reference panel" in b.get("message", ""):
        return "zero_variance", ""
    diff = []
    if a["status"] != b["status"]:
        diff.append("status")
    if a.get("message", "-") != b.get("message", "-"):
        diff.append("message")
    if a.get("ma_md5", "-") != b.get("ma_md5", "-") and "-" not in (a.get("ma_md5", "-"), b.get("ma_md5", "-")):
        diff.append("input")
    for f in FILES:
        if a[f + "_md5"] != b[f + "_md5"]:
            diff.append(f)
    if not diff:
        return "identical", ""
    if diff == ["cma_cojo"] and stock_cma_undefined(job["opts"]) and a["cma_head_md5"] == b["cma_head_md5"]:
        return "cma_undefined", ""
    return "different", ",".join(diff)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", required=True)
    ap.add_argument("--a", required=True)
    ap.add_argument("--b")
    ap.add_argument("--b-batch")
    ap.add_argument("--out")
    ap.add_argument("--show", type=int, default=20)
    a = ap.parse_args()
    ra = load(a.a)
    rb = load_batch(a.b_batch) if a.b_batch else load(a.b)
    with open(a.jobs, newline="") as f:
        jobs = list(csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE))
    classes = Counter()
    by_set = defaultdict(Counter)
    rows = []
    sec_a = sec_b = 0.0
    n_time = 0
    for job in jobs:
        jid = job["job_id"]
        if a.b_batch and jid not in rb:
            continue  # the batch run covers a part of the list
        c, d = classify(job, ra.get(jid), rb.get(jid))
        classes[c] += 1
        name = jid.rsplit("|", 1)[-1]
        by_set[name][c] += 1
        rows.append((jid, c, d))
        if c in ("identical", "cma_undefined"):
            try:
                sec_a += float(ra[jid]["seconds"])
                sec_b += float(rb[jid]["seconds"])
                n_time += 1
            except (ValueError, KeyError):
                pass
    total = sum(classes.values())
    print(f"{total} jobs compared")
    for c, n in classes.most_common():
        print(f"  {c:16s} {n:8d}  {100 * n / max(total, 1):6.2f} %")
    if n_time:
        print(f"run time over the {n_time} comparable jobs: a {sec_a:.0f} s, b {sec_b:.0f} s, ratio {sec_a / max(sec_b, 1e-9):.1f}")
    bad = [r for r in rows if r[1] == "different"]
    for r in bad[: a.show]:
        print("  DIFFERENT", r[0], r[2])
    if a.out:
        with open(a.out + ".classes.tsv", "w") as f:
            f.write("job_id\tclass\tdiffering\n")
            for r in rows:
                f.write("\t".join(r) + "\n")
        with open(a.out + ".by_option_set.tsv", "w") as f:
            names = sorted(classes)
            f.write("option_set\t" + "\t".join(names) + "\n")
            for s in sorted(by_set):
                f.write(s + "\t" + "\t".join(str(by_set[s][c]) for c in names) + "\n")
    return 0 if not bad else 1


if __name__ == "__main__":
    sys.exit(main())
