#!/usr/bin/env python3
"""Tables of the validation report from the digest files of the campaign.

  summarise.py <campaign dir> [--b-label LABEL] [--batch-dir DIR] > tables.md

<campaign dir>/jobs/<list>.tsv are the job lists, <campaign dir>/res/<list>/<tool>.*.tsv the
digests written by run_jobs.py (tool "stock" and the tool given by --b-label, default
cojo_fast). With --batch-dir, <DIR>/<list>.jobs.tsv of `cojo_fast batch --digest` is compared
with stock as well. Prints, as Markdown:

  1. per job list: jobs, how many stock finished, and the classes of compare.py
  2. the same per option set and per edge case, over all lists
  3. run time of stock and of the other tool over the jobs both finished
  4. the jobs that differ, with the files that differ
"""
import csv
import glob
import os
import sys
from collections import Counter, defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import compare  # noqa: E402

CLASSES = ["identical", "cma_undefined", "zero_variance", "different", "a_timeout", "b_timeout", "prep_failed", "a_missing", "b_missing"]


def main():
    a = sys.argv[1:]
    camp = a[0]
    b_label = a[a.index("--b-label") + 1] if "--b-label" in a else "cojo_fast"
    batch_dir = a[a.index("--batch-dir") + 1] if "--batch-dir" in a else None
    lists = sorted(os.path.basename(p)[:-4] for p in glob.glob(os.path.join(camp, "jobs", "*.tsv")))
    per_list = {}
    by_set = defaultdict(Counter)
    by_edge = defaultdict(Counter)
    diffs = []
    times = defaultdict(lambda: [0.0, 0.0, 0])
    batch_rows = {}
    for name in lists:
        res = os.path.join(camp, "res", name)
        if not os.path.isdir(res):
            continue
        ra = compare.load(res + ":stock")
        rb = compare.load(res + ":" + b_label)
        if not ra:
            continue
        with open(os.path.join(camp, "jobs", name + ".tsv"), newline="") as f:
            jobs = list(csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE))
        c = Counter()
        for job in jobs:
            jid = job["job_id"]
            cls, d = compare.classify(job, ra.get(jid), rb.get(jid))
            c[cls] += 1
            oset = jid.rsplit("|", 1)[-1]
            if oset.startswith("edge_"):
                by_edge[oset[5:]][cls] += 1
            else:
                by_set[oset][cls] += 1
            if cls == "different":
                diffs.append((name, jid, d))
            if cls in ("identical", "cma_undefined"):
                try:
                    t = times[name]
                    t[0] += float(ra[jid]["seconds"])
                    t[1] += float(rb[jid]["seconds"])
                    t[2] += 1
                except (ValueError, KeyError):
                    pass
        per_list[name] = (len(jobs), c)
        if batch_dir:
            bp = os.path.join(batch_dir, name + ".jobs.tsv")
            if os.path.exists(bp):
                rbatch = compare.load_batch(bp)
                cb = Counter()
                for job in jobs:
                    if job["job_id"] in rbatch:
                        cls, d = compare.classify(job, ra.get(job["job_id"]), rbatch[job["job_id"]])
                        cb[cls] += 1
                        if cls == "different":
                            diffs.append((name + " (batch)", job["job_id"], d))
                batch_rows[name] = cb

    def table(title, rows, first):
        print(f"\n### {title}\n")
        print("| " + first + " | jobs | " + " | ".join(CLASSES) + " |")
        print("|---|---:|" + "---:|" * len(CLASSES))
        tot = Counter()
        n_tot = 0
        for key, (n, c) in rows:
            print(f"| {key} | {n} | " + " | ".join(str(c[k]) for k in CLASSES) + " |")
            tot.update(c)
            n_tot += n
        print(f"| **all** | {n_tot} | " + " | ".join(str(tot[k]) for k in CLASSES) + " |")

    table(f"stock GCTA 1.95.4 against {b_label}, per job list", sorted(per_list.items()), "job list")
    if batch_rows:
        table("stock GCTA 1.95.4 against cojo_fast batch, per job list", sorted((k, (sum(v.values()), v)) for k, v in batch_rows.items()), "job list")
    table("per option set", sorted((k, (sum(v.values()), v)) for k, v in by_set.items()), "option set")
    table("per edge case", sorted((k, (sum(v.values()), v)) for k, v in by_edge.items()), "edge case")
    print("\n### run time over the jobs both programs finished\n")
    print("| job list | jobs | stock, CPU hours | " + b_label + ", CPU hours | ratio |")
    print("|---|---:|---:|---:|---:|")
    ta = tb = n = 0
    for name in sorted(times):
        x, y, k = times[name]
        print(f"| {name} | {k} | {x / 3600:.1f} | {y / 3600:.2f} | {x / max(y, 1e-9):.0f} |")
        ta += x
        tb += y
        n += k
    print(f"| **all** | {n} | {ta / 3600:.1f} | {tb / 3600:.2f} | {ta / max(tb, 1e-9):.0f} |")
    print(f"\n### jobs that differ ({len(diffs)})\n")
    for name, jid, d in diffs[:200]:
        print(f"* `{jid}` ({name}): {d}")


if __name__ == "__main__":
    main()
