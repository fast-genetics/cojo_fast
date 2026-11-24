#!/usr/bin/env python3
"""Two digest tables of `cojo_fast batch --digest` against each other: every column except
the run time must be equal for every job.   compare_batch.py <a.jobs.tsv> <b.jobs.tsv>"""
import csv
import sys

def load(p):
    return {r["job_id"]: r for r in csv.DictReader(open(p), delimiter="\t")}

a, b = load(sys.argv[1]), load(sys.argv[2])
skip = {"seconds", "read_seconds", "host"}
cols = [c for c in next(iter(a.values())) if c not in skip]
diff = [j for j in a if j in b and any(a[j][c] != b[j][c] for c in cols)]
print(f"{len(a)} jobs in a, {len(b)} in b, {len(set(a) & set(b))} in both, {len(diff)} differ; compared columns: {' '.join(cols)}")
for j in diff[:5]:
    print("  ", j, [(c, a[j][c], b[j][c]) for c in cols if a[j][c] != b[j][c]])
