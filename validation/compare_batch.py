#!/usr/bin/env python3
"""Two digest tables of `cojo_fast batch --digest` against each other: every column except
the run time must be equal for every job.   compare_batch.py <a.jobs.tsv> <b.jobs.tsv>"""
import sys

from compare import read_rows

a, b = (read_rows([path]) for path in sys.argv[1:3])
if not a or not b:
    sys.exit("empty batch results")
skip = {"seconds", "read_seconds", "host"}
cols = sorted((next(iter(a.values())).keys() | next(iter(b.values())).keys()) - skip)
diff = []
for jid in sorted(a.keys() | b.keys()):
    if jid not in a or jid not in b:
        diff.append((jid, "missing from a" if jid not in a else "missing from b"))
        continue
    fields = [(c, a[jid].get(c), b[jid].get(c)) for c in cols if a[jid].get(c) != b[jid].get(c)]
    if fields:
        diff.append((jid, fields))
print(f"{len(a)} jobs in a, {len(b)} in b, {len(a.keys() & b.keys())} in both, {len(diff)} differ; compared columns: {' '.join(cols)}")
for jid, changes in diff[:5]:
    print("  ", jid, changes)
sys.exit(int(bool(diff)))
