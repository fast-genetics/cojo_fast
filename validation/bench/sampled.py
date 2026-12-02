#!/usr/bin/env python3
"""Run one command through /usr/bin/time and sample it while it runs, as benchmark.py --usage does.

  sampled.py USAGE.tsv LABEL INTERVAL COMMAND [ARGUMENTS ...]

Appends to USAGE.tsv one row per sample (seconds since the start, CPU seconds so far, memory
in use in MB, threads) and a last row with the totals, and prints "wall user sys max_rss_kb"
separated by tabs. The command's own output goes to LABEL.log beside USAGE.tsv."""
import os
import subprocess
import sys
import time

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import benchmark  # noqa: E402

usage, label, interval, cmd = sys.argv[1], sys.argv[2], float(sys.argv[3]), sys.argv[4:]
if not os.path.exists(usage):
    with open(usage, "w") as f:
        f.write("job_id\ttool\trepeat\tsample\tseconds\tcpu_s\trss_mb\tthreads\n")
tfile = usage + ".time"
rows, t0 = [], time.time()
with open(os.path.join(os.path.dirname(usage), label + ".log"), "w") as log:
    p = subprocess.Popen(["/usr/bin/time", "-f", "%e\t%U\t%S\t%M", "-o", tfile] + cmd, stdout=log, stderr=subprocess.STDOUT)
    while True:
        try:
            p.wait(timeout=interval)
            break
        except subprocess.TimeoutExpired:
            s = benchmark.sample(p.pid)
            if s:
                rows.append((f"{time.time() - t0:.2f}",) + s)
wall = time.time() - t0
v = open(tfile).read().split("\n")[-2].split("\t")
with open(usage, "a") as f:
    for i, r in enumerate(rows):
        f.write("\t".join((label, "cojo_fast_batch", "0", str(i)) + r) + "\n")
    f.write("\t".join((label, "cojo_fast_batch", "0", "end", f"{wall:.2f}", f"{float(v[1]) + float(v[2]):.2f}", f"{int(v[3]) / 1024:.0f}", "-")) + "\n")
print("\t".join(v))
sys.exit(p.returncode)
