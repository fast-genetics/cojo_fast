#!/usr/bin/env python3
"""Draw seeded samples of job lists, for a validation of a chosen size.

  sample_jobs.py <n> <out.tsv> <job list> [<job list> ...] [-- <n> <out.tsv> <job list> ...]

The lists written by make_jobs.py hold every region with every panel. This takes n jobs of
the given lists at random and writes them sorted by job id. Several samples, separated by
"--", are drawn one after the other from one random generator (seed 20261201), so the
command of validation/run_public.sh gives the two lists of docs/VALIDATION.md exactly.
"""
import random
import sys


def main():
    r = random.Random(20261201)
    groups, cur = [], []
    for x in sys.argv[1:]:
        if x == "--":
            groups.append(cur)
            cur = []
        else:
            cur.append(x)
    groups.append(cur)
    for g in groups:
        n, out, files = int(g[0]), g[1], g[2:]
        rows, head = [], ""
        for f in files:
            lines = open(f).read().rstrip("\n").split("\n")
            head = lines[0]
            rows += lines[1:]
        r.shuffle(rows)
        with open(out, "w") as o:
            o.write(head + "\n" + "\n".join(sorted(rows[:n])) + "\n")
        print(out, min(n, len(rows)), "of", len(rows))


if __name__ == "__main__":
    main()
