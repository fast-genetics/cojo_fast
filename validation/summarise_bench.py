#!/usr/bin/env python3
"""Tables of the speed benchmarks from the files written by benchmark.py.

  summarise_bench.py <bench result>.tsv [more files] > tables.md

Every file holds one row per job, tool and repeat: wall time, CPU time, peak memory, the
number of selected SNPs and the MD5 of the .jma.cojo. Jobs are named
bench|<kind>|<panel>|<locus or chromosome>[|<window>]. Per file this prints

  1. per panel and window size: number of jobs, median rows of the summary statistics that
     are in the panel, median wall time of each tool (the fastest repeat of each job counts),
     the ratio of the first tool whose name starts with "stock" to every other tool, and the
     median peak memory
  2. the total wall time per tool
  3. how many jobs gave the same .jma.cojo with every tool
"""
import csv
import statistics
import sys
from collections import defaultdict


def main():
    for path in sys.argv[1:]:
        best = defaultdict(dict)   # job -> tool -> (wall, rss)
        md5 = defaultdict(dict)
        matched = {}
        failed = defaultdict(int)
        with open(path, newline="") as f:
            for r in csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE):
                j, t = r["job_id"], r["tool"]
                if r["exit"] != "0":
                    failed[t] += 1
                    continue
                w = float(r["wall_s"])
                if t not in best[j] or w < best[j][t][0]:
                    best[j][t] = (w, float(r["max_rss_mb"]))
                md5[j].setdefault(t, set()).add(r["jma_md5"])
                matched[j] = int(r["ma_matched"])
        tools = sorted({t for j in best for t in best[j]}, key=lambda t: (not t.startswith("stock"), t))
        ref = tools[0]
        groups = defaultdict(list)
        for j in best:
            v = j.split("|")
            groups[(v[2], v[4] if len(v) > 4 else "chr" + v[3])].append(j)
        print(f"\n### {path.rsplit('/', 1)[-1]}\n")
        print("| panel | window | jobs | SNPs in panel (median) | " + " | ".join(f"{t}, s" for t in tools) + " | "
              + " | ".join(f"{ref} / {t}" for t in tools[1:]) + " | " + " | ".join(f"{t}, MB" for t in tools) + " |")
        print("|---|---|---:|---:|" + "---:|" * (3 * len(tools) - 1))

        def size_key(k):
            w = k[1]
            return (k[0], float(w[:-2]) if w.endswith("kb") else 1e9, w)

        for key in sorted(groups, key=size_key):
            js = [j for j in groups[key] if all(t in best[j] for t in tools)]
            if not js:
                continue
            med = {t: statistics.median(best[j][t][0] for j in js) for t in tools}
            rss = {t: statistics.median(best[j][t][1] for j in js) for t in tools}
            ratio = {t: statistics.median(best[j][ref][0] / best[j][t][0] for j in js) for t in tools[1:]}
            print(f"| {key[0]} | {key[1]} | {len(js)} | {statistics.median(matched[j] for j in js):.0f} | "
                  + " | ".join(f"{med[t]:.3g}" for t in tools) + " | "
                  + " | ".join(f"{ratio[t]:.0f}" if ratio[t] >= 10 else f"{ratio[t]:.1f}" for t in tools[1:]) + " | "
                  + " | ".join(f"{rss[t]:.0f}" for t in tools) + " |")
        js = [j for j in best if all(t in best[j] for t in tools)]
        tot = {t: sum(best[j][t][0] for j in js) for t in tools}
        print(f"\nTotal wall time over the {len(js)} jobs every tool finished: "
              + ", ".join(f"{t} {tot[t]:.0f} s" for t in tools)
              + ". Ratio " + ", ".join(f"{ref} / {t} = {tot[ref] / tot[t]:.0f}" for t in tools[1:]) + ".")
        same = sum(1 for j in js if len(set().union(*md5[j].values())) == 1)
        print(f"The .jma.cojo is the same file with every tool and repeat in {same} of {len(js)} jobs.")
        if failed:
            print("Runs that did not finish: " + ", ".join(f"{t} {n}" for t, n in sorted(failed.items())) + ".")


if __name__ == "__main__":
    main()
