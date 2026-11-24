#!/usr/bin/env python3
"""Turn a job list of the validation campaign into a job list for `cojo_fast batch`.

  jobs_to_batch.py <JOBS.tsv> <panel dir> <out.tsv> [--chunk K --nchunks N]

Jobs whose options need a file derived from the input (lists of lead SNPs and the like) and
jobs with an edge case are left out: they are run one by one through run_jobs.py, which builds
those files. The rest (the plain selections, thresholds, windows, filters, sample lists) is
what the batch mode reads straight from the tabix-indexed tables.
"""
import csv
import os
import sys

FORMAT = {"gwas": "gwas-ssf", "gtex": "eqtl-catalogue"}


def main():
    a = sys.argv[1:]
    jobs, panels, out = a[0], a[1], a[2]
    chunk, nchunks = 0, 1
    if "--chunk" in a:
        chunk = int(a[a.index("--chunk") + 1])
        nchunks = int(a[a.index("--nchunks") + 1])
    n_in = n_out = 0
    with open(jobs, newline="") as f, open(out, "w") as o:
        o.write("job_id\tbfile\tchr\tstart\tend\tsumstats\tformat\tphenotype\toptions\n")
        for i, j in enumerate(csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE)):
            n_in += 1
            if i % nchunks != chunk or j["edge"]:
                continue
            opts = j["opts"]
            panel = j["panel"]
            opts = opts.replace("{KEEP}", os.path.join(panels, panel + ".keep.txt")).replace("{REMOVE}", os.path.join(panels, panel + ".remove.txt"))
            opts = opts.replace("{MID}", str((int(j["start"]) + int(j["end"])) // 2))
            if "{" in opts:
                continue
            bfile = os.path.join(panels, f"{panel}_chr{j['chr']}")
            o.write("\t".join([j["job_id"], bfile, j["chr"], j["start"], j["end"], j["table"], FORMAT[j["fmt"]], j["gene"], opts]) + "\n")
            n_out += 1
    print(f"{n_out} of {n_in} jobs written to {out}")


if __name__ == "__main__":
    main()
