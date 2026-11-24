#!/usr/bin/env python3
"""Which allele does the frequency of each source of summary statistics refer to?

COJO needs the frequency of the effect allele. If a source gave the frequency of the other
allele (or a minor allele frequency), nothing would stop the run: SNPs away from a
frequency of 0.5 would be dropped by the frequency check and the rest would be analysed
with wrong variance terms. This check compares the frequency a source gives for the effect
allele (as the validation feeds it to COJO) with the frequency of the same allele in the
reference panel, which COJO prints next to it.

  1. make the jobs:   check_freq_allele.py jobs <panel dir> <campaign job list> ... > freq.in.tsv
       one window per source (GWAS id or GTEx tissue) and panel taken from the job lists,
       run with --cojo-top-SNPs 1 --diff-freq 1 so that no SNP is dropped for its frequency
  2. run them:        cojo_fast batch --jobs freq.in.tsv --out freq --cma
  3. summarise:       check_freq_allele.py summary freq.cma.tsv.gz

The summary has, per source and panel: the number of SNPs, the correlation between the two
frequencies, and the share of SNPs (with a panel frequency below 0.3 or above 0.7, where
the two readings differ) whose frequency is within 0.2 of the panel's when read as the
frequency of the effect allele, and when read as that of the other allele. A source is
right if the first share is near 1 and the second near 0.
"""
import csv
import gzip
import math
import os
import sys
from collections import defaultdict

FORMAT = {"gwas": "gwas-ssf", "gtex": "eqtl-catalogue"}


def cmd_jobs(lists, panels, per_source=3):
    print("job_id\tbfile\tchr\tstart\tend\tsumstats\tformat\tphenotype\toptions")
    for path in lists:
        seen = defaultdict(int)
        with open(path, newline="") as f:
            for j in csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE):
                p = j["job_id"].split("|")
                source = p[1]  # GWAS accession or GTEx tissue
                if p[-1] != "slct_p" or j["edge"] or seen[source] >= per_source:
                    continue
                seen[source] += 1
                jid = f"freq|{p[0]}|{source}|{j['panel']}|{seen[source]}"
                print("\t".join([jid, os.path.join(panels, f"{j['panel']}_chr{j['chr']}"), j["chr"], j["start"], j["end"], j["table"],
                                 FORMAT[j["fmt"]], j["gene"], "--cojo-top-SNPs 1 --diff-freq 1"]))


def cmd_summary(path):
    acc = defaultdict(lambda: [0, 0.0, 0.0, 0.0, 0.0, 0.0, 0, 0, 0])
    with gzip.open(path, "rt") as f:
        head = f.readline().rstrip("\n").split("\t")
        c_f, c_g = head.index("freq"), head.index("freq_geno")
        for line in f:
            v = line.rstrip("\n").split("\t")
            p = v[0].split("|")
            key = (p[1], p[2], p[3])
            try:
                x, y = float(v[c_f]), float(v[c_g])
            except ValueError:
                continue
            a = acc[key]
            a[0] += 1
            a[1] += x
            a[2] += y
            a[3] += x * x
            a[4] += y * y
            a[5] += x * y
            if y < 0.3 or y > 0.7:
                a[6] += 1
                a[7] += abs(x - y) < 0.2
                a[8] += abs((1 - x) - y) < 0.2
    print("kind\tsource\tpanel\tsnps\tcorrelation\tsnps_informative\tshare_fits_effect_allele\tshare_fits_other_allele")
    for key in sorted(acc):
        n, sx, sy, sxx, syy, sxy, m, fit, fit_other = acc[key]
        den = math.sqrt(max(n * sxx - sx * sx, 0) * max(n * syy - sy * sy, 0))
        r = (n * sxy - sx * sy) / den if den > 0 else float("nan")
        print("\t".join(list(key) + [str(n), f"{r:.4f}", str(m), f"{fit / max(m, 1):.4f}", f"{fit_other / max(m, 1):.4f}"]))


if __name__ == "__main__":
    a = sys.argv[1:]
    if a and a[0] == "jobs":
        cmd_jobs(a[2:], a[1])
    elif a and a[0] == "summary":
        cmd_summary(a[1])
    else:
        sys.exit(__doc__)
