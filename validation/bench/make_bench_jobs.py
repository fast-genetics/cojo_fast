#!/usr/bin/env python3
"""Job lists of the benchmarks (docs/BENCHMARKS.md), in the format of run_jobs.py and benchmark.py.
  make_bench_jobs.py <prepared GWAS dir> <gwas job list of make_jobs.py, kg38_eur> <out dir>
Writes <out dir>/bench_<part>.tsv:
  window    three GWAS loci in windows of 0.2 to 10 Mb (variants per run)
  signals   one locus with --cojo-top-SNPs 1 to 400 (number of selected SNPs)
  panel     one 1 Mb locus on chromosome 22 with panels of 633 to 12,808 people
            (the two larger ones are copies of the 3,202; the caller builds them, column bfile)
  hard      the known hard cases by name: the MHC, APOE, LPA, on both panels
  chrom     whole chromosomes with --cojo-slct
  regions   300 loci of the four GWAS, plain selection (also run as one batch)
Job names: bench|<part>|<panel>|<what>|<size>."""
import csv
import os
import random
import sys

HEADER = "job_id\tpanel\tchr\tstart\tend\ttable\tfmt\tgene\topts\tedge\tbfile"
LDL, CAD, TG = "GCST90239658", "GCST90132314", "GCST90239664"


def main():
    gdir, gwas_jobs, out = sys.argv[1:4]
    os.makedirs(out, exist_ok=True)
    t = lambda g: os.path.join(gdir, g + ".tsv.gz")

    def job(part, panel, what, size, gwas, c, s, e, opts, bfile=""):
        return "\t".join(str(x) for x in (f"bench|{part}|{panel}|{what}|{size}", panel, c, max(1, s), e, t(gwas), "gwas", "", opts, "", bfile))

    def write(part, lines):
        with open(os.path.join(out, f"bench_{part}.tsv"), "w") as f:
            f.write(HEADER + "\n" + "\n".join(lines) + "\n")
        print(part, len(lines), "jobs")

    loci = [("ldl_sort1", LDL, 1, 109274968), ("ldl_ldlr", LDL, 19, 11100000), ("cad_9p21", CAD, 9, 22100000)]
    write("window", [job("window", "kg38_eur", name, f"{w}kb", g, c, pos - w * 500, pos + w * 500, "--cojo-slct")
                     for name, g, c, pos in loci for w in (200, 500, 1000, 2000, 4000, 10000)])
    write("signals", [job("signals", "kg38_eur", "ldl_sort1_2mb", f"top{n}", LDL, 1, 108274968, 110274968, f"--cojo-top-SNPs {n}")
                      for n in (1, 2, 5, 10, 20, 50, 100, 200, 400)])
    c22 = ("ldl_chr22", LDL, 22, int(os.environ.get("CHR22_LEAD", "0")))
    if c22[3]:
        lines = []
        for panel, bfile, size in (("kg38_eur", "", 633), ("kg38_all", "", 3202), ("kg38_all", os.environ.get("COPIES2", ""), 6404), ("kg38_all", os.environ.get("COPIES4", ""), 12808)):
            if size > 3202 and not bfile:
                continue
            lines.append(job("panel", panel, c22[0], size, LDL, 22, c22[3] - 500000, c22[3] + 500000, "--cojo-slct", bfile))
        write("panel", lines)
    hard = [("mhc_ldl", LDL, 6, 25000000, 34000000), ("mhc_cad", CAD, 6, 25000000, 34000000), ("mhc_tg", TG, 6, 25000000, 34000000),
            ("apoe_ldl", LDL, 19, 43908684, 45908684), ("lpa_cad", CAD, 6, 159589086, 161589086), ("apoa5_tg", TG, 11, 115791599, 117791599)]
    write("hard", [job("hard", panel, name, f"{(e - s) // 1000000}mb", g, c, s, e, "--cojo-slct") for panel in ("kg38_eur", "kg38_all") for name, g, c, s, e in hard])
    write("chrom", [job("chrom", "kg38_eur", f"{name}_chr{c}", "whole", g, c, 1, 250000000, "--cojo-slct")
                    for name, g, c in (("ldl", LDL, 22), ("cad", CAD, 22), ("ldl", LDL, 19), ("ldl", LDL, 6))])
    # 300 loci of the validation's GWAS list, one plain selection each
    seen, regions = set(), []
    for r in csv.DictReader(open(gwas_jobs), delimiter="\t"):
        key = (r["table"], r["chr"], r["start"], r["end"])
        if "|locus|" in r["job_id"] and key not in seen:
            seen.add(key)
            regions.append(r)
    random.Random(20261201).shuffle(regions)
    write("regions", ["\t".join((f"bench|regions|kg38_eur|{os.path.basename(r['table'])[:12]}:{r['chr']}:{r['start']}-{r['end']}|{k + 1}", "kg38_eur", r["chr"], r["start"], r["end"],
                                 r["table"], "gwas", "", "--cojo-slct", "", "")) for k, r in enumerate(regions[:300])])


if __name__ == "__main__":
    main()
