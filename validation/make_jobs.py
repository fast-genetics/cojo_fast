#!/usr/bin/env python3
"""Write the job lists of the validation campaign.

  make_jobs.py gtex  <eQTL Catalogue dir> <genes per tissue> <out prefix> [seed]
  make_jobs.py gwas  <prepared GWAS dir> <out prefix> [seed]
  make_jobs.py chrom <prepared GWAS dir> <out prefix>
  make_jobs.py samples <panel dir> <panel name>

gtex:  for each of the 49 GTEx tissues, genes for which the eQTL Catalogue reports a credible
       set, on chromosomes 1-22, at the published cis window (TSS +- 1 Mb) or a narrower
       window around the lead variant. Writes <out>.<panel>.tsv for the panels kg38_eur,
       kg38_all and interval (fewer genes for the larger panels).
gwas:  one window per genome-wide significant locus of each prepared GWAS (|z| > 5.4513,
       leads at least 500 kb apart, chosen on |z| because p-values below 1e-308 are stored
       as 0), plus windows without a significant variant.
chrom: whole-chromosome runs, every GWAS x chromosome.
samples: the sample lists used by --keep (every second sample) and --remove (every tenth).

Every job gets option sets drawn from OPTION_SETS; a fraction gets an edge case of
run_jobs.EDGES. The draw is seeded, so the lists can be rebuilt exactly.
"""
import glob
import gzip
import os
import random
import sys

PANELS = ["kg38_eur", "kg38_all", "interval"]
HEADER = "job_id\tpanel\tchr\tstart\tend\ttable\tfmt\tgene\topts\tedge"

# name -> options. {P} is replaced by the p-value threshold of the job class.
OPTION_SETS = {
    "slct": "--cojo-slct",
    "slct_p": "--cojo-slct --cojo-p {P}",
    "slct_p1e6": "--cojo-slct --cojo-p 1e-6",
    "slct_p1e4": "--cojo-slct --cojo-p 1e-4",
    "slct_p1e3": "--cojo-slct --cojo-p 1e-3",
    "slct_p5e3": "--cojo-slct --cojo-p 5e-3",
    "slct_p05": "--cojo-slct --cojo-p 0.05",
    "wind100": "--cojo-slct --cojo-p {P} --cojo-wind 100",
    "wind250": "--cojo-slct --cojo-p {P} --cojo-wind 250",
    "wind500": "--cojo-slct --cojo-p {P} --cojo-wind 500",
    "wind1000": "--cojo-slct --cojo-p {P} --cojo-wind 1000",
    "wind20000": "--cojo-slct --cojo-p {P} --cojo-wind 20000",
    "coll01": "--cojo-slct --cojo-p {P} --cojo-collinear 0.1",
    "coll05": "--cojo-slct --cojo-p {P} --cojo-collinear 0.5",
    "coll08": "--cojo-slct --cojo-p {P} --cojo-collinear 0.8",
    "coll095": "--cojo-slct --cojo-p {P} --cojo-collinear 0.95",
    "coll099": "--cojo-slct --cojo-p {P} --cojo-collinear 0.99",
    "dfreq002": "--cojo-slct --cojo-p {P} --diff-freq 0.02",
    "dfreq005": "--cojo-slct --cojo-p {P} --diff-freq 0.05",
    "dfreq01": "--cojo-slct --cojo-p {P} --diff-freq 0.1",
    "dfreq05": "--cojo-slct --cojo-p {P} --diff-freq 0.5",
    "dfreq1": "--cojo-slct --cojo-p {P} --diff-freq 1",
    "gc": "--cojo-slct --cojo-p {P} --cojo-gc",
    "gc105": "--cojo-slct --cojo-p {P} --cojo-gc 1.05",
    "gc15": "--cojo-slct --cojo-p {P} --cojo-gc 1.5",
    "maf001": "--cojo-slct --cojo-p {P} --maf 0.01",
    "maf005": "--cojo-slct --cojo-p {P} --maf 0.05",
    "maf02": "--cojo-slct --cojo-p {P} --maf 0.2",
    "maxmaf03": "--cojo-slct --cojo-p {P} --max-maf 0.3",
    "keep": "--cojo-slct --cojo-p {P} --keep {KEEP}",
    "remove": "--cojo-slct --cojo-p {P} --remove {REMOVE}",
    "keep_maf": "--cojo-slct --cojo-p {P} --keep {KEEP} --maf 0.02",
    "extract": "--cojo-slct --cojo-p {P} --extract {EVERY2}",
    "exclude": "--cojo-slct --cojo-p {P} --exclude {COND1}",
    "exclude_snp": "--cojo-slct --cojo-p {P} --exclude-snp {LEAD}",
    "extract_region_snp": "--cojo-slct --cojo-p {P} --extract-region-snp {LEAD} 200",
    "exclude_region_snp": "--cojo-slct --cojo-p {P} --exclude-region-snp {LEAD} 50",
    "extract_region_bp": "--cojo-slct --cojo-p {P} --extract-region-bp {CHR} {MID} 300",
    "exclude_region_bp": "--cojo-slct --cojo-p {P} --exclude-region-bp {CHR} {MID} 100",
    "chr": "--cojo-slct --cojo-p {P} --chr {CHR}",
    "autosome": "--cojo-slct --cojo-p {P} --autosome",
    "top1": "--cojo-top-SNPs 1",
    "top2": "--cojo-top-SNPs 2",
    "top5": "--cojo-top-SNPs 5",
    "top10": "--cojo-top-SNPs 10",
    "forward": "--cojo-forward --cojo-p {P}",
    "stepwise": "--cojo-stepwise --cojo-p {P}",
    "actual_geno": "--cojo-slct --cojo-p {P} --cojo-actual-geno",
    "restrict_pc": "--cojo-slct --cojo-p {P} --restrict-output-pC 1e-3",
    "joint_top20": "--cojo-joint --extract {TOP20}",
    "joint_top20_wind": "--cojo-joint --extract {TOP20} --cojo-wind 200",
    "joint_top20_gc": "--cojo-joint --extract {TOP20} --cojo-gc",
    "joint_any10": "--cojo-joint --extract {TOPANY10}",
    "cond1": "--cojo-cond {COND1}",
    "cond2": "--cojo-cond {COND2}",
    "cond3": "--cojo-cond {COND3}",
    "cond_ld": "--cojo-cond {CONDLD}",
    "cond1_wind": "--cojo-cond {COND1} --cojo-wind 300",
    "cond2_gc": "--cojo-cond {COND2} --cojo-gc",
    "cond2_coll": "--cojo-cond {COND2} --cojo-collinear 0.5",
    "cond1_restrict": "--cojo-cond {COND1} --restrict-output-pC 1e-2",
    "threads4": "--cojo-slct --cojo-p {P} --thread-num 4",
    "combo1": "--cojo-slct --cojo-p {P} --cojo-wind 500 --cojo-collinear 0.5 --cojo-gc",
    "combo2": "--cojo-slct --cojo-p {P} --maf 0.01 --keep {KEEP} --diff-freq 0.1",
    "combo3": "--cojo-slct --cojo-p 1e-4 --cojo-collinear 0.95 --cojo-wind 2000 --maf 0.05",
    "combo4": "--cojo-top-SNPs 3 --cojo-wind 500 --cojo-gc 1.1 --extract {EVERY2}",
    "combo5": "--cojo-cond {COND2} --maf 0.01 --diff-freq 0.1 --keep {KEEP}",
}
EXTRA = [k for k in OPTION_SETS if k not in ("slct", "slct_p")]
EDGE_NAMES = [
    "dup_rows", "dup_lead_first", "allele_bad", "allele_swap", "lower", "na_mix", "se_zero", "se_zero_point",
    "freq_edge", "n_small", "n_vary", "tiny1", "tiny2", "tiny3", "tiny5", "tiny10", "huge_z", "notation",
    "extra_cols", "crlf", "no_final_newline", "blank_line_mid", "blank_lines_end", "short_header", "space_sep",
]


# Option sets that select hundreds of SNPs take stock GCTA from ten minutes to hours per run;
# they are drawn less often, and less often still on the larger panels.
RARE = {"slct_p5e3": 0.15, "slct_p05": 0.1, "top10": 0.5}
RARE_PANEL = {"kg38_eur": 1.0, "kg38_all": 0.3, "interval": 0.1}


def draw_extra(rng, k, panel):
    weights = [RARE.get(n, 1.0) * (RARE_PANEL.get(panel, 1.0) if n in RARE else 1.0) for n in EXTRA]
    out = []
    while len(out) < k:
        n = rng.choices(EXTRA, weights=weights)[0]
        if n not in out:
            out.append(n)
    return out


def opts_of(name, p, chrom):
    return OPTION_SETS[name].replace("{P}", p).replace("{CHR}", str(chrom))


def job_line(jid, panel, chrom, start, end, table, fmt, gene, opts, edge=""):
    return "\t".join(str(x) for x in (jid, panel, chrom, start, end, table, fmt, gene, opts, edge))


def jobs_for_region(rng, base, panel, chrom, start, end, table, fmt, gene, p, n_core, n_extra, edge_prob):
    """Option sets of one region: the plain selection (n_core 1 or 2), random other sets, and
    now and then an edge case on the selection with the class's p-value threshold."""
    out = [job_line(f"{base}|slct_p", panel, chrom, start, end, table, fmt, gene, opts_of("slct_p", p, chrom))]
    if n_core > 1:
        out.append(job_line(f"{base}|slct", panel, chrom, start, end, table, fmt, gene, opts_of("slct", p, chrom)))
    for name in draw_extra(rng, n_extra, panel):
        out.append(job_line(f"{base}|{name}", panel, chrom, start, end, table, fmt, gene, opts_of(name, p, chrom)))
    if rng.random() < edge_prob:
        e = rng.choice(EDGE_NAMES)
        out.append(job_line(f"{base}|edge_{e}", panel, chrom, start, end, table, fmt, gene, opts_of("slct_p", p, chrom), e))
    return out


def cmd_gtex(d, per_tissue, out, seed):
    rng = random.Random(seed)
    datasets = [l.split() for l in open(os.path.join(d, "datasets.txt"))]
    share = {"kg38_eur": 1.0, "kg38_all": 0.6, "interval": 0.25}
    lines = {p: [] for p in PANELS}
    for qtd, tissue in datasets:
        genes = {}
        with gzip.open(os.path.join(d, qtd + ".credible_sets.tsv.gz"), "rt") as f:
            head = f.readline().rstrip("\n").split("\t")
            c = {h: i for i, h in enumerate(head)}
            for line in f:
                v = line.rstrip("\n").split("\t")
                g = v[c["molecular_trait_id"]]
                pip = float(v[c["pip"]])
                if g not in genes or pip > genes[g][0]:
                    genes[g] = (pip, v[c["variant"]], v[c["region"]])
        cand = []
        for g, (pip, variant, region) in sorted(genes.items()):
            chrom = region.split(":")[0].replace("chr", "")
            if chrom not in [str(k) for k in range(1, 23)]:
                continue
            span = region.split(":", 1)[1]
            # a window that starts below zero is written like "-468240-1531760"
            s, e = span.rsplit("-", 1)
            cand.append((g, chrom, max(1, int(s)), int(e), int(variant.split("_")[1])))
        chosen = rng.sample(cand, min(per_tissue, len(cand)))
        table = os.path.join(d, qtd + ".all.tsv.gz")
        for k, (g, chrom, s, e, lead) in enumerate(chosen):
            # most jobs use the published window, some a narrower one around the lead variant
            half = rng.choices([None, 500000, 250000, 100000], weights=[0.6, 0.2, 0.12, 0.08])[0]
            if half is not None:
                s, e = max(s, lead - half), min(e, lead + half)
            base = f"gtex|{tissue}|{g}|{chrom}:{s}-{e}"
            for panel in PANELS:
                if k >= share[panel] * len(chosen):
                    continue
                n_core = 2 if panel == "kg38_eur" else 1
                n_extra = 1
                lines[panel] += jobs_for_region(rng, f"{base}|{panel}", panel, chrom, s, e, table, "gtex", g, "1e-5", n_core, n_extra, 0.08)
    for panel in PANELS:
        with open(f"{out}.{panel}.tsv", "w") as f:
            f.write(HEADER + "\n" + "\n".join(lines[panel]) + "\n")
        print(panel, len(lines[panel]), "jobs")


def gwas_leads(table):
    """Lead variants: |z| > 5.4513, strongest first, at least 500 kb apart."""
    sig = []
    with gzip.open(table, "rt") as f:
        f.readline()
        for line in f:
            v = line.split("\t", 6)
            try:
                b, se = float(v[4]), float(v[5])
            except ValueError:
                continue
            if se > 0 and abs(b / se) > 5.4513:
                sig.append((abs(b / se), int(v[0]), int(v[1])))
    sig.sort(reverse=True)
    leads = []
    taken = {}
    for z, c, pos in sig:
        if all(abs(pos - q) >= 500000 for q in taken.get(c, [])):
            taken.setdefault(c, []).append(pos)
            leads.append((c, pos))
    return leads, taken


CHR_LEN = [0, 248956422, 242193529, 198295559, 190214555, 181538259, 170805979, 159345973, 145138636, 138394717, 133797422, 135086622,
           133275309, 114364328, 107043718, 101991189, 90338345, 83257441, 80373285, 58617616, 64444167, 46709983, 50818468]


def cmd_gwas(d, out, seed):
    rng = random.Random(seed)
    lines = {p: [] for p in PANELS}
    for table in sorted(glob.glob(os.path.join(d, "GCST*.tsv.gz"))):
        gid = os.path.basename(table).replace(".tsv.gz", "")
        leads, taken = gwas_leads(table)
        print(gid, len(leads), "loci")
        regions = []
        for c, pos in leads:
            half = rng.choices([100000, 250000, 500000, 1000000, 2000000], weights=[0.1, 0.25, 0.35, 0.2, 0.1])[0]
            regions.append((c, max(1, pos - half), pos + half, "locus"))
        # windows without a genome-wide significant variant
        for _ in range(max(20, len(leads) // 5)):
            for _try in range(100):
                c = rng.randint(1, 22)
                half = rng.choice([250000, 500000])
                mid = rng.randint(half + 1, CHR_LEN[c] - half)
                if all(abs(mid - q) > half + 500000 for q in taken.get(c, [])):
                    regions.append((c, mid - half, mid + half, "null"))
                    break
        for c, s, e, kind in regions:
            base = f"gwas|{gid}|{kind}|{c}:{s}-{e}"
            for panel in PANELS:
                n_extra = {"kg38_eur": 2, "kg38_all": 1, "interval": 1}[panel]
                lines[panel] += jobs_for_region(rng, f"{base}|{panel}", panel, c, s, e, table, "gwas", "", "5e-8", 1, n_extra, 0.1)
    for panel in PANELS:
        with open(f"{out}.{panel}.tsv", "w") as f:
            f.write(HEADER + "\n" + "\n".join(lines[panel]) + "\n")
        print(panel, len(lines[panel]), "jobs")


def cmd_chrom(d, out):
    lines = {p: [] for p in PANELS}
    for table in sorted(glob.glob(os.path.join(d, "GCST*.tsv.gz"))):
        gid = os.path.basename(table).replace(".tsv.gz", "")
        for c in range(1, 23):
            for panel in PANELS:
                lines[panel].append(job_line(f"chrom|{gid}|{c}|{panel}|slct", panel, c, 1, CHR_LEN[c], table, "gwas", "", "--cojo-slct"))
    for panel in PANELS:
        with open(f"{out}.{panel}.tsv", "w") as f:
            f.write(HEADER + "\n" + "\n".join(lines[panel]) + "\n")
        print(panel, len(lines[panel]), "jobs")


def cmd_samples(panel_dir, name):
    ids = []
    with open(os.path.join(panel_dir, name + "_chr22.fam")) as f:
        for line in f:
            v = line.split()
            ids.append(v[0] + "\t" + v[1])
    with open(os.path.join(panel_dir, name + ".keep.txt"), "w") as f:
        f.write("\n".join(ids[::2]) + "\n")
    with open(os.path.join(panel_dir, name + ".remove.txt"), "w") as f:
        f.write("\n".join(ids[5::10]) + "\n")
    print(name, len(ids), "samples:", len(ids[::2]), "kept by --keep,", len(ids[5::10]), "removed by --remove")


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "gtex":
        cmd_gtex(a[1], int(a[2]), a[3], int(a[4]) if len(a) > 4 else 20261117)
    elif a[0] == "gwas":
        cmd_gwas(a[1], a[2], int(a[3]) if len(a) > 3 else 20261118)
    elif a[0] == "chrom":
        cmd_chrom(a[1], a[2])
    elif a[0] == "samples":
        cmd_samples(a[1], a[2])
    else:
        sys.exit(__doc__)
