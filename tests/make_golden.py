#!/usr/bin/env python3
"""Run stock GCTA on the bundled test cases and store what it writes (tests/expected).

  python3 tests/make_golden.py /path/to/gcta64 [output directory, default tests/expected]

Only needed to rebuild the expected results (after changing the test data or adding cases);
the tests themselves (cargo test) do not need GCTA. For every case the manifest holds GCTA's
exit status, its error message if any, and the MD5 of each output file; the small files
(.jma.cojo, .given.cojo, the two .badsnps files) are kept in full so that a failing
test can show the difference. Every case runs in tests/data, so the options name its files
without a directory.
"""
import hashlib
import os
import shlex
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
GOLD = os.path.join(HERE, "expected")
EXTS = ["jma.cojo", "ldr.cojo", "cma.cojo", "given.cojo", "badsnps", "freq.badsnps"]

LEAD = open(os.path.join(DATA, "lead.txt")).read().strip()

# case, panel, summary statistics, options
CASES = [
    ("slct", "panel", "gwas", "--cojo-slct"),
    ("slct_p1e5", "panel", "gwas", "--cojo-slct --cojo-p 1e-5"),
    ("slct_p1e3", "panel", "gwas", "--cojo-slct --cojo-p 1e-3"),
    ("slct_p5e3", "panel", "gwas", "--cojo-slct --cojo-p 5e-3"),
    ("stepwise", "panel", "gwas", "--cojo-stepwise --cojo-p 1e-6"),
    ("forward", "panel", "gwas", "--cojo-forward --cojo-p 1e-6"),
    ("forward_p1e5", "panel", "gwas", "--cojo-forward --cojo-p 1e-5"),
    ("wind100", "panel", "gwas", "--cojo-slct --cojo-wind 100"),
    ("wind1000", "panel", "gwas", "--cojo-slct --cojo-wind 1000 --cojo-p 1e-6"),
    ("coll01", "panel", "gwas", "--cojo-slct --cojo-collinear 0.1"),
    ("coll05", "panel", "gwas", "--cojo-slct --cojo-collinear 0.5 --cojo-p 1e-6"),
    ("coll099", "panel", "gwas", "--cojo-slct --cojo-collinear 0.99 --cojo-p 1e-6"),
    ("dfreq005", "panel", "gwas", "--cojo-slct --diff-freq 0.05"),
    ("dfreq1", "panel", "gwas", "--cojo-slct --diff-freq 1"),
    ("gc", "panel", "gwas", "--cojo-slct --cojo-gc"),
    ("gc12", "panel", "gwas", "--cojo-slct --cojo-gc 1.2"),
    ("maf005", "panel", "gwas", "--cojo-slct --maf 0.05"),
    ("maxmaf03", "panel", "gwas", "--cojo-slct --max-maf 0.3"),
    ("keep", "panel", "gwas", "--cojo-slct --keep keep.txt"),
    ("remove", "panel", "gwas", "--cojo-slct --remove remove.txt"),
    ("keep_maf", "panel", "gwas", "--cojo-slct --keep keep.txt --maf 0.02 --cojo-p 1e-6"),
    ("extract", "panel", "gwas", "--cojo-slct --extract extract.txt"),
    ("exclude", "panel", "gwas", "--cojo-slct --exclude exclude.txt"),
    ("exclude_snp", "panel", "gwas", f"--cojo-slct --exclude-snp {LEAD}"),
    ("extract_region_snp", "panel", "gwas", f"--cojo-slct --extract-region-snp {LEAD} 500"),
    ("exclude_region_snp", "panel", "gwas", f"--cojo-slct --exclude-region-snp {LEAD} 100"),
    ("extract_region_bp", "panel", "gwas", "--cojo-slct --extract-region-bp 1 2500000 1000"),
    ("exclude_region_bp", "panel", "gwas", "--cojo-slct --exclude-region-bp 1 3300000 200"),
    ("chr1", "panel", "gwas", "--cojo-slct --chr 1"),
    ("chr2", "panel", "gwas", "--cojo-slct --chr 2"),
    ("autosome", "panel", "gwas", "--cojo-slct --autosome"),
    ("top1", "panel", "gwas", "--cojo-top-SNPs 1"),
    ("top3", "panel", "gwas", "--cojo-top-SNPs 3"),
    ("top8", "panel", "gwas", "--cojo-top-SNPs 8"),
    ("actual_geno", "panel", "gwas", "--cojo-slct --cojo-actual-geno"),
    ("restrict_pc", "panel", "gwas", "--cojo-slct --restrict-output-pC 1e-3"),
    ("threads2", "panel", "gwas", "--cojo-slct --thread-num 2"),
    ("joint", "panel", "gwas", "--cojo-joint --extract joint.txt"),
    ("joint_wind", "panel", "gwas", "--cojo-joint --extract joint.txt --cojo-wind 200"),
    ("joint_gc", "panel", "gwas", "--cojo-joint --extract joint.txt --cojo-gc"),
    ("joint_ld", "panel", "gwas", "--cojo-joint --extract joint_ld.txt"),
    ("cond1", "panel", "gwas", "--cojo-cond cond1.txt"),
    ("cond2", "panel", "gwas", "--cojo-cond cond2.txt"),
    ("cond2_gc", "panel", "gwas", "--cojo-cond cond2.txt --cojo-gc"),
    ("cond2_coll", "panel", "gwas", "--cojo-cond cond2.txt --cojo-collinear 0.5"),
    ("cond1_wind", "panel", "gwas", "--cojo-cond cond1.txt --cojo-wind 300"),
    ("cond1_restrict", "panel", "gwas", "--cojo-cond cond1.txt --restrict-output-pC 1e-2"),
    ("cond_ld", "panel", "gwas", "--cojo-cond cond_ld.txt"),
    ("combo1", "panel", "gwas", "--cojo-slct --cojo-p 1e-6 --cojo-wind 500 --cojo-collinear 0.5 --cojo-gc"),
    ("combo2", "panel", "gwas", "--cojo-slct --maf 0.01 --keep keep.txt --diff-freq 0.1"),
    ("combo3", "panel", "gwas", "--cojo-top-SNPs 3 --cojo-wind 500 --cojo-gc 1.1 --extract extract.txt"),
    # unusual summary statistics
] + [(f"ma_{e}", "panel", f"gwas_{e}", "--cojo-slct --cojo-p 1e-6") for e in [
    "dup_rows", "dup_lead_first", "allele_bad", "allele_swap", "lower", "na_mix", "se_zero", "se_zero_point",
    "freq_edge", "n_small", "n_vary", "tiny1", "tiny2", "tiny3", "tiny5", "tiny10", "huge_z", "notation",
    "extra_cols", "crlf", "no_final_newline", "blank_line_mid", "blank_lines_end", "short_header", "space_sep"]
] + [
    # a few runs that select well over a hundred SNPs, drop hundreds by the collinearity test
    # and remove some again
    ("stress_dup_rows", "panel", "gwas_dup_rows", "--cojo-slct --cojo-p 1e-5"),
    ("stress_miss", "panel_miss", "gwas", "--cojo-slct --cojo-p 1e-5"),
    ("ma_tiny1_forward", "panel", "gwas_tiny1", "--cojo-forward"),
    ("ma_tiny2_cond", "panel", "gwas_tiny2", "--cojo-cond cond1.txt"),
    ("ma_huge_z_cond", "panel", "gwas_huge_z", "--cojo-cond cond1.txt"),
    # unusual panels
    ("panel_miss", "panel_miss", "gwas", "--cojo-slct"),
    ("panel_miss_cond", "panel_miss", "gwas", "--cojo-cond cond2.txt"),
    ("panel_miss_keep", "panel_miss", "gwas", "--cojo-slct --keep keep.txt --maf 0.01"),
    # --maf and --max-maf act on the whole panel before the summary statistics are opened
    ("maf_rare_only", "panel", "gwas_rare", "--cojo-slct --maf 0.2"),
    ("maf_absent", "panel", "gwas_absent", "--cojo-slct --maf 0.01"),
    ("maf_absent_keep", "panel", "gwas_absent", "--cojo-slct --keep keep.txt --maf 0.02"),
    ("maxmaf_tiny", "panel", "gwas", "--cojo-slct --max-maf 0.0000001"),
    ("maxmaf_tiny_bad_ma", "panel", "gwas_short_header", "--cojo-slct --max-maf 0.0000001"),
    ("maf_none", "panel", "gwas", "--cojo-slct --maf 0.5"),
    ("maf_none_bad_ma", "panel", "gwas_short_header", "--cojo-slct --maf 0.5"),
    ("maf_none_extract", "panel", "gwas", "--cojo-slct --maf 0.4999 --extract-snp rs100001"),
    ("maf_equal", "panel", "gwas", "--cojo-slct --maf 0.2 --max-maf 0.2"),
    ("maf_inverted", "panel", "gwas", "--cojo-slct --maf 0.1 --max-maf 0.05"),
    ("maf_above_half", "panel", "gwas", "--cojo-slct --maf 0.6"),
    ("maf_negative", "panel", "gwas", "--cojo-slct --maf -0.1"),
    ("maf_text", "panel", "gwas", "--cojo-slct --maf abc"),
    ("maf_no_value", "panel", "gwas", "--maf --cojo-slct"),
    ("maf_two_values", "panel", "gwas", "--cojo-slct --maf 0.1 0.2"),
    ("maxmaf_above_half", "panel", "gwas", "--cojo-slct --max-maf 0.7"),
    ("maxmaf_negative", "panel", "gwas", "--cojo-slct --max-maf -1"),
    ("maxmaf_zero", "panel", "gwas", "--cojo-slct --max-maf 0"),
    ("maxmaf_zero_maf", "panel", "gwas", "--cojo-slct --maf 0.1 --max-maf 0"),
    ("twice_maf", "panel", "gwas", "--cojo-slct --maf 0.01 --maf 0.3"),
    ("twice_p", "panel", "gwas", "--cojo-slct --cojo-p 1e-5 --cojo-p 1e-9"),
    ("twice_slct", "panel", "gwas", "--cojo-slct --cojo-slct"),
    ("twice_two", "panel", "gwas", "--cojo-slct --cojo-p 1e-5 --maf 0.01 --maf 0.3 --cojo-p 1e-9"),
    ("maxmaf_rare_only", "panel", "gwas_rare", "--cojo-slct --maf 0.2 --max-maf 0.45"),
    ("panel_dup", "panel_dup", "gwas_dup", "--cojo-slct"),
    ("panel_dup_p", "panel_dup", "gwas_dup", "--cojo-slct --cojo-p 1e-6 --cojo-collinear 0.99"),
    ("panel_dup_joint", "panel_dup", "gwas_dup", "--cojo-joint --extract dup_pair.txt"),
    ("panel_dup_cond", "panel_dup", "gwas_dup", "--cojo-cond dup_pair.txt"),
    ("panel_flip", "panel_flip", "gwas_flip", "--cojo-slct"),
    ("panel_flip_p", "panel_flip", "gwas_flip", "--cojo-slct --cojo-p 1e-6 --cojo-collinear 0.99"),
    ("panel_flip_top", "panel_flip", "gwas_flip", "--cojo-top-SNPs 8"),
    ("panel_flip_stress", "panel_flip", "gwas_flip", "--cojo-slct --cojo-p 1e-5"),
    ("panel_mono", "panel_mono", "gwas", "--cojo-slct"),
    ("panel_mono_dfreq", "panel_mono", "gwas", "--cojo-slct --diff-freq 1"),
    ("panel_unsorted", "panel_unsorted", "gwas", "--cojo-slct"),
    ("panel_unsorted_wind", "panel_unsorted", "gwas", "--cojo-slct --cojo-wind 300 --cojo-p 1e-6"),
    ("panel_unsorted_cond", "panel_unsorted", "gwas", "--cojo-cond cond2.txt --cojo-wind 300"),
    ("panel_dupid", "panel_dupid", "gwas", "--cojo-slct"),
    ("panel_small", "panel_small", "gwas", "--cojo-slct"),
    ("panel_small_joint", "panel_small", "gwas", "--cojo-joint --extract extract.txt"),
    ("panel_chrx", "panel_chrx", "gwas", "--cojo-slct"),
    ("panel_chrx_cond", "panel_chrx", "gwas", "--cojo-cond cond2.txt"),
    ("panel_chr24", "panel_chr24", "gwas", "--cojo-slct"),
    ("panel_chr24_autosome", "panel_chr24", "gwas", "--cojo-slct --autosome"),
    ("panel_alleles", "panel_alleles", "gwas", "--cojo-slct"),
    ("panel_badchr", "panel_badchr", "gwas", "--cojo-slct"),
] + [
    # real, public data: three coronary artery disease loci with the 1000 Genomes panel of 633
    # Europeans (tests/make_real_data.sh), a sample of the public validation
    (f"kg_{k}_{n}", f"kg_{k}", f"kg_{k}", o.replace("{L}", f"kg_{k}_lead.txt"))
    for k in ("9p21", "sort1", "ldlr")
    for n, o in [("slct", "--cojo-slct"), ("slct_p1e5", "--cojo-slct --cojo-p 1e-5 --cojo-collinear 0.5"),
                 ("top5", "--cojo-top-SNPs 5"), ("cond", "--cojo-cond {L}"), ("joint", "--cojo-joint --extract {L}")]
]

# cases whose .cma.cojo holds memory garbage in GCTA (the last three columns): the test
# compares the first ten columns only
def cma_undefined(opts):
    t = opts.split()
    if "--cojo-top-SNPs" in t:
        return True
    if "--cojo-p" in t and not ("--cojo-cond" in t or "--cojo-joint" in t):
        return float(t[t.index("--cojo-p") + 1]) > 1e-3
    return False


def md5(b):
    return hashlib.md5(b).hexdigest()


def main():
    global GOLD
    gcta = os.path.abspath(sys.argv[1])
    if len(sys.argv) > 2:
        GOLD = os.path.abspath(sys.argv[2])  # another directory, to compare versions of GCTA
    os.makedirs(GOLD, exist_ok=True)
    rows = []
    for case, panel, ma, opts in CASES:
        for e in EXTS + ["log"]:
            p = os.path.join(DATA, "golden_run." + e)
            if os.path.exists(p):
                os.replace(p, p + ".prev")
        cmd = [gcta, "--bfile", panel, "--cojo-file", ma + ".ma", "--out", "golden_run"] + shlex.split(opts)
        p = subprocess.run(cmd, cwd=DATA, capture_output=True)
        text = (p.stdout + b"\n" + p.stderr).decode(errors="replace")
        msg = [l for l in text.splitlines() if l.startswith("Error")]
        rec = [case, panel, ma, opts, str(p.returncode), msg[0] if msg else "-"]
        head = "-"
        for e in EXTS:
            path = os.path.join(DATA, "golden_run." + e)
            if os.path.exists(path):
                d = open(path, "rb").read()
                rec.append(md5(d))
                if e == "cma.cojo":
                    head = md5(b"\n".join(b"\t".join(l.split(b"\t")[:10]) for l in d.split(b"\n")))
                elif e != "ldr.cojo" and len(d) < 100000:
                    # small files are kept in full; the rest is covered by its MD5
                    with open(os.path.join(GOLD, f"{case}.{e}"), "wb") as f:
                        f.write(d)
            else:
                rec.append("-")
        rec += [head, "0" if cma_undefined(opts) else "1"]
        rows.append(rec)
        print(case, "exit", p.returncode, rec[5][:70])
    with open(os.path.join(GOLD, "manifest.tsv"), "w") as f:
        f.write("case\tpanel\tma\toptions\texit\tmessage\t" + "\t".join(e.replace(".", "_") + "_md5" for e in EXTS) + "\tcma_head_md5\tcma_defined\n")
        for r in rows:
            f.write("\t".join(r) + "\n")
    v = subprocess.run([gcta], capture_output=True).stdout.decode(errors="replace")
    ver = [l for l in v.splitlines() if "version" in l]
    with open(os.path.join(GOLD, "README.txt"), "w") as f:
        f.write("Expected results of the bundled test cases, written by tests/make_golden.py with stock GCTA:\n")
        f.write((ver[0].strip("* ") if ver else "unknown version") + "\n")
        f.write(f"{len(rows)} cases. manifest.tsv: options, exit status, error message and MD5 of every output file.\n")
    # leave tests/data without the files of the last run: they go to one fixed name
    for e in EXTS + ["log"]:
        for suffix in ("", ".prev"):
            p = os.path.join(DATA, "golden_run." + e + suffix)
            if os.path.exists(p):
                os.replace(p, os.path.join(DATA, "golden_run.last"))
    print(len(rows), "cases")


if __name__ == "__main__":
    main()
