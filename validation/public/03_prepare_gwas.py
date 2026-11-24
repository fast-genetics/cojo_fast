#!/usr/bin/env python3
"""Turn a GWAS Catalog harmonised summary-statistics file (GRCh38) into the uniform table the
validation reads: one bgzip-compressed, tabix-indexed file with the columns

  chromosome  base_pair_location  effect_allele  other_allele  beta  standard_error
  effect_allele_frequency  p_value  n

Chromosomes 1 to 22, sorted by position. Every field is copied as text, unchanged, with
these exceptions, which are needed for files that lack a column:

  --n VALUE         the file has no per-variant sample size: use this number for every row
  --n-col NAME      name of the sample-size column (default: n)
  --from-or         the file has odds_ratio, ci_lower and ci_upper but no usable beta and
                    standard error (Million Veteran Program files): beta = ln(odds_ratio),
                    standard_error = (ln(ci_upper) - ln(ci_lower)) / (2 * 1.959964)

The effect allele frequency of a harmonised file refers to effect_allele; 04_check_freq.py
verifies that against the reference panel.

usage: 03_prepare_gwas.py <in.h.tsv.gz> <out.tsv.gz> [--n VALUE | --n-col NAME] [--from-or]
Needs bgzip and tabix on the PATH. About 4 GB of memory for a 20-million-row file.
"""
import gzip
import math
import subprocess
import sys


def main():
    args = sys.argv[1:]
    src, out = args[0], args[1]
    n_fixed, n_col, from_or = None, "n", False
    i = 2
    while i < len(args):
        if args[i] == "--n":
            n_fixed = args[i + 1]
            i += 2
        elif args[i] == "--n-col":
            n_col = args[i + 1]
            i += 2
        elif args[i] == "--from-or":
            from_or = True
            i += 1
        else:
            sys.exit("unknown argument " + args[i])
    by_chr = {str(c): [] for c in range(1, 23)}
    n_in = n_bad_or = 0
    with gzip.open(src, "rt") as f:
        head = f.readline().rstrip("\n").split("\t")
        col = {h: k for k, h in enumerate(head)}
        need = ["chromosome", "base_pair_location", "effect_allele", "other_allele", "effect_allele_frequency", "p_value"]
        need += ["odds_ratio", "ci_lower", "ci_upper"] if from_or else ["beta", "standard_error"]
        if n_fixed is None:
            need.append(n_col)
        missing = [h for h in need if h not in col]
        if missing:
            sys.exit(f"{src}: missing column(s) {missing}")
        c_chr, c_pos = col["chromosome"], col["base_pair_location"]
        c_ea, c_oa, c_f, c_p = col["effect_allele"], col["other_allele"], col["effect_allele_frequency"], col["p_value"]
        for line in f:
            v = line.rstrip("\n").split("\t")
            n_in += 1
            rows = by_chr.get(v[c_chr])
            if rows is None:
                continue
            if from_or:
                try:
                    o, lo, hi = float(v[col["odds_ratio"]]), float(v[col["ci_lower"]]), float(v[col["ci_upper"]])
                    beta = repr(math.log(o))
                    se = repr((math.log(hi) - math.log(lo)) / (2 * 1.959964))
                except ValueError:
                    beta, se = "NA", "NA"
                    n_bad_or += 1
            else:
                beta, se = v[col["beta"]], v[col["standard_error"]]
            n = n_fixed if n_fixed is not None else v[col[n_col]]
            rows.append((int(v[c_pos]), "\t".join([v[c_chr], v[c_pos], v[c_ea], v[c_oa], beta, se, v[c_f], v[c_p], n])))
    n_out = 0
    tmp = out + ".tmp"
    with open(tmp, "wb") as fo:
        p = subprocess.Popen(["bgzip", "-c"], stdin=subprocess.PIPE, stdout=fo)
        p.stdin.write(b"chromosome\tbase_pair_location\teffect_allele\tother_allele\tbeta\tstandard_error\teffect_allele_frequency\tp_value\tn\n")
        for c in range(1, 23):
            rows = by_chr[str(c)]
            if any(rows[k][0] > rows[k + 1][0] for k in range(len(rows) - 1)):
                rows.sort(key=lambda r: r[0])  # stable: rows at one position keep their order
            for _, text in rows:
                p.stdin.write(text.encode() + b"\n")
            n_out += len(rows)
            by_chr[str(c)] = None
        p.stdin.close()
        if p.wait() != 0:
            sys.exit("bgzip failed")
    subprocess.run(["mv", "-f", tmp, out], check=True)
    subprocess.run(["tabix", "-f", "-S", "1", "-s", "1", "-b", "2", "-e", "2", out], check=True)
    print(f"{src}: {n_in} rows read, {n_out} written to {out}" + (f", {n_bad_or} without a usable odds ratio or interval" if from_or else ""))


if __name__ == "__main__":
    main()
