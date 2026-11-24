#!/usr/bin/env python3
"""Build the COJO input (.ma) of one job from a tabix-indexed summary-statistics table.

A .ma file has the columns SNP A1 A2 freq b se p N. Rules, the same for every job:

* A1 is the effect allele, freq is the frequency of A1, b the effect of A1.
* GWAS tables (format "gwas") are the prepared tables written by public/03_prepare_gwas.py:
  chromosome, base_pair_location, effect_allele, other_allele, beta, standard_error,
  effect_allele_frequency, p_value, n. Rows are used in file order; rows without a
  frequency ("NA" or empty) are left out; all other fields are copied as text, unchanged.
* eQTL Catalogue tables (format "gtex"): rows of the requested gene (molecular_trait_id) in
  file order. A1 = alt, A2 = ref, b = beta, se = se, p = pvalue, freq = ac / an (the
  alternative-allele frequency; the table's "maf" column is not allele-specific),
  N = an / 2.
* SNP is the name of the panel variant at the same chromosome and position with the same
  unordered pair of alleles; a row without such a variant gets chr<c>:<pos>:<A2>:<A1> and
  stays in the file (COJO uses every row for the phenotypic variance).

The module is used by run_jobs.py; run on its own it writes one file:
  make_ma.py <panel variants .tsv.gz> <table> <gwas|gtex> <chr> <start> <end> <gene or -> <out.ma>
"""
import gzip
import subprocess
import sys

TABIX = "tabix"

_header_cache = {}


def table_header(path):
    if path not in _header_cache:
        with gzip.open(path, "rt") as f:
            _header_cache[path] = f.readline().rstrip("\n").split("\t")
    return _header_cache[path]


def tabix_lines(path, chrom, start, end):
    p = subprocess.run([TABIX, path, f"{chrom}:{start}-{end}"], capture_output=True, check=True)
    return p.stdout.decode().splitlines()


def panel_ids(variants, chrom, start, end):
    """(position, frozenset of the two alleles) -> variant name, first one wins."""
    ids = {}
    for line in tabix_lines(variants, chrom, start, end):
        c, pos, a1, a2, name = line.split("\t")
        ids.setdefault((int(pos), frozenset((a1, a2))), name)
    return ids


def fmt_float(x):
    return repr(float(x))


def ma_rows(variants, table, fmt, chrom, start, end, gene=None):
    """List of [SNP, A1, A2, freq, b, se, p, N] (strings) and the number matched to the panel."""
    ids = panel_ids(variants, chrom, start, end)
    col = {h: i for i, h in enumerate(table_header(table))}
    rows = []
    n_match = 0
    lines = tabix_lines(table, chrom, start, end)
    if fmt == "gwas":
        c_pos, c_ea, c_oa = col["base_pair_location"], col["effect_allele"], col["other_allele"]
        c_f, c_b, c_se, c_p, c_n = col["effect_allele_frequency"], col["beta"], col["standard_error"], col["p_value"], col["n"]
        for line in lines:
            v = line.split("\t")
            f = v[c_f]
            if f == "NA" or f == "":
                continue
            pos = int(v[c_pos])
            ea, oa = v[c_ea], v[c_oa]
            name = ids.get((pos, frozenset((ea.upper(), oa.upper()))))
            if name is None:
                name = f"chr{chrom}:{pos}:{oa}:{ea}"
            else:
                n_match += 1
            rows.append([name, ea, oa, f, v[c_b], v[c_se], v[c_p], v[c_n]])
    elif fmt == "gtex":
        c_g, c_pos, c_ref, c_alt = col["molecular_trait_id"], col["position"], col["ref"], col["alt"]
        c_b, c_se, c_p, c_ac, c_an = col["beta"], col["se"], col["pvalue"], col["ac"], col["an"]
        prefix = gene + "\t"
        for line in lines:
            if c_g == 0 and not line.startswith(prefix):
                continue
            v = line.split("\t")
            if v[c_g] != gene:
                continue
            pos = int(v[c_pos])
            ref, alt = v[c_ref], v[c_alt]
            name = ids.get((pos, frozenset((ref.upper(), alt.upper()))))
            if name is None:
                name = f"chr{chrom}:{pos}:{ref}:{alt}"
            else:
                n_match += 1
            ac, an = float(v[c_ac]), float(v[c_an])
            half = an / 2
            n_txt = str(int(half)) if half == int(half) else repr(half)
            rows.append([name, alt, ref, fmt_float(ac / an), v[c_b], v[c_se], v[c_p], n_txt])
    else:
        raise ValueError("unknown table format " + fmt)
    return rows, n_match


def write_ma(path, rows, header="SNP\tA1\tA2\tfreq\tb\tse\tp\tN", newline="\n", final_newline=True):
    text = header + newline + newline.join("\t".join(r) for r in rows)
    if final_newline:
        text += newline
    with open(path, "w", newline="") as o:
        o.write(text)


if __name__ == "__main__":
    variants, table, fmt, chrom, start, end, gene, out = sys.argv[1:9]
    rows, n_match = ma_rows(variants, table, fmt, chrom, int(start), int(end), None if gene == "-" else gene)
    write_ma(out, rows)
    print(f"{len(rows)} rows, {n_match} matched to the panel")
