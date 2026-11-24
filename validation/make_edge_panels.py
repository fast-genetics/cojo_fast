#!/usr/bin/env python3
"""Reference panels with unusual content, cut from a per-chromosome panel, for the edge-case
jobs of the validation.

  make_edge_panels.py <panel prefix of one chromosome> <chr> <start> <end> <out prefix> [seed]

From the variants of the window it writes these filesets (PLINK1 binary, SNP-major), each
with the tabix-indexed variants table run_jobs.py needs:

  <out>.plain     the window as it is
  <out>.miss      missing genotypes: 2 % of all calls, 30 % in every 50th variant, and every
                  200th variant missing in all samples but one
  <out>.dup       every 20th variant is followed by a copy with the same genotypes and the
                  name <name>_dup (perfectly collinear pairs)
  <out>.mono      every 25th variant has one genotype in all samples (no variance)
  <out>.unsorted  the variants in a shuffled order
  <out>.dupid     every 30th variant carries the name of the variant before it
  <out>.small     the first 40 samples only
  <out>.chrx      the chromosome renamed to 23 and sexes assigned (alternating 1, 2, 0)
  <out>.chr24     the chromosome renamed to 24
  <out>.alleles   allele spellings changed: lower case in every 3rd variant, and the two
                  alleles of every 40th variant given the same letter
  <out>.badchr    the last 30 variants on a chromosome named "X" (GCTA stops reading there)

Needs bgzip and tabix on the PATH. The genotype bytes are copied or rewritten as PLINK
defines them: two bits per sample, 00 = homozygous first allele, 01 = missing,
10 = heterozygous, 11 = homozygous second allele, four samples per byte, low bits first.
"""
import random
import subprocess
import sys


def read_panel(prefix, chrom, start, end):
    fam = [l.rstrip("\n") for l in open(prefix + ".fam")]
    n = len(fam)
    bpv = (n + 3) // 4
    rows = []
    with open(prefix + ".bim") as f:
        for i, line in enumerate(f):
            v = line.split()
            if v[0] == str(chrom) and start <= int(v[3]) <= end:
                rows.append((i, v))
    with open(prefix + ".bed", "rb") as f:
        magic = f.read(3)
        assert magic == b"\x6c\x1b\x01", "not a SNP-major PLINK genotype file"
        geno = []
        for i, _ in rows:
            f.seek(3 + i * bpv)
            geno.append(bytearray(f.read(bpv)))
    return fam, [v for _, v in rows], geno


TABLE_CHR = None  # chromosome under which the variants table lists the variants


def write_panel(prefix, fam, bim, geno):
    with open(prefix + ".fam", "w") as f:
        f.write("\n".join(fam) + "\n")
    with open(prefix + ".bim", "w") as f:
        for v in bim:
            f.write("\t".join(v) + "\n")
    with open(prefix + ".bed", "wb") as f:
        f.write(b"\x6c\x1b\x01")
        for g in geno:
            f.write(bytes(g))
    # the variants table: chromosome, position, alleles in upper case, name. It serves to
    # find the name of the variant at a position of the summary statistics, so it always
    # carries the chromosome of the window, also where the fileset renames it.
    rows = sorted(((TABLE_CHR, int(v[3]), v[4].upper(), v[5].upper(), v[1]) for v in bim), key=lambda r: r[1])
    p = subprocess.Popen(["bgzip", "-c"], stdin=subprocess.PIPE, stdout=open(prefix + ".variants.tsv.gz", "wb"))
    for r in rows:
        p.stdin.write(("\t".join(str(x) for x in r) + "\n").encode())
    p.stdin.close()
    p.wait()
    subprocess.run(["tabix", "-f", "-s", "1", "-b", "2", "-e", "2", prefix + ".variants.tsv.gz"], check=True)


def set_code(g, k, code):
    g[k >> 2] = (g[k >> 2] & ~(3 << ((k & 3) * 2))) | (code << ((k & 3) * 2))


def main():
    global TABLE_CHR
    prefix, chrom, start, end, out = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
    TABLE_CHR = chrom
    rng = random.Random(int(sys.argv[6]) if len(sys.argv) > 6 else 1)
    fam, bim, geno = read_panel(prefix, chrom, start, end)
    n, m = len(fam), len(bim)
    copy = lambda: [bytearray(g) for g in geno]
    write_panel(out + ".plain", fam, bim, geno)

    g = copy()
    for j in range(m):
        rate = 0.3 if j % 50 == 7 else 0.02
        for k in range(n):
            if rng.random() < rate:
                set_code(g[j], k, 1)
        if j % 200 == 11:
            for k in range(1, n):
                set_code(g[j], k, 1)
    write_panel(out + ".miss", fam, bim, g)

    b2, g2 = [], []
    for j in range(m):
        b2.append(bim[j])
        g2.append(geno[j])
        if j % 20 == 3:
            b2.append([bim[j][0], bim[j][1] + "_dup"] + bim[j][2:])
            g2.append(bytearray(geno[j]))
    write_panel(out + ".dup", fam, b2, g2)

    g = copy()
    for j in range(m):
        if j % 25 == 5:
            code = [0, 3, 2][(j // 25) % 3]
            for k in range(n):
                set_code(g[j], k, code)
    write_panel(out + ".mono", fam, bim, g)

    order = list(range(m))
    rng.shuffle(order)
    write_panel(out + ".unsorted", fam, [bim[j] for j in order], [geno[j] for j in order])

    b2 = [list(v) for v in bim]
    for j in range(1, m):
        if j % 30 == 9:
            b2[j][1] = bim[j - 1][1]
    write_panel(out + ".dupid", fam, b2, geno)

    keep = 40
    bpv = (keep + 3) // 4
    g = []
    for gj in geno:
        b = bytearray(bpv)
        for k in range(keep):
            set_code(b, k, (gj[k >> 2] >> ((k & 3) * 2)) & 3)
        g.append(b)
    write_panel(out + ".small", fam[:keep], bim, g)

    f2 = []
    for k, line in enumerate(fam):
        v = line.split()
        v[4] = str([1, 2, 0][k % 3])
        f2.append(" ".join(v))
    write_panel(out + ".chrx", f2, [["23"] + v[1:] for v in bim], geno)
    write_panel(out + ".chr24", fam, [["24"] + v[1:] for v in bim], geno)

    b2 = [list(v) for v in bim]
    for j in range(m):
        if j % 3 == 1:
            b2[j][4], b2[j][5] = b2[j][4].lower(), b2[j][5].lower()
        if j % 40 == 13:
            b2[j][5] = b2[j][4]
    write_panel(out + ".alleles", fam, b2, geno)

    b2 = [list(v) for v in bim]
    for j in range(max(0, m - 30), m):
        b2[j][0] = "X"
    write_panel(out + ".badchr", fam, b2, geno)
    print(f"{m} variants, {n} samples, 11 filesets written to {out}.*")


if __name__ == "__main__":
    main()
