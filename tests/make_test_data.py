#!/usr/bin/env python3
"""Make the small synthetic data set of the bundled tests (tests/data). Deterministic; needs
only Python 3.

  python3 tests/make_test_data.py tests/data

panel.{bed,bim,fam}   300 samples, 1,500 variants on chromosomes 1 and 2, genotypes from a
                      haplotype-copying model (12 founder haplotypes, switches every ~40
                      variants), so that there is block-wise LD
gwas.ma               summary statistics of a simulated trait (4,000 other individuals of the
                      same population, five causal variants): SNP A1 A2 freq b se p N.
                      A fifth of the rows give the second allele as effect allele; a few rows
                      name variants that are not in the panel, carry a third allele or a
                      frequency far from the panel's.
gwas_table.tsv.gz(.tbi)  the same summary statistics as a bgzip-compressed, tabix-indexed table with the
                      GWAS Catalog's column names (for the batch mode); needs bgzip and tabix
panel_<kind>.*        the panel with unusual content (see validation/make_edge_panels.py)
gwas_<kind>.ma        the summary statistics with unusual content (see EDGES below)
keep.txt, remove.txt, extract.txt, exclude.txt, cond1.txt, cond2.txt, cond_ld.txt,
joint.txt, joint_ld.txt, dup_pair.txt   sample and SNP lists used by the test cases
"""
import math
import os
import random
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "validation"))
import run_jobs  # noqa: E402  (the edge cases of the validation campaign)

out = sys.argv[1]
os.makedirs(out, exist_ok=True)
rng = random.Random(20261117)

M1, M2 = 1200, 300
M = M1 + M2
N_PANEL, N_GWAS = 300, 4000
K = 12

# founders and positions
freq = [rng.choice([0.03, 0.08, 0.15, 0.3, 0.5]) for _ in range(M)]
founders = [[1 if rng.random() < freq[j] else 0 for j in range(M)] for _ in range(K)]
chrom = [1] * M1 + [2] * M2
pos = []
p = 1000000
for j in range(M):
    if j == M1:
        p = 5000000
    p += rng.randint(500, 6000)
    pos.append(p)
alleles = [rng.sample("ACGT", 2) for _ in range(M)]
for j in range(0, M, 37):
    alleles[j] = [alleles[j][0], alleles[j][0] + "TT"]  # some insertions
names = [f"rs{100000 + j}" for j in range(M)]


def haplotype():
    h = [0] * M
    k = rng.randrange(K)
    for j in range(M):
        if j == M1 or rng.random() < 0.025:
            k = rng.randrange(K)
        a = founders[k][j]
        if rng.random() < 0.01:
            a = 1 - a
        h[j] = a
    return h


def genotypes(n):
    g = []
    for _ in range(n):
        a, b = haplotype(), haplotype()
        g.append([a[j] + b[j] for j in range(M)])
    return g


panel = genotypes(N_PANEL)  # count of allele 1
gwas = genotypes(N_GWAS)

# ---- the panel ----
fam = [f"F{i + 1} I{i + 1} 0 0 {1 + i % 2} -9" for i in range(N_PANEL)]
bim = [[str(chrom[j]), names[j], "0", str(pos[j]), alleles[j][0], alleles[j][1]] for j in range(M)]
code = {2: 0, 1: 2, 0: 3}
geno = []
for j in range(M):
    b = bytearray((N_PANEL + 3) // 4)
    for i in range(N_PANEL):
        b[i >> 2] |= code[panel[i][j]] << ((i & 3) * 2)
    geno.append(b)


def write_panel(prefix, fam_, bim_, geno_):
    with open(prefix + ".fam", "w") as f:
        f.write("\n".join(fam_) + "\n")
    with open(prefix + ".bim", "w") as f:
        for v in bim_:
            f.write("\t".join(v) + "\n")
    with open(prefix + ".bed", "wb") as f:
        f.write(b"\x6c\x1b\x01")
        for g in geno_:
            f.write(bytes(g))


write_panel(os.path.join(out, "panel"), fam, bim, geno)

# ---- the trait and its summary statistics ----
causal = {150: 0.35, 190: -0.3, 700: 0.4, 1100: 0.25, 1350: -0.45}
y = [sum(b * gwas[i][j] for j, b in causal.items()) + rng.gauss(0, 1) for i in range(N_GWAS)]
my = sum(y) / N_GWAS
vy = sum((v - my) ** 2 for v in y) / (N_GWAS - 1)
rows = []
for j in range(M):
    col = [gwas[i][j] for i in range(N_GWAS)]
    mg = sum(col) / N_GWAS
    vg = sum((v - mg) ** 2 for v in col) / (N_GWAS - 1)
    if vg == 0:
        continue
    cov = sum((col[i] - mg) * (y[i] - my) for i in range(N_GWAS)) / (N_GWAS - 1)
    b = cov / vg
    se = math.sqrt(max(vy - b * b * vg, 1e-12) / ((N_GWAS - 2) * vg))
    pval = math.erfc(abs(b / se) / math.sqrt(2))
    f = mg / 2
    a1, a2 = alleles[j]
    n = N_GWAS - (rng.randrange(400) if j % 9 == 0 else 0)
    if j % 5 == 2:  # report the other allele
        a1, a2, f, b = a2, a1, 1 - f, -b
    rows.append([names[j], a1, a2, f"{f:.5g}", f"{b:.6g}", f"{se:.6g}", f"{pval:.4g}", str(n)])
# rows that do not fit the panel
for k in range(6):
    r = list(rows[40 + 50 * k])
    r[0] = f"rs9{k}9999"
    rows.insert(10 + 100 * k, r)
for k in range(5):
    r = rows[300 + 70 * k]
    r[1] = next(a for a in "ACGT" if a not in (r[1], r[2]))
for k in range(5):
    r = rows[330 + 70 * k]
    r[3] = f"{min(0.99, float(r[3]) + 0.35):.5g}"


def write_ma(name, rws, edge=""):
    data = run_jobs.write_ma(os.path.join(out, name), [list(r) for r in rws], edge)
    return data


write_ma("gwas.ma", rows)
in_panel = set(names)
lead = run_jobs.strongest(rows, in_panel, 1, 0)[0]
for edge, fn in run_jobs.EDGES.items():
    r2 = [list(r) for r in rows]
    if fn is not None:
        r2 = fn(r2, random.Random(edge), lead, in_panel) if getattr(fn, "needs_panel", False) else fn(r2, random.Random(edge), lead)
    write_ma(f"gwas_{edge}.ma", r2, edge)

# ---- the same summary statistics as a tabix-indexed table (GWAS Catalog column names) ----
import shutil
import subprocess

pos_of = {names[j]: (chrom[j], pos[j]) for j in range(M)}
table = []
for k, r in enumerate(rows):
    if r[0] in pos_of:
        c, bp = pos_of[r[0]]
    else:
        c, bp = 1, 1000100 + 13 * k  # the rows that are not in the panel
    table.append((c, bp, k, [str(c), str(bp), r[1], r[2], r[4], r[5], r[3], r[6], r[7]]))
table.sort(key=lambda t: t[:3])
with open(os.path.join(out, "gwas_table.tsv"), "w") as f:
    f.write("chromosome\tbase_pair_location\teffect_allele\tother_allele\tbeta\tstandard_error\teffect_allele_frequency\tp_value\tn\n")
    for t in table:
        f.write("\t".join(t[3]) + "\n")
if shutil.which("bgzip") and shutil.which("tabix"):
    with open(os.path.join(out, "gwas_table.tsv.gz"), "wb") as f:
        subprocess.run(["bgzip", "-c", os.path.join(out, "gwas_table.tsv")], stdout=f, check=True)
    subprocess.run(["tabix", "-f", "-S", "1", "-s", "1", "-b", "2", "-e", "2", os.path.join(out, "gwas_table.tsv.gz")], check=True)
else:
    print("bgzip and tabix not found: gwas_table.tsv.gz and its index are left as they are")

# ---- lists ----
def write_list(name, items):
    with open(os.path.join(out, name), "w") as f:
        f.write("\n".join(items) + "\n")


ids = [f"F{i + 1}\tI{i + 1}" for i in range(N_PANEL)]
write_list("keep.txt", ids[::2])
write_list("remove.txt", ids[5::10])
write_list("extract.txt", [r[0] for r in rows if r[0] in in_panel][::2])
write_list("exclude.txt", [lead])
write_list("cond1.txt", run_jobs.strongest(rows, in_panel, 1, 100000))
write_list("cond2.txt", run_jobs.strongest(rows, in_panel, 2, 100000))
write_list("cond_ld.txt", run_jobs.strongest(rows, in_panel, 2, 0))
write_list("joint.txt", run_jobs.strongest(rows, in_panel, 12, 50000))
write_list("joint_ld.txt", run_jobs.strongest(rows, in_panel, 10, 0))
write_list("dup_pair.txt", [names[3], names[3] + "_dup", names[700]])
with open(os.path.join(out, "lead.txt"), "w") as f:
    f.write(lead + "\n")

# ---- panels with unusual content ----
def set_code(g, k, c):
    g[k >> 2] = (g[k >> 2] & ~(3 << ((k & 3) * 2))) | (c << ((k & 3) * 2))


copy = lambda: [bytearray(g) for g in geno]
g = copy()
for j in range(M):
    rate = 0.3 if j % 50 == 7 else 0.02
    for k in range(N_PANEL):
        if rng.random() < rate:
            set_code(g[j], k, 1)
    if j % 200 == 11:
        for k in range(1, N_PANEL):
            set_code(g[j], k, 1)
write_panel(os.path.join(out, "panel_miss"), fam, bim, g)

b2, g2 = [], []
for j in range(M):
    b2.append(bim[j])
    g2.append(geno[j])
    if j % 20 == 3:
        b2.append([bim[j][0], bim[j][1] + "_dup"] + bim[j][2:])
        g2.append(bytearray(geno[j]))
write_panel(os.path.join(out, "panel_dup"), fam, b2, g2)
# summary statistics that name the copies too
r2 = []
for r in rows:
    r2.append(r)
    if r[0] in in_panel and (int(r[0][2:]) - 100000) % 20 == 3:
        r2.append([r[0] + "_dup"] + r[1:])
write_ma("gwas_dup.ma", r2)

# every 10th variant followed by a copy with the two alleles (and the genotypes) the other way
# round: the same variant, but its centred genotypes are computed along the other branch, so
# the two differ in the last bits and their conditional p-values are almost, not exactly, tied
def swap_codes(gj, n):
    b = bytearray(len(gj))
    for k in range(n):
        c = (gj[k >> 2] >> ((k & 3) * 2)) & 3
        set_code(b, k, {0: 3, 3: 0, 2: 2, 1: 1}[c])
    return b


b2, g2 = [], []
for j in range(M):
    b2.append(bim[j])
    g2.append(geno[j])
    if j % 10 == 0:
        b2.append([bim[j][0], bim[j][1] + "_flip", bim[j][2], bim[j][3], bim[j][5], bim[j][4]])
        g2.append(swap_codes(geno[j], N_PANEL))
write_panel(os.path.join(out, "panel_flip"), fam, b2, g2)
r2 = []
for r in rows:
    r2.append(r)
    if r[0] in in_panel and (int(r[0][2:]) - 100000) % 10 == 0:
        r2.append([r[0] + "_flip"] + r[1:])
write_ma("gwas_flip.ma", r2)

# for --maf: summary statistics of rare variants only, and of names the panel does not have
with open(os.path.join(out, "gwas.ma")) as f:
    ma_lines = f.read().split("\n")[:-1]
with open(os.path.join(out, "gwas_rare.ma"), "w") as f:
    f.write("\n".join([ma_lines[0]] + [l for l in ma_lines[1:] if float(l.split("\t")[3]) < 0.05]) + "\n")
with open(os.path.join(out, "gwas_absent.ma"), "w") as f:
    f.write("\n".join([ma_lines[0]] + ["x" + l for l in ma_lines[1:51]]) + "\n")

g = copy()
for j in range(M):
    if j % 25 == 5:
        c = [0, 3, 2][(j // 25) % 3]
        for k in range(N_PANEL):
            set_code(g[j], k, c)
write_panel(os.path.join(out, "panel_mono"), fam, bim, g)
# the lead variant without variance in the panel
g = copy()
jl = names.index(lead)
for k in range(N_PANEL):
    set_code(g[jl], k, 0 if float(rows[[r[0] for r in rows].index(lead)][3]) > 0.5 else 3)
write_panel(os.path.join(out, "panel_monolead"), fam, bim, g)

order = list(range(M))
rng.shuffle(order)
write_panel(os.path.join(out, "panel_unsorted"), fam, [bim[j] for j in order], [geno[j] for j in order])

b2 = [list(v) for v in bim]
for j in range(1, M):
    if j % 30 == 9:
        b2[j][1] = bim[j - 1][1]
write_panel(os.path.join(out, "panel_dupid"), fam, b2, geno)

keep = 40
g = []
for gj in geno:
    b = bytearray((keep + 3) // 4)
    for k in range(keep):
        set_code(b, k, (gj[k >> 2] >> ((k & 3) * 2)) & 3)
    g.append(b)
write_panel(os.path.join(out, "panel_small"), fam[:keep], bim, g)

f2 = []
for k, line in enumerate(fam):
    v = line.split()
    v[4] = str([1, 2, 0][k % 3])
    f2.append(" ".join(v))
write_panel(os.path.join(out, "panel_chrx"), f2, [["23"] + v[1:] if v[0] == "2" else v for v in bim], geno)
write_panel(os.path.join(out, "panel_chr24"), fam, [["24"] + v[1:] if v[0] == "2" else v for v in bim], geno)

b2 = [list(v) for v in bim]
for j in range(M):
    if j % 3 == 1:
        b2[j][4], b2[j][5] = b2[j][4].lower(), b2[j][5].lower()
    if j % 40 == 13:
        b2[j][5] = b2[j][4]
write_panel(os.path.join(out, "panel_alleles"), fam, b2, geno)

b2 = [list(v) for v in bim]
for j in range(M - 30, M):
    b2[j][0] = "X"
write_panel(os.path.join(out, "panel_badchr"), fam, b2, geno)
print(f"test data written to {out}: {M} variants, {N_PANEL} samples, {len(rows)} summary-statistic rows, lead {lead}")
