"""Prepare in an empty directory with toy.{bed,bim,fam} and the simulate.py outputs."""
import random
import math
import json
from pathlib import Path as P
import numpy as np
import pysam

rng = random.Random(771392)
header = "SNP A1 A2 freq b se p N\n"


def write(name, rows):
    P(name).write_text(header + "".join(" ".join(row) + "\n" for row in rows))


def table(i):
    return [l.split() for l in P(f"sim.trait{i}.sumstats.tsv").read_text().splitlines()[1:]]


def convert(rows):
    return [[r[j] for j in (8, 2, 3, 6, 4, 5, 7, 9)] for r in rows]


base = convert(table(1))
write("first.ma", base)
write("second.ma", convert(table(2)))
P("given").write_text("s153\ns212\n")
P("pair").write_text("s4\ns26\ns125\ns235\n")
P("unknown").write_text("absent\n")
P("filter").write_text("".join("s%d\n" % i for i in range(2, 245, 3)))
P("people").write_text("".join(" ".join(l.split()[:2])+"\n"
                                for l in P("sim.fam").read_text().splitlines()[::5]))
for variant in ("reverse", "swap", "missing", "dot", "missing_b", "absent", "duplicate",
                "zero", "extreme", "quiet", "mismatch", "bad_freq", "cut", "nonnumeric"):
    rows = [r.copy() for r in base]
    if variant == "reverse":
        rows.reverse()
    elif variant == "swap":
        for r in rows[::2]:
            r[1], r[2] = r[2], r[1]
            r[3], r[4] = str(1-float(r[3])), str(-float(r[4]))
    elif variant in ("missing", "dot"):
        rows[152][6] = "NA" if variant == "missing" else "."
    elif variant == "missing_b":
        rows[152][4] = "NA"
    elif variant == "absent":
        for r in rows:
            r[0] = "x"+r[0]
    elif variant == "duplicate":
        rows.insert(5, rows[152].copy())
        rows[5][4] = "-0.21"
    elif variant == "zero":
        rows[152][5] = "0"
    elif variant == "extreme":
        for i, b in [(5, "2.1"), (102, "-2.5"), (184, "2.9")]:
            rows[i][4:7] = [b, "0.04", "1e-500"]
    elif variant == "quiet":
        for r in rows:
            r[4:7] = ["0.00001", "0.05", "0.99984"]
    elif variant == "mismatch":
        rows[152][1:3] = ["T", "G"]
    elif variant == "bad_freq":
        rows[152][3] = "0.95"
    elif variant == "cut":
        rows[-1] = rows[-1][:4]
    elif variant == "nonnumeric":
        rows[152][5] = "oops"
    write(variant + ".ma", rows)
for ext in ("bed", "bim", "fam"):
    data = P("sim."+ext).read_bytes()
    P("short."+ext).write_bytes(data[:-109] if ext == "bed" else data)
    P("dup."+ext).write_bytes(data.replace(b"\ts154\t", b"\ts153\t") if ext == "bim" else data)
    if ext == "bim":
        P("reorder.bim").write_bytes(data)

# Permute whole groups of four people, keeping the final partial byte in place.
fam = P("sim.fam").read_bytes().splitlines(keepends=True)
P("reorder.fam").write_bytes(b"".join(fam[424:848]+fam[:424]+fam[848:]))
bed = P("sim.bed").read_bytes()
P("reorder.bed").write_bytes(bed[:3]+b"".join(
    bed[i+106:i+212]+bed[i:i+106]+bed[i+212:i+213] for i in range(3, len(bed), 213)))

# Estimate frequencies directly from PLINK genotypes and simulate effects on the public panel.
a = np.fromfile("toy.bed", dtype="u1", offset=3).reshape(-1, 125)
x = np.array([2, np.nan, 1, 0])[(a[:, :, None] >> (2*np.arange(4))) & 3].reshape(-1, 500)
public = []
for line, p in zip(P("toy.bim").read_text().splitlines(), np.nanmean(x, axis=1)/2):
    ch, s, _, bp, aa, bb = line.split()
    z = rng.gauss(0, 2)
    public.append([s, aa, bb, "%.8g"%p, "%.8g"%(z*.025), ".025",
                   "%.8g"%math.erfc(abs(z)/math.sqrt(2)), "5000"])
write("panel.ma", public)

calls = {}
select = "--cojo-slct"
top = "--cojo-top-SNPs 4"
joint = "--cojo-joint"
cond = "--cojo-cond given"


def add(name, options, ma="first", panel="sim"):
    calls[name] = f"--bfile {panel} --cojo-file {ma}.ma {options} --out out/{name}".split()


add("select", select)
add("top", top)
add("joint", joint)
add("condition", cond)
add("chain_joint", joint+" --extract selected")
add("chain_cond", "--cojo-cond selected")
add("absent_chr", select+" --chr 4")
add("absent_given", "--cojo-cond unknown")
add("absent_extract", joint+" --extract unknown")
add("subset", joint+" --extract pair")
add("short_bed", select, panel="short")
add("dup_name", select, panel="dup")
add("samples", top, panel="reorder")
add("invalid_p", select+" --cojo-p 1.5")
for v in ("reverse", "swap", "missing", "dot", "missing_b", "absent", "duplicate",
          "zero", "extreme", "quiet", "mismatch", "bad_freq", "cut", "nonnumeric"):
    for suffix, opt in (("s", select), ("c", cond), ("t", "--cojo-top-SNPs 2")):
        add(v+"_"+suffix, opt, v)
opts = ["--cojo-p 0.001", "--cojo-wind 21", "--cojo-collinear 0.43", "--diff-freq 0.04",
        "--extract filter", "--chr 1", "--exclude filter", "--keep people", "--remove people",
        "--maf 0.17", "--cojo-gc", "--cojo-gc 1.15", "--thread-num 2"]
for i, opt in enumerate(opts):
    add(f"single{i:02}", select+" "+opt)
for i in range(125):
    method = rng.choice([select, top, cond, joint])
    extra = rng.sample([o for o in opts if method == select or not o.startswith("--cojo-p")],
                       rng.randint(2, 5))
    unique = {}
    for option in extra:
        key = option.split()[0].replace("--remove", "--keep").replace("--exclude", "--extract")
        unique[key] = option
    add(f"mix{i:03}", " ".join([method]+list(unique.values())), rng.choice(["first", "second", "swap"]))
for ch in range(1, 6):
    add(f"chr{ch}", f"--cojo-top-SNPs 30 --chr {ch} --maf 0.06", "panel", "toy")
groups = [[l.split()[1] for l in P("toy.bim").read_text().splitlines()
           if int(l.split()[0]) == ch] for ch in range(1, 6)]
for i in range(120):
    n = rng.randint(215, 265)
    chosen = [s for group in groups for s in rng.sample(group, n)]
    P(f"list{i:03}").write_text("\n".join(chosen)+"\n")
    wind = rng.randint(1, 10)
    col = rng.uniform(.82, .98)
    add(f"wide{i:03}", f"--cojo-cond list{i:03} --cojo-wind {wind} --cojo-collinear {col:.5f}",
        "panel", "toy")

# Independent conversion of inclusive SSF intervals for the oracle.
pysam.tabix_index("sim.trait2.sumstats.tsv", seq_col=0, start_col=1, end_col=1,
                  line_skip=1, keep_original=True, force=True)
batches = {}
for kind in ("ma", "window"):
    jobs = ["job_id\tma\toptions" if kind == "ma" else "job_id\tchr\tstart\tend\toptions"]
    names = []
    for i in range(6):
        name = kind+str(i)
        names.append(name)
        opt = [select, top, cond, select+" --cojo-p 0.0001", joint+" --extract pair", top][i]
        if kind == "ma":
            ma = ["first", "reverse", "second", "missing", "swap", "absent"][i]
            fields = ma+".ma"
        else:
            lo, hi = 1+i*4070*10, 993081-i*4070*6
            ma = name
            write(name+".ma", convert([r for r in table(2) if lo <= int(r[1]) <= hi]))
            fields = f"1\t{lo}\t{hi}"
        jobs.append(f"{name}\t{fields}\t{opt}")
        add(name, opt, ma)
    P(kind+".tsv").write_text("\n".join(jobs)+"\n")
    command = f"batch --bfile sim --jobs {kind}.tsv --out out/{kind} --stock-files out/{kind}_files --threads 1 --cma --ldr"
    if kind == "window":
        command += " --sumstats sim.trait2.sumstats.tsv.gz --format gwas-ssf"
    batches[kind] = [command.split(), names]
P("plan.json").write_text(json.dumps(dict(calls=calls, batches=batches), indent=1)+"\n")

