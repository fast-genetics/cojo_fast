#!/usr/bin/env python3
"""Run COJO jobs with stock GCTA, with the reference program or with cojo_fast, and keep a
digest of every output file.

  run_jobs.py --jobs JOBS.tsv --tool NAME --bin PATH --panels DIR --out DIR --tmp DIR
              [--chunk K --nchunks N] [--timeout SEC] [--max-seconds SEC] [--keep DIR]

JOBS.tsv (tab separated, with header): job_id, panel, chr, start, end, table, fmt, gene, opts,
edge.
  panel  name of a per-chromosome panel in --panels (<panel>_chr<chr>.bed/.bim/.fam and
         <panel>_chr<chr>.variants.tsv.gz), or the full prefix of a fileset if it has a "/"
  table  tabix-indexed summary statistics; fmt = gwas | gtex; gene = molecular trait (gtex)
  opts   GCTA options without --bfile, --cojo-file and --out. Placeholders:
           {COND1} {COND2} {COND3}  file with the 1, 2, 3 strongest SNPs at least 100 kb apart
           {CONDLD}                 file with the 2 strongest SNPs whatever their distance
           {TOP20}                  file with the 20 strongest SNPs at least 50 kb apart
           {TOPANY10}               file with the 10 strongest SNPs whatever their distance
           {EVERY2}                 file with every second SNP that is in the panel
           {LEAD}                   name of the strongest SNP;  {MID}  middle of the region (bp)
           {KEEP} {REMOVE}          sample lists <panel>.keep.txt / <panel>.remove.txt in --panels
  edge   name of a change made to the input before the run (see EDGES), or empty

The .ma file is built by make_ma.py, the same way for every tool. Every job runs in the
directory --tmp with fixed file names, so no file name differs between tools. Results are
appended, job by job, to <out>/<tool>.<chunk>.tsv (one row per job: status, time, md5 of each
output file) and <out>/<tool>.<chunk>.small.txt (the .jma.cojo and .ldr.cojo files and the
selection trace as text). A rerun skips the jobs that are already in the result file.
"""
import argparse
import glob
import gzip
import hashlib
import os
import pickle
import random
import shlex
import subprocess
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import make_ma  # noqa: E402

EXTS = ["jma.cojo", "ldr.cojo", "cma.cojo", "given.cojo", "badsnps", "freq.badsnps"]


def md5(data):
    return hashlib.md5(data).hexdigest()


def zscore(r):
    try:
        b, se = float(r[4]), float(r[5])
        return abs(b / se) if se > 0 else 0.0
    except ValueError:
        return 0.0


def pos_of(name):
    try:
        return int(name.split(":")[1])
    except (IndexError, ValueError):
        return None


def strongest(rows, in_panel, k, min_dist):
    """Names of the k rows with the largest |z| that are panel variants, at least min_dist apart."""
    cand = sorted((i for i in range(len(rows)) if rows[i][0] in in_panel), key=lambda i: (-zscore(rows[i]), i))
    out, seen = [], set()
    for i in cand:
        name = rows[i][0]
        if name in seen:
            continue
        p = pos_of(name)
        if min_dist > 0 and p is not None and any(abs(p - q) < min_dist for q in (pos_of(o) for o in out) if q is not None):
            continue
        out.append(name)
        seen.add(name)
        if len(out) == k:
            break
    return out


# ---- changes to the input (edge cases) -------------------------------------------------

def flip_sign(s):
    return s[1:] if s.startswith("-") else "-" + s


def e_dup_rows(rows, rng, lead):
    out = []
    for r in rows:
        out.append(r)
        if rng.random() < 0.03:
            out.append(list(r))
    for r in rows:
        if r[0] == lead:
            c = list(r)
            c[4] = repr(float(c[4]) * 0.5)
            out.append(c)
            break
    return out


def e_dup_lead_first(rows, rng, lead):
    out = []
    for r in rows:
        if r[0] == lead and not any(o[0] == lead for o in out):
            c = list(r)
            c[4] = repr(float(c[4]) * 0.1)
            out.append(c)
        out.append(r)
    return out


def e_allele_bad(rows, rng, lead):
    for r in rows:
        if rng.random() < 0.03:
            r[1] = next(a for a in "ACGT" if a not in (r[1].upper(), r[2].upper()))
    return rows


def e_allele_swap(rows, rng, lead):
    for r in rows:
        if rng.random() < 0.2:
            try:
                f = repr(1.0 - float(r[3]))
            except ValueError:
                continue
            r[1], r[2], r[3], r[4] = r[2], r[1], f, flip_sign(r[4])
    return rows


def e_lower(rows, rng, lead):
    for r in rows:
        r[1], r[2] = r[1].lower(), r[2].lower()
    return rows


def e_na_mix(rows, rng, lead):
    for r in rows:
        if rng.random() < 0.02:
            r[rng.choice([4, 5, 6, 7])] = rng.choice(["NA", "."])
    return rows


def e_se_zero(rows, rng, lead):
    for i in rng.sample(range(len(rows)), min(10, len(rows))):
        rows[i][5] = "0"
    return rows


def e_se_zero_point(rows, rng, lead):
    for i in rng.sample(range(len(rows)), min(3, len(rows))):
        rows[i][5] = "0.0"
    return rows


def e_freq_edge(rows, rng, lead):
    vals = ["0", "1", "NA", "0.5", "1e-5", "0.99999"]
    for k, i in enumerate(rng.sample(range(len(rows)), min(18, len(rows)))):
        rows[i][3] = vals[k % len(vals)]
    return rows


def e_n_small(rows, rng, lead):
    rows[len(rows) // 2][7] = "5"
    return rows


def e_n_vary(rows, rng, lead):
    for r in rows:
        try:
            r[7] = repr(float(r[7]) * rng.uniform(0.2, 1.0))
        except ValueError:
            pass
    return rows


def tiny(k):
    def f(rows, rng, lead, in_panel=None):
        keep = set(strongest(rows, in_panel, k, 0))
        return [r for r in rows if r[0] in keep]
    f.needs_panel = True
    return f


def e_huge_z(rows, rng, lead):
    idx = [i for i, r in enumerate(rows) if r[0] == lead]
    if idx:
        for i in range(max(0, idx[0] - 20), min(len(rows), idx[0] + 21)):
            try:
                rows[i][4] = repr(float(rows[i][4]) * 50)
            except ValueError:
                pass
    return rows


def e_notation(rows, rng, lead):
    for r in rows:
        try:
            r[4] = f"{float(r[4]):.6e}"
            r[5] = "+" + r[5]
            r[3] = f"{float(r[3]):.4E}"
        except ValueError:
            pass
    return rows


def e_extra_cols(rows, rng, lead):
    for r in rows:
        r.extend(["extra", "1.5"])
    return rows


EDGES = {
    "dup_rows": e_dup_rows,
    "dup_lead_first": e_dup_lead_first,
    "allele_bad": e_allele_bad,
    "allele_swap": e_allele_swap,
    "lower": e_lower,
    "na_mix": e_na_mix,
    "se_zero": e_se_zero,
    "se_zero_point": e_se_zero_point,
    "freq_edge": e_freq_edge,
    "n_small": e_n_small,
    "n_vary": e_n_vary,
    "tiny1": tiny(1),
    "tiny2": tiny(2),
    "tiny3": tiny(3),
    "tiny5": tiny(5),
    "tiny10": tiny(10),
    "huge_z": e_huge_z,
    "notation": e_notation,
    "extra_cols": e_extra_cols,
    # these only change how the file is written
    "crlf": None,
    "no_final_newline": None,
    "blank_line_mid": None,
    "blank_lines_end": None,
    "short_header": None,
    "space_sep": None,
}


def write_ma(path, rows, edge):
    header = "SNP\tA1\tA2\tfreq\tb\tse\tp\tN"
    if edge == "extra_cols":
        header += "\tx1\tx2"
    if edge == "short_header":
        header = "SNP\tA1\tA2\tfreq\tb\tse"
    lines = ["\t".join(r) for r in rows]
    if edge == "space_sep":
        header = header.replace("\t", " ")
        lines = ["  " + " ".join(r) + " " for r in rows]
    if edge == "blank_line_mid" and len(lines) > 2:
        lines.insert(len(lines) // 2, "")
    nl = "\r\n" if edge == "crlf" else "\n"
    text = header + nl + nl.join(lines)
    if edge != "no_final_newline":
        text += nl
    if edge == "blank_lines_end":
        text += nl + nl
    data = text.encode()
    with open(path, "wb") as o:
        o.write(data)
    return data


def write_list(path, names):
    with open(path, "w") as o:
        for n in names:
            o.write(n + "\n")


def set_aside(path):
    """Move an output of the previous job out of the way (nothing is deleted)."""
    if os.path.exists(path):
        os.replace(path, path + ".prev")


def read_region(cache_dir, variants, table, fmt, chrom, start, end, gene):
    """The rows of a region as make_ma reads them, the number matched to the panel and the names
    of the panel's variants in the region. Reading the tables is the slow part of a job when
    they are on a network share, and the option sets and tools of one region all need the same
    rows, so the result is kept in cache_dir (one compressed file per region and panel)."""
    path = None
    if cache_dir:
        key = "\t".join(str(x) for x in (os.path.basename(variants), os.path.basename(table), fmt, chrom, start, end, gene))
        path = os.path.join(cache_dir, hashlib.md5(key.encode()).hexdigest() + ".pkl.gz")
        try:
            with gzip.open(path, "rb") as f:
                saved = pickle.load(f)
            if saved[0] == key:
                return saved[1], saved[2], saved[3]
        except (OSError, EOFError, pickle.UnpicklingError):
            pass
    rows, n_match = make_ma.ma_rows(variants, table, fmt, chrom, start, end, gene)
    in_panel = set(make_ma.panel_ids(variants, chrom, start, end).values())
    if path:
        tmp = f"{path}.{os.getpid()}.tmp"
        try:
            with gzip.open(tmp, "wb", compresslevel=1) as f:
                pickle.dump((key, rows, n_match, in_panel), f, protocol=4)
            os.replace(tmp, path)
        except OSError:
            pass
    return rows, n_match, in_panel


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", required=True)
    ap.add_argument("--tool", required=True, help="label of the tool, e.g. stock, oracle, cojo_fast")
    ap.add_argument("--bin", required=True)
    ap.add_argument("--panels", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--tmp", required=True)
    ap.add_argument("--chunk", type=int, default=0)
    ap.add_argument("--nchunks", type=int, default=1)
    ap.add_argument("--timeout", type=float, default=900)
    ap.add_argument("--max-seconds", type=float, default=1e12, help="stop taking new jobs after this long")
    ap.add_argument("--keep", default=None, help="copy the input and every output of each job to this directory")
    ap.add_argument("--extra", default="", help="options added to every run, e.g. '--precision 17'")
    ap.add_argument("--tabix", default="tabix")
    ap.add_argument("--prep-cache", default=None, help="directory that keeps what was read from the tables per region, so that the jobs and tools on one region read it once (default: prep_cache beside --out; 'none' turns it off)")
    ap.add_argument("--suffix", default="", help="added to the name of the result file, so that a second worker on the same chunk writes its own file")
    ap.add_argument("--reverse", action="store_true", help="take the jobs from the end of the list (a second worker on the same chunk)")
    a = ap.parse_args()
    make_ma.TABIX = a.tabix
    t_start = time.time()
    os.makedirs(a.out, exist_ok=True)
    os.makedirs(a.tmp, exist_ok=True)
    res_path = os.path.join(a.out, f"{a.tool}.{a.chunk:04d}{a.suffix}.tsv")
    small_path = os.path.join(a.out, f"{a.tool}.{a.chunk:04d}{a.suffix}.small.txt")
    cols = ["job_id", "status", "exit", "seconds", "cpu_seconds", "prep_seconds", "host", "ma_md5", "ma_rows", "ma_matched", "n_selected"] + [e.replace(".", "_") + "_md5" for e in EXTS] + ["cma_head_md5", "trace_md5", "message"]
    # Jobs that are done: those in any result file of this tool in the output directory, read
    # again before every job, so that several workers can share a job list (each writes its
    # own file; see --suffix and --reverse).
    seen = {}

    def done_jobs():
        for path in glob.glob(os.path.join(a.out, f"{a.tool}.[0-9]*.tsv")):
            try:
                size = os.path.getsize(path)
                if seen.get(path, (None,))[0] != size:
                    with open(path) as f:
                        seen[path] = (size, {line.split("\t", 1)[0] for line in f})
            except OSError:
                pass
        return set().union(*[v[1] for v in seen.values()]) if seen else set()

    if not os.path.exists(res_path):
        with open(res_path, "w") as f:
            f.write("\t".join(cols) + "\n")
    else:
        # a file started by an older version of this script has other columns: rows of two
        # layouts under one header cannot be compared, so stop instead of appending
        with open(res_path) as f:
            have = f.readline()
        want = "\t".join(cols) + "\n"
        if have != want:
            sys.exit(f"{res_path} was written with other columns; give this worker another --suffix")
    with open(a.jobs) as f:
        head = f.readline().rstrip("\n").split("\t")
        jobs = [dict(zip(head, line.rstrip("\n").split("\t"))) for line in f]
    host = os.uname().nodename
    env = dict(os.environ)
    env["COJO_ORACLE_TRACE"] = "1"
    env.pop("OMP_NUM_THREADS", None)
    order = [(i, job) for i, job in enumerate(jobs) if i % a.nchunks == a.chunk]
    if a.reverse:
        order.reverse()
    cache_dir = None if a.prep_cache == "none" else (a.prep_cache or os.path.join(os.path.dirname(os.path.abspath(a.out)), "prep_cache"))
    if cache_dir:
        os.makedirs(cache_dir, exist_ok=True)
    for i, job in order:
        if job["job_id"] in done_jobs():
            continue
        if time.time() - t_start > a.max_seconds:
            print("time budget used up; stopping before job", job["job_id"])
            break
        t0 = time.time()
        rec = {c: "-" for c in cols}
        rec.update(job_id=job["job_id"], host=host)
        try:
            panel, chrom = job["panel"], job["chr"]
            if "/" in panel:
                bfile, variants = panel, panel + ".variants.tsv.gz"
            else:
                bfile = os.path.join(a.panels, f"{panel}_chr{chrom}")
                variants = bfile + ".variants.tsv.gz"
            rows, n_match, in_panel = read_region(cache_dir, variants, job["table"], job["fmt"], chrom, int(job["start"]), int(job["end"]), job["gene"] or None)
            rng = random.Random(job["job_id"])
            lead = (strongest(rows, in_panel, 1, 0) or [""])[0]
            edge = job.get("edge", "")
            if edge:
                fn = EDGES[edge]
                if fn is not None and rows:
                    rows = fn(rows, rng, lead, in_panel) if getattr(fn, "needs_panel", False) else fn(rows, rng, lead)
            ma_path = os.path.join(a.tmp, "run.ma")
            data = write_ma(ma_path, rows, edge)
            rec.update(ma_md5=md5(data), ma_rows=len(rows), ma_matched=n_match)
            opts = job["opts"]
            lists = {
                "{COND1}": lambda: strongest(rows, in_panel, 1, 100000),
                "{COND2}": lambda: strongest(rows, in_panel, 2, 100000),
                "{COND3}": lambda: strongest(rows, in_panel, 3, 100000),
                "{CONDLD}": lambda: strongest(rows, in_panel, 2, 0),
                "{TOP20}": lambda: strongest(rows, in_panel, 20, 50000),
                "{TOPANY10}": lambda: strongest(rows, in_panel, 10, 0),
                "{EVERY2}": lambda: [r[0] for r in rows if r[0] in in_panel][::2],
            }
            for key, fn in lists.items():
                if key in opts:
                    p = os.path.join(a.tmp, "list" + key.strip("{}") + ".txt")
                    write_list(p, fn())
                    opts = opts.replace(key, os.path.basename(p))
            opts = opts.replace("{LEAD}", lead or "none").replace("{MID}", str((int(job["start"]) + int(job["end"])) // 2))
            if "/" not in panel:
                opts = opts.replace("{KEEP}", os.path.join(a.panels, panel + ".keep.txt")).replace("{REMOVE}", os.path.join(a.panels, panel + ".remove.txt"))
            for e in EXTS + ["log"]:
                set_aside(os.path.join(a.tmp, "run." + e))
            cmd = [a.bin, "--bfile", bfile, "--cojo-file", "run.ma", "--out", "run"] + shlex.split(opts) + shlex.split(a.extra)
            rec["prep_seconds"] = f"{time.time() - t0:.2f}"
            t1 = time.time()
            c1 = os.times()
            try:
                p = subprocess.run(cmd, cwd=a.tmp, env=env, capture_output=True, timeout=a.timeout)
                rec["exit"] = p.returncode
                out_txt, err_txt = p.stdout.decode(errors="replace"), p.stderr.decode(errors="replace")
                rec["status"] = "ok" if p.returncode == 0 else "error"
            except subprocess.TimeoutExpired:
                rec["status"], out_txt, err_txt = "timeout", "", ""
            rec["seconds"] = f"{time.time() - t1:.3f}"
            c2 = os.times()  # CPU time of the run: user plus system time of the child process
            rec["cpu_seconds"] = f"{c2.children_user - c1.children_user + c2.children_system - c1.children_system:.3f}"
            msg = [l for l in (out_txt + "\n" + err_txt).splitlines() if l.startswith("Error")]
            if msg:
                rec["message"] = msg[0][:300].replace("\t", " ")
            trace = "\n".join(l for l in err_txt.splitlines() if l.split("\t")[0] in ("ENTER", "COLLINEAR", "REMOVE"))
            if rec["status"] != "timeout":
                rec["trace_md5"] = md5(trace.encode())
            small = []
            for e in EXTS:
                path = os.path.join(a.tmp, "run." + e)
                if rec["status"] != "timeout" and os.path.exists(path):
                    with open(path, "rb") as f:
                        d = f.read()
                    rec[e.replace(".", "_") + "_md5"] = md5(d)
                    if e == "jma.cojo":
                        rec["n_selected"] = d.count(b"\n") - 1
                    if e in ("jma.cojo", "ldr.cojo"):
                        small.append((e, d.decode(errors="replace")))
                    if e == "cma.cojo":
                        # the columns that do not depend on the conditional results
                        rec["cma_head_md5"] = md5(b"\n".join(b"\t".join(l.split(b"\t")[:10]) for l in d.split(b"\n")))
                    if a.keep:
                        os.makedirs(a.keep, exist_ok=True)
                        with open(os.path.join(a.keep, f"{job['job_id']}.{a.tool}.{e}"), "wb") as f:
                            f.write(d)
            if trace:
                small.append(("trace", trace + "\n"))
            if a.keep:
                with open(os.path.join(a.keep, f"{job['job_id']}.ma"), "wb") as f:
                    f.write(data)
                with open(os.path.join(a.keep, f"{job['job_id']}.{a.tool}.stdout"), "w") as f:
                    f.write(" ".join(cmd) + "\n" + out_txt + "\n--- stderr ---\n" + err_txt)
            with open(small_path, "a") as f:
                for e, text in small:
                    f.write(f"@@\t{job['job_id']}\t{e}\t{len(text)}\n{text}")
        except Exception as ex:  # a job that cannot be prepared is recorded, not fatal
            rec["status"] = "prep_failed"
            rec["message"] = (type(ex).__name__ + ": " + str(ex))[:300].replace("\t", " ").replace("\n", " ")
        with open(res_path, "a") as f:
            f.write("\t".join(str(rec[c]) for c in cols) + "\n")
    print("RUN_JOBS_DONE", a.tool, a.chunk)


if __name__ == "__main__":
    main()
