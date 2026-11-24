#!/usr/bin/env python3
"""Time stock GCTA and cojo_fast on the same jobs, one after the other on the same machine.

  benchmark.py --jobs JOBS.tsv --panels DIR --out RESULT.tsv --tmp DIR
               --tool NAME=BINARY[,EXTRA OPTIONS] [--tool ...] [--repeat N] [--timeout SEC]

JOBS.tsv is a job list of the validation (see run_jobs.py); an optional column `bfile` names
the fileset to run on when it is not the per-chromosome panel (the .ma file is still built
with the per-chromosome panel's variant names, which are the same). Every job is prepared
once and then run with every tool, `--repeat` times, through /usr/bin/time. RESULT.tsv gets
one row per run: wall, user and system time, peak memory, exit status, and the MD5 of the
.jma.cojo file so that the runs can be seen to agree.
"""
import argparse
import hashlib
import os
import shlex
import subprocess
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import make_ma  # noqa: E402
import run_jobs  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", required=True)
    ap.add_argument("--panels", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--tmp", required=True)
    ap.add_argument("--tool", action="append", required=True)
    ap.add_argument("--repeat", type=int, default=1)
    ap.add_argument("--timeout", type=float, default=36000)
    ap.add_argument("--tabix", default="tabix")
    a = ap.parse_args()
    make_ma.TABIX = a.tabix
    os.makedirs(a.tmp, exist_ok=True)
    tools = []
    for t in a.tool:
        name, rest = t.split("=", 1)
        binary, _, extra = rest.partition(",")
        tools.append((name, binary, extra))
    with open(a.jobs) as f:
        head = f.readline().rstrip("\n").split("\t")
        jobs = [dict(zip(head, line.rstrip("\n").split("\t"))) for line in f]
    done = set()
    if os.path.exists(a.out):
        with open(a.out) as f:
            for line in f:
                v = line.split("\t")
                done.add((v[0], v[1], v[2]))
    else:
        with open(a.out, "w") as f:
            f.write("job_id\ttool\trepeat\thost\tma_rows\tma_matched\twall_s\tuser_s\tsys_s\tmax_rss_mb\texit\tn_selected\tjma_md5\n")
    host = os.uname().nodename
    env = dict(os.environ)
    env.pop("OMP_NUM_THREADS", None)
    for job in jobs:
        todo = [(t, r) for t in tools for r in range(a.repeat) if (job["job_id"], t[0], str(r)) not in done]
        if not todo:
            continue
        panel, chrom = job["panel"], job["chr"]
        per_chr = os.path.join(a.panels, f"{panel}_chr{chrom}")
        variants = per_chr + ".variants.tsv.gz"
        bfile = job.get("bfile") or per_chr
        rows, n_match = make_ma.ma_rows(variants, job["table"], job["fmt"], chrom, int(job["start"]), int(job["end"]), job["gene"] or None)
        run_jobs.write_ma(os.path.join(a.tmp, "run.ma"), rows, "")
        opts = job["opts"].replace("{MID}", str((int(job["start"]) + int(job["end"])) // 2))
        for (name, binary, extra), rep in todo:
            for e in run_jobs.EXTS + ["log"]:
                run_jobs.set_aside(os.path.join(a.tmp, "run." + e))
            cmd = ["/usr/bin/time", "-f", "%e %U %S %M", "-o", "time.txt", binary, "--bfile", bfile, "--cojo-file", "run.ma", "--out", "run"] + shlex.split(opts) + shlex.split(extra)
            t0 = time.time()
            try:
                p = subprocess.run(cmd, cwd=a.tmp, env=env, capture_output=True, timeout=a.timeout)
                code = p.returncode
            except subprocess.TimeoutExpired:
                code = "timeout"
            wall = time.time() - t0
            user = sys_t = rss = "-"
            try:
                with open(os.path.join(a.tmp, "time.txt")) as f:
                    v = f.read().split("\n")[-2].split()
                user, sys_t, rss = v[1], v[2], f"{int(v[3]) / 1024:.0f}"
            except (OSError, IndexError, ValueError):
                pass
            n_sel = md5 = "-"
            jma = os.path.join(a.tmp, "run.jma.cojo")
            if code == 0 and os.path.exists(jma):
                d = open(jma, "rb").read()
                n_sel, md5 = d.count(b"\n") - 1, hashlib.md5(d).hexdigest()
            with open(a.out, "a") as f:
                f.write("\t".join(str(x) for x in (job["job_id"], name, rep, host, len(rows), n_match, f"{wall:.3f}", user, sys_t, rss, code, n_sel, md5)) + "\n")
    print("BENCHMARK_DONE")


if __name__ == "__main__":
    main()
