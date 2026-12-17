"""Freeze or verify in the reference directory. Run each port binary just once per mode."""
import csv
import gzip
from hashlib import sha256
import json
import os
from pathlib import Path as P
import re
import shutil
import subprocess
import sys

here = P(__file__).resolve().parent
manifest = here/"manifest.json"
streams = {".log", ".stdout", ".stderr"}
scripts = ["generate.py", "reference.py", "compare.py", "prepare.sh", "simulate.py", "unstable.tar.xz"]


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def clean(b):
    return re.sub(rb"^(?:Analysis started at |Analysis finished at |Hostname: |Overall computational time: ).*\n", b"", b, flags=re.M)


def files(prefix):
    return {p.name[len(prefix.name):]: p.read_bytes() for p in
            sorted(prefix.parent.glob(prefix.name+".*")) if p.is_file()}


def delta(a, b):
    if a is None:
        return "extra"
    if b is None:
        return "absent"
    if a == b:
        return ""
    i = next((i for i, (x, y) in enumerate(zip(a, b)) if x != y), min(len(a), len(b)))
    return f"byte {i+1} line {a[:i].count(bytes([10]))+1} {a[i:i+12]!r} -> {b[i:i+12]!r}"


def changes(a, b):
    return {k: delta(a.get(k), b.get(k)) for k in sorted(a.keys() | b.keys()) if a.get(k) != b.get(k)}


def diagnostics(expected, got):
    text = expected[".stdout"]
    actual = b"\n".join(got.get(s, b"") for s in sorted(streams))
    missing = []
    for line in text.splitlines():
        if line.startswith(b"Warning:") and line not in actual:
            missing.append(line.decode())
    if b"Error:" in text:
        err = text.split(b"Error:", 1)[1].split(b"An error occurs")[0].strip()
        for line in err.splitlines():
            if line.strip() and line.strip() not in actual:
                missing.append(line.decode())
    return missing


def compare(expected, got):
    diff = changes(expected, got)
    return dict(data={k: v for k, v in diff.items() if k not in streams},
                streams={k: v for k, v in diff.items() if k in streams},
                missing=diagnostics(expected, got))


def collect():
    plan = json.loads(P("plan.json").read_text())
    for n in plan["calls"]:
        assert P("out", n+".exit").read_text() in ("0", "1")
    return dict(plan=plan, scripts={n: digest(here/n) for n in scripts},
                inputs={p.name: digest(p) for p in sorted(P(".").iterdir()) if p.is_file()},
                answers={str(p): digest(p) for p in sorted(P("out").glob("*"))},
                unstable={p.name: digest(p) for p in sorted(P("repeats").glob("*"))})


def check():
    frozen = json.loads(manifest.read_text())
    current = collect()
    for key in frozen:
        if frozen[key] != current[key]:
            raise ValueError((key, [n for n in frozen[key].keys() | current[key].keys()
                                    if frozen[key].get(n) != current[key].get(n)]))
    expected = files(P("out/select"))
    copy = expected.copy()
    result = bytearray(copy[".jma.cojo"])
    result[71] ^= 1
    copy[".jma.cojo"] = bytes(result)
    assert compare(expected, copy)["data"][".jma.cojo"].startswith("byte 72 ")
    assert delta(b"", None) and delta(None, b"")
    print("Verified", digest(manifest), "and detected a one-byte change at byte 72", flush=True)
    return frozen


def run(binary, args, cwd, name, exact):
    cmd = [binary, *args] + (["--exact"] if exact else [])
    r = subprocess.run(cmd, cwd=cwd, capture_output=True)
    for ext, data in ((".stdout", r.stdout), (".stderr", r.stderr), (".exit", str(r.returncode).encode())):
        (cwd/"out"/(name+ext)).write_bytes(clean(data))
    log = cwd/"out"/(name+".log")
    if log.exists():
        log.write_bytes(clean(log.read_bytes()))


def batch(cwd, group, names):
    prefix = cwd/"out"/group
    jp = prefix.with_suffix(".jobs.tsv")
    rows = list(csv.DictReader(jp.open(), delimiter="\t")) if jp.exists() else []
    by_id = {r["job_id"]: r for r in rows}
    want_exit = int(any(P("out", n+".exit").read_text() == "1" for n in names))
    actual_exit = prefix.with_suffix(".exit").read_text()
    info = dict(exit=actual_exit, expected_exit=want_exit,
                jobs=[r["job_id"] for r in rows], expected_jobs=names, tables={})
    for ext, original in [(".jma.tsv", ".jma.cojo"), (".cma.tsv.gz", ".cma.cojo"),
                          (".ldr.tsv", ".ldr.cojo")]:
        path = prefix.with_suffix(ext)
        if not path.exists():
            info["tables"][ext] = "absent"
            continue
        b = gzip.decompress(path.read_bytes()) if ext.endswith(".gz") else path.read_bytes()
        # Compare job-prefixed rows, flagging any format differences for inspection.
        target = []
        for n in names:
            ref = P("out", n+original)
            if ref.exists():
                target.extend(n.encode()+b"\t"+l for l in ref.read_bytes().splitlines(keepends=True)[1:])
        info["tables"][ext] = delta(b"".join(target), b"".join(b.splitlines(keepends=True)[1:]))
    for n in names:
        row = by_id.get(n, {})
        base = cwd/"out"/(group+"_files")/n
        base.parent.mkdir(exist_ok=True)
        base.with_suffix(".exit").write_text({"ok": "0", "error": "1"}.get(row.get("status"), "missing"))
        base.with_suffix(".stdout").write_text(row.get("message", ""))
        base.with_suffix(".stderr").write_bytes(b"")
    return info


def replay(binary, destination, previous=None):
    frozen = check()
    checksum = digest(binary)
    destination.mkdir()
    plan = frozen["plan"]
    paths = {n: P("out")/n for n in plan["calls"]}
    for g, (_, names) in plan["batches"].items():
        for n in names:
            paths[n] = P("out")/(g+"_files")/n
    report = dict(binary=checksum, manifest=digest(manifest))
    for mode in ("exact", "default"):
        cwd = destination/mode
        (cwd/"out").mkdir(parents=True)
        for f in frozen["inputs"]:
            shutil.copyfile(f, cwd/f)
        for n, args in plan["calls"].items():
            if paths[n].parent == P("out"):
                run(binary, args, cwd, n, mode == "exact")
        groups = {}
        for g, (args, names) in plan["batches"].items():
            run(binary, args, cwd, g, mode == "exact")
            groups[g] = batch(cwd, g, names)
        results = {}
        for n, path in paths.items():
            expected, got = files(P("out")/n), files(cwd/path)
            result = compare(expected, got)
            if mode == "default":
                result["vs_exact"] = changes(files(destination/"exact"/path), got)
            if previous:
                result["vs_first"] = changes(files(previous/mode/path), got)
            results[n] = result
        report[mode] = dict(results=results, batches=groups)
        assert digest(binary) == checksum
        print(mode, len(results), "data and exit matches", sum(not r["data"] for r in results.values()),
              "including diagnostics", sum(not r["data"] and not r["missing"] for r in results.values()),
              "all streams too", sum(not r["data"] and not r["streams"] for r in results.values()), flush=True)
        (destination/"report.json").write_text(json.dumps(report, indent=1)+"\n")


if __name__ == "__main__":
    os.environ.update(LC_ALL="C", TZ="UTC", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
    if sys.argv[1] == "freeze":
        with manifest.open("x") as f:
            json.dump(collect(), f, sort_keys=True, indent=1)
            f.write("\n")
        check()
    elif sys.argv[1] == "check":
        check()
    elif sys.argv[1] == "run":
        replay(*(P(arg).resolve() for arg in sys.argv[2:]))
    else:
        raise SystemExit("freeze | check | run BINARY NEW_DIR [FIRST_DIR]")

