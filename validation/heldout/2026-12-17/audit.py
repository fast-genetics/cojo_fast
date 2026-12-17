"""Independent checks after the first score. Run from cases/ with both output directories."""
from pathlib import Path as P
import csv
import gzip
import json
import re
import sys

plan = json.loads(P("plan.json").read_text())
unstable = {p.name.split(".")[0] for p in P("repeats").glob("*.cma.cojo")}
keep = {"dot_"+k for k in "sct"} | {"missing_"+k for k in "sct"} | {"ma3"}
ties = {"extreme_s", "extreme_t"}
streams = {".stdout", ".log", ".stderr"}
first, replay = map(P, sys.argv[1:3])


def output(name):
    for g, (_, group) in plan["batches"].items():
        if name in group:
            return P("out")/(g+"_files")/name
    return P("out")/name


def stable_message(data):
    # Compare banner-independent messages between binaries, after scoring raw streams.
    data = re.sub(rb"(?m)^cojo_fast 2\.3\.[01] ", b"cojo_fast ", data)
    return re.sub(rb"(?m)^Computational time: [0-9.]+ sec\.$", b"", data)


def table(folder, group):
    with open(folder/"out"/(group+".jobs.tsv")) as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    for row in rows:
        del row["seconds"]
    return rows


assert len(unstable) == 49
for folder in (first, replay):
    report = json.loads((folder/"report.json").read_text())
    for mode in ("exact", "default"):
        group = report[mode]
        records = group["results"]
        assert records.keys() == plan["calls"].keys()
        changes = {n for n, r in records.items() if r["data"]}
        assert changes == (unstable if mode == "exact" else unstable | keep | ties)
        assert {n for n, r in records.items() if r["missing"]} == {"dup_name"}
        assert all(".exit" not in r["data"] for r in records.values())
        if mode == "default":
            assert {n for n, r in records.items() if set(r["vs_exact"]) - streams} == keep | ties
        for n, r in records.items():
            if folder == replay:
                assert not set(r["vs_first"]) - streams, (mode, n, r["vs_first"])
                for ext in streams:
                    path = output(n).with_suffix(ext)
                    a, b = first/mode/path, replay/mode/path
                    assert a.exists() == b.exists()
                    if a.exists():
                        assert stable_message(a.read_bytes()) == stable_message(b.read_bytes()), (mode, path)
            if mode == "exact" and n in unstable:
                assert set(r["data"]) == {".cma.cojo"}
                cma = output(n).with_suffix(".cma.cojo")
                assert (folder/mode/cma).read_bytes() == (P("supplement")/cma.name).read_bytes(), n
                assert b"undefined in this mode" in (folder/mode/output(n).with_suffix(".log")).read_bytes()
            if mode == "default" and n in keep | ties:
                log = (folder/mode/output(n).with_suffix(".log")).read_bytes()
                assert (b"were kept" if n in keep else b"largest conditional chi-square") in log, n
        for g, data in group["batches"].items():
            assert int(data["exit"]) == data["expected_exit"]
            assert data["jobs"] == data["expected_jobs"]
            assert table(first/mode, g) == table(replay/mode, g)
            for ext in (".jma.tsv", ".ldr.tsv", ".cma.tsv.gz"):
                path = P("out")/(g+ext)
                unpack = gzip.decompress if ext.endswith(".gz") else bytes
                assert unpack((first/mode/path).read_bytes()) == unpack((replay/mode/path).read_bytes())
        print(folder.name, mode, len(records)-len(changes), "raw result matches of", len(records))
print("All result files, exits, corrections and messages agree across versions.")
