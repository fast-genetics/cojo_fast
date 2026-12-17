"""Supplement only. Ask GCTA for a defined conditional fit on its selected SNPs."""
import csv
import json
from pathlib import Path as P
import subprocess
import sys

ref = P("out")
analysis = P("supplement")
calls = json.load(open("plan.json"))["calls"]
if sys.argv[1] == "make":
    analysis.mkdir()
    for sample in sorted(P("repeats").glob("*.cma.cojo")):
        name = sample.name.split(".")[0]
        args = calls[name].copy()
        i = args.index("--cojo-top-SNPs")
        snps = [r["SNP"] for r in csv.DictReader(open(ref/(name+".jma.cojo")), delimiter="\t")]
        given = analysis/(name+".given")
        given.write_text("".join(s+"\n" for s in snps))
        args[i:i+2] = ["--cojo-cond", str(given)]
        args[-1] = str(analysis/name)
        result = subprocess.run(["docker", "exec", "cojo-ref", "/opt/gcta/usr/bin/gcta64", *args], capture_output=True)
        if result.returncode:
            print(name, result.returncode, result.stdout[-300:])
else:
    for name in sorted(analysis.glob("*.given")):
        n = name.stem
        path = P(sys.argv[1])/"out"
        if n.startswith("ma") or n.startswith("window"):
            path /= n.rstrip("0123456789")+"_files"
        file = n+".cma.cojo"
        if not (path/file).exists() or not (analysis/file).exists():
            print(n,"missing")
        elif (analysis/file).read_bytes() != (path/file).read_bytes():
            print(n, "different")
        else:
            print(n, "same")

def check_tables(root, mode):
    import gzip
    batches = json.load(open("plan.json"))["batches"]
    for group, (_, names) in batches.items():
        expected = {"jma": [], "cma": [], "ldr": []}
        for n in names:
            for ext, lines in expected.items():
                filename = n+"."+ext+".cojo"
                path = ref/filename
                if n == "ma3" and mode == "default":
                    path = analysis/filename
                if ext == "cma" and n != "ma3" and (analysis/filename).exists():
                    path = analysis/filename
                if not path.exists():
                    continue
                header, *rows = path.read_bytes().splitlines()
                if ext == "ldr":
                    ids = header.split()[1:]
                    for i, row in enumerate(rows):
                        snp, *values = row.split()
                        assert snp == ids[i] and len(values) == len(ids)
                        for j in range(i, len(ids)):
                            lines.append(b"\t".join([n.encode(), snp, ids[j], values[j]]))
                else:
                    lines.extend(n.encode()+b"\t"+row for row in rows)
        for ext, rows in expected.items():
            path = root/"out"/(group+"."+ext+".tsv")
            data = gzip.decompress(P(str(path)+".gz").read_bytes()) if ext == "cma" else path.read_bytes()
            assert data.splitlines()[1:] == rows, (group, ext)
            print(group, mode, ext, len(rows), "rows match")


if sys.argv[1] == "make":
    # Complete p with 0. GCTA recomputes it. Use only as a secondary control.
    (analysis/"complete.ma").write_text(P("missing.ma").read_text().replace(" NA ", " 0 "))
    command = calls["ma3"].copy()
    command[command.index("missing.ma")] = str(analysis/"complete.ma")
    command[-1] = str(analysis/"ma3")
    subprocess.run(["docker", "exec", "cojo-ref", "/opt/gcta/usr/bin/gcta64", *command], check=True, capture_output=True)
else:
    root = P(sys.argv[1])
    check_tables(root, root.name)
