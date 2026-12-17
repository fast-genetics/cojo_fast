"""Run from the input directory, with the same directory mounted at /cases."""
from pathlib import Path as P
from subprocess import run
from concurrent.futures import ThreadPoolExecutor
import json
import re

calls = json.loads(P("plan.json").read_text())["calls"]
P("out").mkdir(exist_ok=True)


def clean(b):
    return re.sub(rb"^(?:Analysis started at |Analysis finished at |Hostname: |Overall computational time: ).*\n", b"", b, flags=re.M)


def original(name):
    prefix = "out/"+name
    assert not list(P("out").glob(name+".*"))
    result = run(["docker", "exec", "cojo-ref", "/opt/gcta/usr/bin/gcta64", *calls[name]], capture_output=True)
    assert result.returncode in (0, 1), (name, result.returncode, result.stderr)
    for ext, b in ((".stdout", result.stdout), (".stderr", result.stderr), (".exit", str(result.returncode).encode())):
        P(prefix+ext).write_bytes(clean(b))
    log = P(prefix+".log")
    if log.exists():
        log.write_bytes(clean(log.read_bytes()))
    print(name, result.returncode, flush=True)
    return {p: p.read_bytes() for p in P("out").glob(name+".*")}


if __name__ == "__main__":
    P("repeats").mkdir()
    controls = ["select", "condition", "absent_chr", "subset", "chr3"]
    for name in controls:
        first = original(name)
        for path in first:
            path.unlink()
        second = original(name)
        for path in set(first) | set(second):
            if first.get(path) != second.get(path):
                print("unstable", path, flush=True)
                assert path in first and path in second
                path.rename(P("repeats")/path.name)
                path.write_bytes(first[path])
    P("selected").write_text("".join(l.split()[1]+"\n" for l in
                             P("out/select.jma.cojo").read_text().splitlines()[1:]))
    for name in calls:
        if name in controls or "--cojo-top-SNPs" not in calls[name]:
            continue
        first = original(name)
        for path in first:
            path.unlink()
        second = original(name)
        for path in set(first) | set(second):
            if first.get(path) != second.get(path):
                print("unstable", path, flush=True)
                assert path in first and path in second
                path.rename(P("repeats")/path.name)
                path.write_bytes(first[path])
    others = [n for n in calls if not P("out/"+n+".exit").exists()]
    with ThreadPoolExecutor(max_workers=2) as pool:
        list(pool.map(original, others))

