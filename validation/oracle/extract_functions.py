#!/usr/bin/env python3
"""Copy whole function definitions, unchanged, out of a GCTA source file.

usage: extract_functions.py <source.cpp> <name> [<name> ...] > out.cpp

A name is what stands between "gcta::" and "(", for example read_bedfile. Every definition
with that name is copied (the two constructors are both called "gcta").
"""
import re
import sys


def extract(text, name):
    out = []
    for m in re.finditer(r"^[A-Za-z_][\w:<>,\s\*&]*?\bgcta::" + re.escape(name) + r"\s*\(|^gcta::" + re.escape(name) + r"\s*\(", text, re.M):
        start = m.start()
        brace = text.index("{", m.end())
        # a declaration-like match (";" before "{") is not a definition
        if ";" in text[m.end():brace]:
            continue
        depth, i = 0, brace
        while True:
            c = text[i]
            if c == "{":
                depth += 1
            elif c == "}":
                depth -= 1
                if depth == 0:
                    break
            i += 1
        out.append(text[start:i + 1])
    if not out:
        sys.exit("function not found: " + name)
    return out


def main():
    text = open(sys.argv[1], encoding="utf-8", errors="replace").read()
    print('#include <sstream>\n#include <iterator>\n#include <set>\n#include "gcta.h"\n')
    for name in sys.argv[2:]:
        for body in extract(text, name):
            print(body + "\n")


if __name__ == "__main__":
    main()
