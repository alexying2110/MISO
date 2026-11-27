#!/usr/bin/env python3
"""Correctness gate: compare a new MISO output tree with a golden one.

Checks (exit 1 on any failure):
  * .miso files: byte-identical, same set of files.
  * *.miso_summary / *.miso_bf: identical after sorting data rows (row order is
    os.listdir order in the original, i.e. arbitrary); header must match.
  * index: same set of indexed events (pickle bytes differ between py2/py3).

Usage: gate.py GOLDEN_DIR NEW_DIR
"""
import os
import sys


def files_with_ext(root, exts):
    out = {}
    for d, _, fs in os.walk(root):
        for f in fs:
            if f.endswith(exts):
                p = os.path.join(d, f)
                out[os.path.relpath(p, root)] = p
    return out


def sorted_table(path):
    with open(path) as fh:
        lines = fh.read().splitlines()
    return (lines[0] if lines else ""), sorted(lines[1:])


def main(golden, new):
    ok = True
    report = []
    # 1. .miso files
    g = files_with_ext(os.path.join(golden, "miso"), (".miso",))
    n = files_with_ext(os.path.join(new, "miso"), (".miso",))
    missing, extra = sorted(set(g) - set(n)), sorted(set(n) - set(g))
    diff = [k for k in sorted(set(g) & set(n))
            if open(g[k], "rb").read() != open(n[k], "rb").read()]
    report.append(f".miso: {len(g)} golden, {len(n)} new, {len(diff)} differ, "
                  f"{len(missing)} missing, {len(extra)} extra")
    ok &= not (missing or extra or diff)
    for k in (diff + missing + extra)[:10]:
        report.append(f"   ! {k}")
    # 2. summaries and Bayes factor tables
    for sub, ext in (("summary", ".miso_summary"), ("compare", ".miso_bf")):
        g = files_with_ext(os.path.join(golden, sub), (ext,))
        n = files_with_ext(os.path.join(new, sub), (ext,))
        bad = []
        for k in sorted(set(g) | set(n)):
            if k not in g or k not in n or sorted_table(g[k]) != sorted_table(n[k]):
                bad.append(k)
        rows = sum(len(sorted_table(p)[1]) for p in g.values())
        report.append(f"{ext}: {len(g)} files ({rows} rows), {len(bad)} differ")
        ok &= not bad
        for k in bad[:10]:
            report.append(f"   ! {k}")
            if k in g and k in n:
                gh, gr = sorted_table(g[k])
                nh, nr = sorted_table(n[k])
                for a, b in [(a, b) for a, b in zip(gr, nr) if a != b][:3]:
                    report.append(f"     golden: {a}\n     new:    {b}")
    # 3. index: same set of event pickles
    g = files_with_ext(os.path.join(golden, "index"), (".pickle",))
    n = files_with_ext(os.path.join(new, "index"), (".pickle",))
    report.append(f"index: {len(g)} golden events, {len(n)} new, "
                  f"same set: {set(g) == set(n)}")
    ok &= set(g) == set(n)
    print("\n".join(report))
    print("GATE", "PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(*sys.argv[1:3]))
