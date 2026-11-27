#!/usr/bin/env python3
"""Median wall time / peak RSS per stage over bench/results/<round>/<variant>/time.*.txt."""
import glob
import os
import re
import statistics
import sys
from collections import defaultdict

root = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(__file__), "results")
data = defaultdict(list)
for path in glob.glob(os.path.join(root, "*", "*", "time.*.txt")):
    variant = path.split(os.sep)[-2]
    stage = os.path.basename(path)[5:-4]
    text = open(path).read()
    m = re.search(r"([\d.]+) real", text)
    r = re.search(r"(\d+)\s+maximum resident set size", text)
    if m and r:
        data[(stage, variant)].append((float(m.group(1)), int(r.group(1)) / 1e6))

stages = sorted({s for s, _ in data})
variants = ["old", "new_t1", "new_t2", "pe_old", "pe_new"]
print("| stage | " + " | ".join(v for v in variants) + " |")
print("|---|" + "---|" * len(variants))
for s in stages:
    cells = []
    for v in variants:
        vals = data.get((s, v))
        if not vals:
            cells.append("")
            continue
        t = statistics.median(x[0] for x in vals)
        mem = statistics.median(x[1] for x in vals)
        cells.append("%.1f s / %.0f MB (n=%d)" % (t, mem, len(vals)))
    print("| %s | %s |" % (s, " | ".join(cells)))
