#!/usr/bin/env python3
"""Convert an Ensembl GTF (exon lines) to a MISO-style gene/mRNA/exon GFF3.

Data-prep helper only (not part of MISO). Adds a 'chr' prefix to chromosome
names and optionally keeps a single chromosome.

Usage: gtf_to_gff3.py in.gtf.gz out.gff3 [chrom]
"""
import gzip
import re
import sys
from collections import OrderedDict


def main() -> None:
    gtf, out, *rest = sys.argv[1:]
    keep = rest[0] if rest else None
    genes: "OrderedDict[str, dict]" = OrderedDict()
    attr_re = re.compile(r'(\S+) "([^"]*)"')
    with gzip.open(gtf, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if f[2] != "exon":
                continue
            chrom = f[0] if f[0].startswith("chr") else "chr" + f[0]
            if chrom == "chrMT":
                chrom = "chrM"
            if keep and chrom != keep:
                continue
            a = dict(attr_re.findall(f[8]))
            g = genes.setdefault(a["gene_id"], {"chrom": chrom, "strand": f[6],
                                                 "tx": OrderedDict()})
            g["tx"].setdefault(a["transcript_id"], []).append((int(f[3]), int(f[4])))
    with open(out, "w") as o:
        for gid, g in genes.items():
            all_ex = [e for ex in g["tx"].values() for e in ex]
            gs, ge = min(s for s, _ in all_ex), max(e for _, e in all_ex)
            o.write(f"{g['chrom']}\tensGene\tgene\t{gs}\t{ge}\t.\t{g['strand']}\t.\tID={gid};Name={gid}\n")
            for tid, ex in g["tx"].items():
                ts, te = min(s for s, _ in ex), max(e for _, e in ex)
                o.write(f"{g['chrom']}\tensGene\tmRNA\t{ts}\t{te}\t.\t{g['strand']}\t.\tID={tid};Parent={gid}\n")
                for i, (s, e) in enumerate(sorted(ex)):
                    o.write(f"{g['chrom']}\tensGene\texon\t{s}\t{e}\t.\t{g['strand']}\t.\tID={tid}.{i + 1};Parent={tid}\n")


if __name__ == "__main__":
    main()
