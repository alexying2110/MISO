"""Shared CLI helpers: input expansion, genome aliases, output dir, metadata."""
from __future__ import annotations

import datetime as _dt
import glob
import os
import shutil
import signal
import sys
from collections import Counter
from typing import Dict, Iterable, List, Optional, Sequence

import misopy

GENOME_ALIASES: Dict[str, str] = {
    "hg38": "hg38", "grch38": "hg38",
    "hg19": "hg19", "grch37": "hg19",
    "mm10": "mm10", "grcm38": "mm10",
    "mm39": "mm39", "grcm39": "mm39",
    "mm9": "mm9", "ncbim37": "mm9",
    "chm13": "chm13v2", "chm13v2": "chm13v2", "t2t": "chm13v2", "chm13v2.0": "chm13v2",
    "dm6": "dm6", "bdgp6": "dm6",
}


def warn(msg: str) -> None:
    print(msg, file=sys.stderr)


def normalize_genome(name: Optional[str]) -> Optional[str]:
    """Map a genome alias to its canonical name; exit with the valid options."""
    if name is None:
        return None
    key = name.lower()
    if key not in GENOME_ALIASES:
        valid = ", ".join(sorted(set(GENOME_ALIASES)))
        sys.exit("miso: unknown genome '%s'. Valid options: %s" % (name, valid))
    return GENOME_ALIASES[key]


def expand_inputs(items: Iterable[str], exts: Sequence[str]) -> List[str]:
    """Expand files, globs and directories into files with one of ``exts``."""
    out: List[str] = []
    for item in items:
        paths = glob.glob(item) if any(c in item for c in "*?[") else [item]
        if not paths:
            warn("miso: skipping %s (no match)" % item)
        for path in paths:
            if os.path.isdir(path):
                found = sorted(os.path.join(path, f) for f in os.listdir(path)
                               if f.endswith(tuple(exts)))
                if not found:
                    warn("miso: skipping %s (no %s files)" % (path, "/".join(exts)))
                out.extend(found)
            else:
                out.append(path)
    seen, unique = set(), []
    for p in out:
        a = os.path.abspath(p)
        if a not in seen:
            seen.add(a)
            unique.append(a)
    return unique


def valid_bams(items: Iterable[str]) -> List[str]:
    """BAMs that exist, have an index and pass a quick header check."""
    import pysam
    keep = []
    for path in expand_inputs(items, (".bam",)):
        if not path.endswith(".bam"):
            warn("miso: skipping %s (not a .bam)" % path)
        elif not os.path.isfile(path):
            warn("miso: skipping %s (missing)" % path)
        elif not (os.path.isfile(path + ".bai") or os.path.isfile(path[:-4] + ".bai")
                  or os.path.isfile(path + ".csi")):
            warn("miso: skipping %s (no .bai/.csi index)" % path)
        else:
            try:
                with pysam.AlignmentFile(path, "rb") as bam:
                    bam.references  # noqa: B018 - forces header parse
            except (OSError, ValueError) as err:
                warn("miso: skipping %s (unreadable: %s)" % (path, err))
                continue
            keep.append(path)
    return keep


def sniff_bam(path: str, n: int = 20000) -> Dict[str, object]:
    """Paired-end flag and most common read length from the first n reads."""
    import pysam
    lengths: Counter = Counter()
    paired = 0
    seen = 0
    with pysam.AlignmentFile(path, "rb") as bam:
        for read in bam.fetch(until_eof=True):
            if read.is_secondary or read.is_supplementary or read.is_unmapped:
                continue
            lengths[read.query_length or read.infer_query_length() or 0] += 1
            paired += read.is_paired
            seen += 1
            if seen >= n:
                break
    read_len = lengths.most_common(1)[0][0] if lengths else None
    return {"paired": seen > 0 and paired > seen / 2, "read_len": read_len,
            "mixed_lengths": len(lengths) > 1}


def default_out_dir() -> str:
    return os.path.join(os.getcwd(), "%s_miso" % _dt.datetime.now().strftime("%Y%m%dT%H%M%S"))


class OutputDir:
    """Create the output dir; remove it again on Ctrl+C if we created it."""

    def __init__(self, path: Optional[str]):
        self.path = os.path.abspath(path or default_out_dir())
        self.created = not os.path.exists(self.path)

    def __enter__(self) -> "OutputDir":
        os.makedirs(self.path, exist_ok=True)
        self._old = signal.signal(signal.SIGINT, self._interrupt)
        return self

    def _interrupt(self, signum, frame):  # pragma: no cover - interactive
        warn("\nmiso: interrupted; removing partial output %s" % self.path)
        if self.created:
            shutil.rmtree(self.path, ignore_errors=True)
        sys.exit(130)

    def __exit__(self, *exc) -> None:
        signal.signal(signal.SIGINT, self._old)


def write_metadata(out_dir: str, command: str, params: Dict[str, object]) -> None:
    """Write <out>/MISO_METADATA.txt and echo it to stderr."""
    lines = ["date\t%s" % _dt.datetime.now().isoformat(timespec="seconds"),
             "version\t%s" % misopy.__version__,
             "command\tmiso %s" % command,
             "argv\t%s" % " ".join(sys.argv)]
    for key, value in params.items():
        if isinstance(value, (list, tuple)):
            value = " ".join(str(v) for v in value)
        lines.append("%s\t%s" % (key, value))
    text = "\n".join(lines) + "\n"
    with open(os.path.join(out_dir, "MISO_METADATA.txt"), "w") as fh:
        fh.write(text)
    sys.stderr.write(text)
