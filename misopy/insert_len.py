"""Insert-length (fragment-length) distribution from paired-end reads.

Re-implementation of ``pe_utils --compute-insert-len`` without the bedtools
``tagBam`` pass over the whole BAM (550 s per chr19 sample in the original).
Output is byte-identical to the original ``<bam>.insert_len`` file.

Algorithm (same as upstream):
  1. Keep read alignments lying entirely inside a constitutive exon
     (bedtools ``-f 1``; the span is pos..reference_end, so it includes N/D).
     A read may lie inside several (overlapping or duplicated) exons.
  2. Pair the kept reads by name (``sam_utils.pair_sam_reads`` rules: drop
     QC-fail / unmapped / mate-unmapped / unpaired reads, names seen != 2
     times, and pairs on the same strand).
  3. Keep pairs whose two mates lie inside exactly one and the same exon and
     are both a single ``M`` CIGAR op; insert = right_end - left_start + 1.
  4. Drop values outside mean +/- sd_max * sd (with upstream's index quirk,
     see BUGS.md), then report mean, sd, dispersion and the raw values.

Upstream iterated Python 2 dicts keyed by read name and by exon; the order
only matters for the printed rows, and is reproduced with py2_dict_order.
"""
from __future__ import annotations

import bisect
import os
from collections import defaultdict
from dataclasses import dataclass
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
import pysam

from misopy.py2compat import py2_dict_order
from misopy.sam_utils import strip_mate_id

try:  # Rust implementation of the read scan (repo/native); same results.
    from misopy import miso_native as _native
except ImportError:  # pragma: no cover - pure-Python fallback
    _native = None


@dataclass(frozen=True)
class Interval:
    """A constitutive exon as bedtools sees it: 0-based half-open."""
    chrom: str
    start0: int
    end: int
    strand: str

    @property
    def label(self) -> str:
        """Region label used in the .insert_len file (1-based start)."""
        return "%s:%d-%d:%s" % (self.chrom, self.start0 + 1, self.end, self.strand)


def read_intervals(gff_filename: str) -> List[Interval]:
    """Exon records (any feature line) of a GFF, in file order."""
    intervals = []
    with open(gff_filename) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 8:
                continue
            intervals.append(Interval(f[0], int(f[3]) - 1, int(f[4]), f[6]))
    return intervals


class IntervalIndex:
    """Find all intervals fully containing [start, end) on one chromosome."""

    def __init__(self, intervals: Sequence[Interval]):
        self.by_chrom: Dict[str, List[Interval]] = defaultdict(list)
        for iv in intervals:
            self.by_chrom[iv.chrom].append(iv)
        self.starts: Dict[str, List[int]] = {}
        self.max_len: Dict[str, int] = {}
        for chrom, ivs in self.by_chrom.items():
            ivs.sort(key=lambda iv: (iv.start0, iv.end))
            self.starts[chrom] = [iv.start0 for iv in ivs]
            self.max_len[chrom] = max(iv.end - iv.start0 for iv in ivs)

    def containing(self, chrom: str, start: int, end: int) -> List[Interval]:
        ivs = self.by_chrom.get(chrom)
        if not ivs:
            return []
        starts = self.starts[chrom]
        hi = bisect.bisect_right(starts, start)
        lo = bisect.bisect_left(starts, start - self.max_len[chrom])
        return [iv for iv in ivs[lo:hi] if iv.end >= end]

    def clusters(self) -> List[Tuple[str, int, int]]:
        """Merged (chrom, start0, end) regions, in coordinate order per chrom."""
        out = []
        for chrom, ivs in self.by_chrom.items():
            cur_s, cur_e = ivs[0].start0, ivs[0].end
            for iv in ivs[1:]:
                if iv.start0 <= cur_e:
                    cur_e = max(cur_e, iv.end)
                else:
                    out.append((chrom, cur_s, cur_e))
                    cur_s, cur_e = iv.start0, iv.end
            out.append((chrom, cur_s, cur_e))
        return out


@dataclass
class TaggedRead:
    name: str
    is_reverse: bool
    pos: int
    ref_end: int
    single_match: bool          # CIGAR is exactly one M op
    intervals: Tuple[Interval, ...]


def collect_exon_reads(bam_filename: str, index: IntervalIndex,
                       filter_reads: bool = True) -> Dict[str, List[TaggedRead]]:
    """Reads lying inside >= 1 interval, grouped by (mate-stripped) name.

    Groups are filled in BAM order. Clusters are visited in the BAM's
    reference order so that, for a coordinate-sorted BAM, this is the order
    of a full pass over the file.
    """
    groups: Dict[str, List[TaggedRead]] = defaultdict(list)
    with pysam.AlignmentFile(bam_filename, "rb") as bam:
        ref_rank = {name: i for i, name in enumerate(bam.references)}
        clusters = [c for c in index.clusters() if c[0] in ref_rank]
        clusters.sort(key=lambda c: (ref_rank[c[0]], c[1]))
        for chrom, cstart, cend in clusters:
            for read in bam.fetch(chrom, cstart, cend):
                if read.is_unmapped:
                    continue
                start, end = read.reference_start, read.reference_end
                if start < cstart or end > cend:
                    continue    # not inside this cluster => in no interval of it
                hits = index.containing(chrom, start, end)
                if not hits:
                    continue
                if filter_reads and (read.is_qcfail or read.mate_is_unmapped
                                     or not read.is_paired):
                    continue
                cig = read.cigartuples
                groups[strip_mate_id(read.query_name)].append(TaggedRead(
                    read.query_name, read.is_reverse, start, end,
                    cig is not None and len(cig) == 1 and cig[0][0] == 0,
                    tuple(hits)))
    return groups


def insert_lengths_by_region(groups: Dict[str, List[TaggedRead]]) -> Dict[str, List[int]]:
    """Region label -> insert lengths, in upstream (Python 2) iteration order."""
    dists: Dict[str, List[int]] = {}
    for name in py2_dict_order(groups.keys()):
        pair = groups[name]
        if len(pair) != 2:
            continue
        left, right = pair
        if left.is_reverse == right.is_reverse:
            continue            # same strand
        if len(left.intervals) != 1 or len(right.intervals) != 1:
            continue
        if left.intervals[0].label != right.intervals[0].label:
            continue
        if not (left.single_match and right.single_match):
            continue
        # sam_utils.cigar_to_end_coord on 0-based starts: end = pos + len - 1
        insert_len = (right.ref_end - 1) - left.pos + 1
        if insert_len <= 0:
            print("WARNING: 0 or negative insert length detected in region %s."
                  % left.intervals[0].label)
            continue
        dists.setdefault(left.intervals[0].label, []).append(insert_len)
    order = py2_dict_order(dists.keys())
    return {k: dists[k] for k in order}


def _delete_ignoring_oob(values: np.ndarray, idx: np.ndarray) -> np.ndarray:
    """numpy<1.19 ``delete``: out-of-bounds indices were ignored."""
    idx = idx[(idx >= 0) & (idx < len(values))]
    return np.delete(values, idx)


def filter_insert_len(dists: Dict[str, List[int]], sd_max: float) -> Dict[str, np.ndarray]:
    """Drop values outside mean +/- sd_max*sd, as upstream did.

    Upstream removed the low outliers and then deleted the *original* indices
    of the high outliers from the already shortened array (BUGS.md); this is
    kept for identical output.
    """
    mu, sdev, _, _ = insert_len_stats(np.array([v for vs in dists.values() for v in vs]))
    lo, hi = mu - sd_max * sdev, mu + sd_max * sdev
    print("Excluding values < %.2f or > %.2f" % (lo, hi))
    out = {}
    for region, values in dists.items():
        arr = np.array(values)
        kept = np.delete(arr, np.nonzero(arr < lo)[0])
        kept = _delete_ignoring_oob(kept, np.nonzero(arr > hi)[0])
        out[region] = kept
    order = py2_dict_order(out.keys())
    return {k: out[k] for k in order}


def insert_len_stats(values: np.ndarray) -> Tuple[float, float, float, int]:
    """mean, sd (population), dispersion = sd / sqrt(mean), n."""
    mu = np.mean(values)
    sdev = np.std(values)
    return mu, sdev, sdev / np.sqrt(float(mu)), len(values)


def write_insert_len(filtered: Dict[str, np.ndarray], output_filename: str) -> Tuple[float, float]:
    allv = np.concatenate([v for v in filtered.values()]) if filtered else np.array([])
    if len(allv) == 0:
        raise SystemExit("Error: Could not find any properly mated pairs to compute "
                         "insert length with.")
    mu, sdev, disp, n = insert_len_stats(allv)
    with open(output_filename, "w") as out:
        out.write("#mean=%.1f,sdev=%.1f,dispersion=%.1f,num_pairs=%d\n" % (mu, sdev, disp, n))
        out.write("#region\tinsert_len\n")
        for region, vals in filtered.items():
            if len(vals) == 0:
                continue
            out.write("%s\t%s\n" % (region, ",".join(str(v) for v in vals)))
    return float(mu), float(sdev)


def scan_insert_lengths(bam_filename: str, intervals: Sequence[Interval],
                        filter_reads: bool = True,
                        use_native: bool = True) -> Dict[str, List[int]]:
    """Steps 1-3: region label -> insert lengths, in upstream order."""
    if use_native and _native is not None:
        rows = _native.insert_lengths_by_region(
            bam_filename,
            [(iv.chrom, iv.start0, iv.end, iv.strand) for iv in intervals],
            filter_reads)
        return {label: values for label, values in rows}
    groups = collect_exon_reads(bam_filename, IntervalIndex(intervals),
                                filter_reads=filter_reads)
    return insert_lengths_by_region(groups)


def compute_insert_len_file(bam_filename: str, const_exons_gff: str, output_dir: str,
                            sd_max: float = 2, filter_reads: bool = True,
                            use_native: bool = True) -> str:
    """Write ``<output_dir>/<bam basename>.insert_len``; return its path."""
    os.makedirs(output_dir, exist_ok=True)
    dists = scan_insert_lengths(bam_filename, read_intervals(const_exons_gff),
                                filter_reads=filter_reads, use_native=use_native)
    filtered = filter_insert_len(dists, sd_max)
    out = os.path.join(output_dir, "%s.insert_len" % os.path.basename(bam_filename))
    mu, sdev = write_insert_len(filtered, out)
    print("%s: mean=%.1f sdev=%.1f" % (out, mu, sdev))
    return out
