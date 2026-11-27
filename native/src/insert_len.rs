//! Insert lengths of read pairs lying inside constitutive exons.
//!
//! Native version of the read scan in `misopy/insert_len.py` (steps 1-3 of
//! the algorithm documented there). The outlier filter, statistics and output
//! formatting stay in Python/numpy so that the floats match upstream exactly.

use std::collections::HashMap;
use std::io;

use noodles_bam as bam;
use noodles_core::{Position, Region};
use noodles_sam::alignment::record::cigar::op::Kind;

use crate::py2dict::py2_dict_order;

/// A constitutive exon in bedtools coordinates (0-based, half-open).
#[derive(Clone, Debug)]
pub struct Interval {
    pub chrom: String,
    pub start0: u64,
    pub end: u64,
    pub strand: String,
}

impl Interval {
    /// Region label used in the .insert_len file (1-based start).
    pub fn label(&self) -> String {
        format!("{}:{}-{}:{}", self.chrom, self.start0 + 1, self.end, self.strand)
    }
}

/// One alignment kept by the scan.
struct TaggedRead {
    is_reverse: bool,
    pos: u64,
    ref_end: u64,
    single_match: bool,
    /// Indices of all intervals that fully contain the alignment.
    hits: Vec<usize>,
}

/// Intervals of one chromosome sorted by start, for containment queries.
struct ChromIndex {
    ids: Vec<usize>,
    starts: Vec<u64>,
    max_len: u64,
}

fn build_index(intervals: &[Interval]) -> HashMap<&str, ChromIndex> {
    let mut by_chrom: HashMap<&str, Vec<usize>> = HashMap::new();
    for (i, iv) in intervals.iter().enumerate() {
        by_chrom.entry(iv.chrom.as_str()).or_default().push(i);
    }
    by_chrom
        .into_iter()
        .map(|(chrom, mut ids)| {
            ids.sort_by_key(|&i| (intervals[i].start0, intervals[i].end));
            let starts = ids.iter().map(|&i| intervals[i].start0).collect();
            let max_len = ids.iter().map(|&i| intervals[i].end - intervals[i].start0).max().unwrap_or(0);
            (chrom, ChromIndex { ids, starts, max_len })
        })
        .collect()
}

/// Intervals (indices) fully containing [start, end).
fn containing(idx: &ChromIndex, intervals: &[Interval], start: u64, end: u64) -> Vec<usize> {
    let hi = idx.starts.partition_point(|&s| s <= start);
    let lo = idx.starts.partition_point(|&s| s < start.saturating_sub(idx.max_len));
    idx.ids[lo..hi].iter().copied().filter(|&i| intervals[i].end >= end).collect()
}

/// Merged (start0, end) clusters of a chromosome's intervals, in order.
fn clusters(idx: &ChromIndex, intervals: &[Interval]) -> Vec<(u64, u64)> {
    let mut out: Vec<(u64, u64)> = Vec::new();
    for &i in &idx.ids {
        let (s, e) = (intervals[i].start0, intervals[i].end);
        match out.last_mut() {
            Some(last) if s <= last.1 => last.1 = last.1.max(e),
            _ => out.push((s, e)),
        }
    }
    out
}

/// MISO's `sam_utils.strip_mate_id`: drop a trailing "/1", "/2", "#1", "#2"
/// *and the character before it* (upstream slices off 3 characters).
fn strip_mate_id(name: &[u8]) -> &[u8] {
    let n = name.len();
    if n >= 2 && (name[n - 2] == b'/' || name[n - 2] == b'#') && (name[n - 1] == b'1' || name[n - 1] == b'2') {
        &name[..n.saturating_sub(3)]
    } else {
        name
    }
}

/// Region label -> insert lengths, in upstream (Python 2) iteration order.
pub fn insert_lengths_by_region(
    bam_path: &str,
    intervals: &[Interval],
    filter_reads: bool,
) -> io::Result<Vec<(String, Vec<i64>)>> {
    let mut reader = bam::io::indexed_reader::Builder::default().build_from_path(bam_path)?;
    let header = reader.read_header()?;
    let index = build_index(intervals);

    // Names in first-seen order and their reads (BAM order within a name).
    let mut names: Vec<Vec<u8>> = Vec::new();
    let mut groups: HashMap<Vec<u8>, Vec<TaggedRead>> = HashMap::new();

    // Visit chromosomes in BAM header order so the scan follows file order.
    for (chrom_bytes, _) in header.reference_sequences() {
        let chrom = String::from_utf8_lossy(chrom_bytes).into_owned();
        let Some(cidx) = index.get(chrom.as_str()) else { continue };
        for (cstart, cend) in clusters(cidx, intervals) {
            let region = Region::new(
                chrom.as_str(),
                Position::try_from(cstart as usize + 1).map_err(io::Error::other)?
                    ..=Position::try_from(cend as usize).map_err(io::Error::other)?,
            );
            for result in reader.query(&header, &region)?.records() {
                let record = result?;
                let flags = record.flags();
                if flags.is_unmapped() {
                    continue;
                }
                let start = match record.alignment_start() {
                    Some(p) => p?.get() as u64 - 1,
                    None => continue,
                };
                let mut ref_len = 0u64;
                let mut n_ops = 0usize;
                let mut first_is_match = false;
                for op in record.cigar().iter() {
                    let op = op?;
                    if n_ops == 0 {
                        first_is_match = op.kind() == Kind::Match;
                    }
                    n_ops += 1;
                    if matches!(op.kind(), Kind::Match | Kind::Deletion | Kind::Skip | Kind::SequenceMatch | Kind::SequenceMismatch) {
                        ref_len += op.len() as u64;
                    }
                }
                let end = start + ref_len;
                if start < cstart || end > cend {
                    continue; // not inside any interval of this cluster
                }
                let hits = containing(cidx, intervals, start, end);
                if hits.is_empty() {
                    continue;
                }
                if filter_reads && (flags.is_qc_fail() || flags.is_mate_unmapped() || !flags.is_segmented()) {
                    continue;
                }
                let name = strip_mate_id(record.name().map(|n| n.as_ref()).unwrap_or(b"")).to_vec();
                let read = TaggedRead {
                    is_reverse: flags.is_reverse_complemented(),
                    pos: start,
                    ref_end: end,
                    single_match: n_ops == 1 && first_is_match,
                    hits,
                };
                match groups.get_mut(&name) {
                    Some(g) => g.push(read),
                    None => {
                        names.push(name.clone());
                        groups.insert(name, vec![read]);
                    }
                }
            }
        }
    }

    // Pair up in Python 2 dict order of read names.
    let mut labels: Vec<String> = Vec::new();
    let mut dists: HashMap<String, Vec<i64>> = HashMap::new();
    for k in py2_dict_order(&names) {
        let pair = &groups[&names[k]];
        if pair.len() != 2 {
            continue;
        }
        let (left, right) = (&pair[0], &pair[1]);
        if left.is_reverse == right.is_reverse
            || left.hits.len() != 1
            || right.hits.len() != 1
            || !(left.single_match && right.single_match)
        {
            continue;
        }
        let (l_label, r_label) = (intervals[left.hits[0]].label(), intervals[right.hits[0]].label());
        if l_label != r_label {
            continue;
        }
        // upstream: right_end(0-based, inclusive) - left_start + 1
        let insert_len = (right.ref_end as i64 - 1) - left.pos as i64 + 1;
        if insert_len <= 0 {
            eprintln!("WARNING: 0 or negative insert length detected in region {l_label}.");
            continue;
        }
        match dists.get_mut(&l_label) {
            Some(v) => v.push(insert_len),
            None => {
                labels.push(l_label.clone());
                dists.insert(l_label, vec![insert_len]);
            }
        }
    }
    Ok(py2_dict_order(&labels)
        .into_iter()
        .map(|i| {
            let label = labels[i].clone();
            let v = dists.remove(&label).unwrap_or_default();
            (label, v)
        })
        .collect())
}
