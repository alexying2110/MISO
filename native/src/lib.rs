//! `miso_native`: Rust hot paths for MISO, exposed to Python with PyO3.
//!
//! * `py2_dict_order(keys)` — Python 2.7 dict iteration order (see py2dict.rs).
//! * `insert_lengths_by_region(bam, intervals, filter_reads)` — the read scan of
//!   `pe_utils --compute-insert-len` (see insert_len.rs).
//!
//! The pure-Python implementations in `misopy/py2compat.py` and
//! `misopy/insert_len.py` are the reference; these must give identical results.

pub mod insert_len;
pub mod py2dict;

use pyo3::exceptions::PyIOError;
use pyo3::prelude::*;

/// Indices of the distinct `keys` in Python 2.7 dict iteration order.
#[pyfunction(name = "py2_dict_order")]
fn py2_dict_order_py(keys: Vec<String>) -> Vec<usize> {
    py2dict::py2_dict_order(&keys)
}

/// [(region_label, [insert lengths])] for pairs inside constitutive exons.
///
/// `intervals`: (chrom, start0, end, strand) tuples, bedtools coordinates.
#[pyfunction(name = "insert_lengths_by_region")]
#[pyo3(signature = (bam_path, intervals, filter_reads=true))]
fn insert_lengths_by_region_py(
    py: Python<'_>,
    bam_path: String,
    intervals: Vec<(String, u64, u64, String)>,
    filter_reads: bool,
) -> PyResult<Vec<(String, Vec<i64>)>> {
    let ivs: Vec<insert_len::Interval> = intervals
        .into_iter()
        .map(|(chrom, start0, end, strand)| insert_len::Interval { chrom, start0, end, strand })
        .collect();
    py.detach(|| insert_len::insert_lengths_by_region(&bam_path, &ivs, filter_reads))
        .map_err(|e| PyIOError::new_err(e.to_string()))
}

#[pymodule]
fn miso_native(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(py2_dict_order_py, m)?)?;
    m.add_function(wrap_pyfunction!(insert_lengths_by_region_py, m)?)?;
    Ok(())
}
