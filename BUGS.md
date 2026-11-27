# Bugs and quirks found in the original MISO 0.5.4

Policy: the refactor keeps the original behaviour by default (outputs stay identical to the original);
fixes for anything that changes results are only offered behind an explicit flag. Fixes that cannot change
output (leaks, crashes) are applied directly and marked **fixed**.

| # | What | Where | Impact | Status |
|---|---|---|---|---|
| 1 | The sampler RNG is never seeded. pysplicing drew every random number through Python's `random` module (seeded from `os.urandom`), so two runs never give the same `.miso` files. | `pysplicing/src/pyrandom.c`, `misopy/miso_sampler.py` | Irreproducible results. | `--seed` added (per-event seed = `seed*2**32 + crc32(event_id)`); legacy entry points stay random unless `--seed`/`$MISO_SEED` is given (the base seed is now logged); `miso run` defaults to seed 0. |
| 2 | Reference leak: `Py_BuildValue("OOOOOO", r1..r6)` on new references in `MISO`, `MISOPaired` (and other wrappers). | `pysplicing/src/pysplicing.c` | Every event's result tuples (all Psi samples) leak; memory grows over a batch. | **fixed** (`"N"`), no output change. |
| 3 | `--overhang-len` is ignored by `miso --run`: `GenesDispatcher` hard-codes `self.overhang_len = 1`. | `misopy/miso.py` | Single-end runs always use overhang 1. | Kept (legacy). `miso run --overhang-len` is honoured. |
| 4 | Insert-length mean/SD are passed to the batch jobs as `"%.1f"` strings and then truncated with `int()` (mean 201.9 -> 201, SD 21.1 -> 21, variance 441). | `misopy/miso.py`, `misopy/run_miso.py:compute_gene_psi` | Small bias in the fragment-length model. | Kept (both CLIs reproduce it). |
| 5 | Paired-end reads reach the C sampler in Python 2 `dict` hash order of read names; the MCMC result depends on read order. | `misopy/sam_utils.py:sam_parse_reads` | Results depended on interpreter internals. | Reproduced exactly in Python 3 (`misopy/py2compat.py`, Rust `py2dict.rs`) to keep output identical. |
| 6 | `strip_mate_id` only strips `/1`, `/2`, `#1`, `#2`, and removes 3 characters (one more than the suffix). Illumina-style names (`..._1:N:0:`) are never paired. | `misopy/sam_utils.py` | Paired-end mode silently gets 0 reads for such BAMs. | Kept; documented (`data/SOURCES.md` shows the qname fix). |
| 7 | Outlier filter of the insert-length distribution deletes the *original* indices of the high outliers from the array that already had the low outliers removed; with numpy >= 1.19 this can raise `IndexError`. | `misopy/pe_utils.py:filter_insert_len` | Wrong values dropped when both tails have outliers; crash on modern numpy. | Kept (numpy 1.16 semantics: out-of-range indices ignored), `misopy/insert_len.py`. |
| 8 | `compute_credible_intervals` sorts column 0 of the caller's samples matrix in place (it is a view). The posterior mean printed next to it is then computed over the sorted column. | `misopy/credible_intervals.py` | Harmless for the printed values except possibly the last bit of the mean; row pairing of the matrix is destroyed for later users. Also, the two-isoform branch ignores `confidence_level` (always 95%). | Kept. |
| 9 | "Sampled MAP" = row whose Psi *string* is lexicographically largest. | `misopy/samples_utils.py:load_samples` | Not printed anywhere; misleading API. | Kept. |
| 10 | `strand_rule is "fr-unstranded"` (identity, not equality). | `misopy/sam_utils.py` | None in practice (the unstranded check returns True anyway). | Fixed to `==` (no output change). |
| 11 | `miso --run` launches batches with `python run_miso.py` from `$PATH`, not the running interpreter. | `misopy/miso.py` | Wrong interpreter/env when several are installed. | **fixed** (`sys.executable -m misopy.run_miso`). |
| 12 | `--paired-end` from `pe_utils` requires constitutive exons; `pe_utils` re-ran a full bedtools `tagBam` pass over the whole BAM (9 min per chr19 sample). | `misopy/pe_utils.py`, `exon_utils.map_bam2gff` | Very slow. | Replaced by an indexed scan (Rust); identical output. |

## Repro notes
- #1: run `miso --run` twice on the same input with upstream code; `cmp` any `.miso` file.
- #4: `grep paired-end <out>/batch-logs/*` shows `--paired-end 201.9 21.1`; `run_miso.compute_gene_psi` uses
  `int(paired_end[0])`.
- #7: numpy 2 + upstream `pe_utils` on a distribution with both low and high outliers raises
  `IndexError: index ... is out of bounds`.
