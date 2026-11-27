# summarize

Posterior mean and 95% credible interval of Psi for every event of one or more `miso run` sample directories.
Replaces `summarize_miso --summarize-samples` (still available).

## Example Usage

```bash
miso summarize miso_out/C2C12_MB -o summaries
miso summarize miso_out/*/ -o summaries
```

## Arguments

Sample directories are positional (the per-sample output of `miso run`).

### `-o`, `--out`
Output directory. Default: `./<DATETIME>_miso`.

### `-h`, `--help`
Show help.

## Output

```
<out>/
  MISO_METADATA.txt
  <sample>.miso_summary   # event_name, miso_posterior_mean, ci_low, ci_high, isoforms, counts,
                          # assigned_counts, chrom, strand, mRNA_starts, mRNA_ends
```

## Notes
- Rows are in directory-listing order (as upstream); values are identical to upstream.
- The legacy `summarize_miso --summarize-samples DIR OUT` writes `OUT/summary/<label>.miso_summary`.
- `.miso` files are parsed directly instead of `numpy.genfromtxt` (5x faster).

## TODOs
- Sort rows by event name (behind a flag, to keep legacy output order by default).
