# compare

Bayes factors for a difference in Psi between two samples, for all events present in both.
Replaces `compare_miso --compare-samples` (still available).

## Example Usage

```bash
miso compare miso_out/C2C12_MB miso_out/C2C12_MT60h -o comparisons
miso compare a/ b/ -l control knockdown -o comparisons
```

## Arguments

Two sample directories (output of `miso run`) are positional.

### `-l`, `--labels L1 L2`
Labels for sample 1 and 2. Default: the directory names.

### `-o`, `--out`
Output directory. Default: `./<DATETIME>_miso`.

### `-h`, `--help`
Show help.

## Output

```
<out>/
  MISO_METADATA.txt
  <L1>_vs_<L2>/bayes-factors/<L1>_vs_<L2>.miso_bf
      # event_name, sample{1,2}_posterior_mean, sample{1,2}_ci_low/high, diff, bayes_factor,
      # isoforms, sample{1,2}_counts, sample{1,2}_assigned_counts, chrom, strand, mRNA_starts, mRNA_ends
```

## Notes
- Bayes factor at delta Psi = 0 from a Gaussian KDE (bandwidth factor 0.3) of the posterior difference,
  capped at 1e12, as upstream. Values are identical to upstream (rows in directory-listing order).
- Typical call: |diff| >= 0.1 and Bayes factor >= 10.

## TODOs
- Support replicates (upstream compares exactly two samples).
