# insert-dist

Insert-length (fragment-length) distribution of paired-end BAMs from read pairs falling inside long
constitutive exons. Replaces `pe_utils --compute-insert-len` (still available, same engine).

## Example Usage

```bash
exon_utils --get-const-exons genes.gff3 --min-exon-size 1000 --output-dir const/
miso insert-dist sample.bam -c const/genes.min_1000.const_exons.gff -o insert_dist
miso insert-dist bams/ -c const_exons.gff -s 3
```

## Arguments

BAM files are positional: files, globs or directories; each needs an index.

### `-c`, `--const-exons` (required)
GFF of constitutive exons (e.g. from `exon_utils --get-const-exons`).

### `-s`, `--sd-max`
Drop insert lengths more than this many SDs from the mean before reporting. Default: 2.

### `-o`, `--out`
Output directory. Default: `./<DATETIME>_miso`.

### `-h`, `--help`
Show help.

## Output

```
<out>/
  MISO_METADATA.txt
  <bam basename>.insert_len   # "#mean=..,sdev=..,dispersion=..,num_pairs=.." + per-exon insert lengths
```

## Notes
- Output is byte-identical to upstream `pe_utils`. Upstream ran bedtools `tagBam` over the whole BAM;
  this version queries the BAM index per exon cluster (Rust, `repo/native`), ~100x faster.
- Pairs count only if both mates lie inside exactly one and the same exon with an ungapped alignment.
- Read names are paired after stripping `/1`, `/2`, `#1`, `#2` (upstream rule, BUGS.md #6).
- Upstream's outlier-filter quirk is kept (BUGS.md #7).

## TODOs
- Optionally derive constitutive exons from a gene GFF directly.
