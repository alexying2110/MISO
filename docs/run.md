# run

Estimate Psi (percent spliced in / isoform fractions) for every alternative event with MISO's MCMC sampler,
for one or more BAM files. Replaces `miso --run` (still accepted, deprecated).

## Example Usage

```bash
miso run sample.bam -e SE.mm9.gff3 -p 201.9 21.1 -o sample_miso
miso run bams/ -e indexed_SE/ -c const_exons.gff -t 2 -o miso_out
miso run *.bam -e SE.mm9.gff3 -i insert_dist/ -r 100 -s 7
miso run reads_se.bam -e SE.mm9.gff3 --single-end
```

## Arguments

BAM files are positional: files, globs or directories (expanded to `*.bam`). Each BAM must exist, have a
`.bai`/`.csi` index and a readable header; invalid ones are dropped with a one-line message. Exit 1 if none remain.

### `-e`, `--events` (required)
Events GFF3 (indexed on the fly into `<out>/index/`) or an index directory from `miso index` / `index_gff`.

### `-r`, `--read-len`
Read length. Default: the most common read length of the first 20,000 primary alignments. Reads of other
lengths are ignored (upstream behaviour).

### `--paired` / `--single-end`
Force the mode. Default: inferred from the BAM flags (paired if most reads have flag 0x1).

### `-p`, `--paired-end MEAN SD`
Insert-length mean and SD for paired-end mode. As in upstream MISO the values are rounded to 0.1 and then
truncated to integers inside the sampler (BUGS.md #4).

### `-i`, `--insert-dist`
An `.insert_len` file from `miso insert-dist` / `pe_utils`, or a directory holding `<bam>.insert_len` files.

### `-c`, `--const-exons`
GFF of long constitutive exons; the insert-length distribution is computed per BAM into `<out>/insert-dist/`.
One of `-p`, `-i`, `-c` is required for paired-end BAMs.

### `-t`, `--threads`
Worker processes. Default: 1.

### `-s`, `--seed`
Base RNG seed. The sampler is re-seeded before every event with `seed * 2**32 + crc32(event_id)`, so results
do not depend on event order or `-t`. Default: 0. (Upstream never seeded; with the same seed, results are
byte-identical to upstream MISO 0.5.4 seeded the same way — see `bench/baseline/seedhook`.)

### `-g`, `--genome`
Genome of the BAMs/events, recorded in the metadata. Aliases: hg38/grch38, hg19/grch37, mm10/grcm38,
mm39/grcm39, mm9/ncbim37, chm13/t2t/chm13v2, dm6/bdgp6. Default: none.

### `--overhang-len`
Minimum overhang on junctions (single-end). Default: 1. (`miso --run` ignored this flag, BUGS.md #3.)

### `--event-type`
Write `.miso` files under `<out>/<event-type>/<chrom>/`. Default: `<out>/<chrom>/`.

### `--settings`
MISO settings file (`burn_in`, `lag`, `num_iters`, `num_chains`, `min_event_reads`, `strand`, ...).
Default: the bundled `misopy/settings/miso_settings.txt`.

### `--per-sample-dirs`
Use `<out>/<sample>/` even when a single BAM is given. (Several BAMs always get one directory each.)

### `-o`, `--out`
Output directory. Default: `./<DATETIME>_miso` (`%Y%m%dT%H%M%S`).

### `-h`, `--help`
Show help.

## Output

```
<out>/
  MISO_METADATA.txt          # date, version, inputs, every resolved parameter
  index/                     # only when --events was a GFF3
  insert-dist/<bam>.insert_len   # only with --const-exons
  <sample>/                  # (or <out>/ itself for a single BAM)
    logs/run.log
    <chrom>/<event_id>.miso  # Psi samples; same format as upstream
```

## Notes
- Events with fewer than `min_event_reads` reads (settings, default 20) produce no `.miso` file, as upstream.
- `.miso` files are byte-identical to upstream MISO 0.5.4 run with the same per-event seeding.
- The sampler is the original C code (pysplicing), ported to the Python 3 C-API, with a native
  CPython-compatible Mersenne Twister in place of per-draw Python callbacks and two loop optimizations that
  do not change any floating-point result.
- Ctrl+C removes the output directory if this run created it.

## TODOs
- Stream progress per event instead of per chunk.
- Optional fix flags for BUGS.md #3/#4 (`--exact-insert-params`).
