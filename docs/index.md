# index

Index a GFF3 of alternative events (MISO's event annotations: SE, A3SS, A5SS, RI, MXE, AFE, ALE, TandemUTR)
for `miso run`. Replaces `index_gff --index` (still available).

## Example Usage

```bash
miso index SE.mm9.gff3 -o indexed/SE
miso index annotations/ -o indexed        # one subdirectory per GFF3
```

## Arguments

GFF3 files are positional: files, globs or directories (expanded to `*.gff` / `*.gff3`).

### `-o`, `--out`
Output directory. With several GFF3s, each is indexed into `<out>/<gff basename>/`.
Default: `./<DATETIME>_miso`.

### `-h`, `--help`
Show help.

## Output

```
<out>/
  MISO_METADATA.txt
  genes.gff                         # records of all indexed genes
  genes_to_filenames.shelve[.db]    # event id -> pickle path
  compressed_ids_to_genes.shelve[.db]
  <chrom>/<event_id>.pickle         # one Gene object per event
```

## Notes
- Pickles are written by Python 3 and are not byte-identical to upstream's Python 2 pickles; the set of
  events and their gene structures are the same. Indexes made by upstream MISO (Python 2) can still be read
  (`pickle` with latin-1 decoding; unreadable py2 shelves fall back to scanning the index).
- `miso run -e events.gff3` indexes on the fly, so this step is optional.

## TODOs
- Replace pickles with a plain-text index.
