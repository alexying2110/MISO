# Benchmark results (bench set: 262 chr19 SE events x 2 samples, PE 2x100, seed 1)

Median of 3 back-to-back rounds (bench/bench.sh, 2026-11-27), wall time / peak RSS (/usr/bin/time -l).
old = MISO 0.5.4, py2.7 under Rosetta; new = this fork @afeea7c, py3.12 arm64; t1/t2 = 1 or 2 workers.
pe_utils = insert-length distribution of C2C12_MB (old: pe_utils + bedtools tagBam; new: miso insert-dist).

| stage | old | new_t1 | new_t2 | pe_old | pe_new |
|---|---|---|---|---|---|
| cmp.SE | 10.9 s / 60 MB (n=3) | 2.6 s / 110 MB (n=3) | 2.5 s / 114 MB (n=3) |  |  |
| index.SE | 0.8 s / 38 MB (n=3) | 0.6 s / 48 MB (n=3) | 0.4 s / 49 MB (n=3) |  |  |
| pe_utils |  |  |  | 202.2 s / 676 MB (n=3) | 4.6 s / 342 MB (n=3) |
| run.SE.C2C12_MB | 397.8 s / 123 MB (n=3) | 76.2 s / 172 MB (n=3) | 41.7 s / 185 MB (n=3) |  |  |
| run.SE.C2C12_MT60h | 297.6 s / 117 MB (n=3) | 56.5 s / 144 MB (n=3) | 34.5 s / 159 MB (n=3) |  |  |
| summ.SE.C2C12_MB | 7.0 s / 55 MB (n=3) | 2.3 s / 107 MB (n=3) | 2.1 s / 109 MB (n=3) |  |  |
| summ.SE.C2C12_MT60h | 7.7 s / 58 MB (n=3) | 2.1 s / 106 MB (n=3) | 2.1 s / 112 MB (n=3) |  |  |

Pipeline total (2x insert-dist + index + 2x run + 2x summarize + compare): old ~1127 s, new t1 ~150 s (7.5x), new t2 ~92 s (12x).
Whole genome (chr19 = 3.3% of mm9 SE events): old ~9.4 h, new t2 ~45 min.

Gate: all 3 rounds x {t1,t2}: .miso byte-identical (398/398), summaries + BF identical after row sort; .insert_len byte-identical.
