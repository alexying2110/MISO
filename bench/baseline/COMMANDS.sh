#!/bin/bash
# Golden outputs from the ORIGINAL, unmodified MISO 0.5.4 (bioconda misopy, py2.7,
# osx-64 under Rosetta). Python sources are identical to yarden/MISO@b714021.
#
# Usage: baseline/COMMANDS.sh <set> <seed> [outroot]
#   set  = smoke | bench | bench_other   (see data/SOURCES.md)
#   seed = integer; per-event re-seeding via baseline/seedhook/sitecustomize.py
set -euo pipefail
SET=${1:?set}; SEED=${2:?seed}
ROOT=/Users/yingalex/code/optimizer/miso
OUT=${3:-$ROOT/baseline/golden/$SET/seed$SEED}
export MAMBA_ROOT_PREFIX=/Users/yingalex/code/optimizer/.mamba
ENV=$MAMBA_ROOT_PREFIX/envs/miso-orig
# miso --run spawns `python run_miso.py`, so the env's python must be first on PATH.
export PATH=$ENV/bin:$PATH
export PYTHONPATH=$ROOT/baseline/seedhook
export MISO_SEED=$SEED
PY="arch -x86_64 $ENV/bin/python"
BIN=$ENV/bin
D=$ROOT/data
SETTINGS=$ROOT/baseline/miso_settings.txt     # == upstream default settings file
READ_LEN=100

case $SET in
  smoke) EVENTS="SE:$D/events/SE.smoke.gff3" ;;
  bench) EVENTS="SE:$D/events/SE.chr19.gff3" ;;
  bench_other) EVENTS="A3SS:$D/events/A3SS.chr19.gff3 A5SS:$D/events/A5SS.chr19.gff3 RI:$D/events/RI.chr19.gff3 MXE:$D/events/MXE.chr19.gff3" ;;
esac
SAMPLES="C2C12_MB C2C12_MT60h"

rm -rf "$OUT"; mkdir -p "$OUT"
T() { /usr/bin/time -l -o "$OUT/time.$1.txt" "${@:2}"; }

# 1. insert length distribution (paired-end) from long constitutive exons
for s in $SAMPLES; do
  if [ ! -f "$ROOT/baseline/insert-dist/$s.chr19.fixed.bam.insert_len" ]; then
    mkdir -p "$ROOT/baseline/insert-dist"
    T pe_utils.$s $PY $BIN/pe_utils --compute-insert-len "$D/bam/$s.chr19.fixed.bam" \
      "$D/const/ensGene67.chr19.min_1000.const_exons.gff" \
      --output-dir "$ROOT/baseline/insert-dist" > "$OUT/pe_utils.$s.log" 2>&1
  fi
done

for ev in $EVENTS; do
  t=${ev%%:*}; gff=${ev#*:}
  # 2. index
  T index.$t $PY $BIN/index_gff --index "$gff" "$OUT/index/$t" > "$OUT/index.$t.log" 2>&1
  for s in $SAMPLES; do
    hdr=$(head -1 "$ROOT/baseline/insert-dist/$s.chr19.fixed.bam.insert_len")
    mean=$(echo "$hdr" | sed 's/.*mean=\([^,]*\),.*/\1/')
    sd=$(echo "$hdr" | sed 's/.*sdev=\([^,]*\),.*/\1/')
    # 3. run (1 process; per-event seeding makes output independent of -p)
    T run.$t.$s $PY $BIN/miso --run "$OUT/index/$t" "$D/bam/$s.chr19.fixed.bam" \
      --output-dir "$OUT/miso/$t/$s" --read-len $READ_LEN --paired-end "$mean" "$sd" \
      -p 1 --settings-filename "$SETTINGS" > "$OUT/run.$t.$s.log" 2>&1
    # 4. summarize
    T summ.$t.$s $PY $BIN/summarize_miso --summarize-samples "$OUT/miso/$t/$s" \
      "$OUT/summary/$t/$s" > "$OUT/summ.$t.$s.log" 2>&1
  done
  # 5. compare
  T cmp.$t $PY $BIN/compare_miso --compare-samples "$OUT/miso/$t/C2C12_MB" \
    "$OUT/miso/$t/C2C12_MT60h" "$OUT/compare/$t" > "$OUT/cmp.$t.log" 2>&1
done
echo "done: $OUT"
