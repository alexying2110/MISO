#!/bin/bash
# Run the REFACTORED MISO (py3, this fork) on a data set, mirroring
# baseline/COMMANDS.sh step by step (legacy entry points), so outputs can be
# diffed against the golden outputs.
#
# Usage: bench/run_new.sh <smoke|bench|bench_other> <seed> [outdir] [mode]
#   mode = legacy (default: miso --run / summarize_miso / compare_miso)
#        | cli    (new `miso run|summarize|compare` subcommands)
set -euo pipefail
SET=${1:?set}; SEED=${2:?seed}
ROOT=/Users/yingalex/code/optimizer/miso
OUT=${3:-$ROOT/bench/out/$SET/seed$SEED}
MODE=${4:-legacy}
ENV=/Users/yingalex/code/optimizer/.mamba/envs/miso-dev
REPO=${MISO_REPO:-$ROOT/repo}
export PYTHONPATH=$REPO:$REPO/pysplicing
PY=$ENV/bin/python
D=$ROOT/data
SETTINGS=$ROOT/baseline/miso_settings.txt
READ_LEN=100
INS=$ROOT/baseline/insert-dist      # golden insert lengths (pe_utils gated separately)

case $SET in
  smoke) EVENTS="SE:$D/events/SE.smoke.gff3" ;;
  bench) EVENTS="SE:$D/events/SE.chr19.gff3" ;;
  bench_other) EVENTS="A3SS:$D/events/A3SS.chr19.gff3 A5SS:$D/events/A5SS.chr19.gff3 RI:$D/events/RI.chr19.gff3 MXE:$D/events/MXE.chr19.gff3" ;;
esac
SAMPLES="C2C12_MB C2C12_MT60h"
rm -rf "$OUT"; mkdir -p "$OUT"
T() { /usr/bin/time -l -o "$OUT/time.$1.txt" "${@:2}"; }

for ev in $EVENTS; do
  t=${ev%%:*}; gff=${ev#*:}
  T index.$t $PY -m misopy.index_gff --index "$gff" "$OUT/index/$t" > "$OUT/index.$t.log" 2>&1
  for s in $SAMPLES; do
    hdr=$(head -1 "$INS/$s.chr19.fixed.bam.insert_len")
    mean=$(echo "$hdr" | sed 's/.*mean=\([^,]*\),.*/\1/')
    sd=$(echo "$hdr" | sed 's/.*sdev=\([^,]*\),.*/\1/')
    if [ "$MODE" = cli ]; then
      T run.$t.$s $PY -m misopy.cli.main run "$D/bam/$s.chr19.fixed.bam" -e "$OUT/index/$t" \
        -o "$OUT/miso/$t/$s" -r $READ_LEN -p "$mean" "$sd" -t ${THREADS:-1} -s "$SEED" \
        --settings "$SETTINGS" > "$OUT/run.$t.$s.log" 2>&1
    else
      T run.$t.$s $PY -m misopy.miso --run "$OUT/index/$t" "$D/bam/$s.chr19.fixed.bam" \
        --output-dir "$OUT/miso/$t/$s" --read-len $READ_LEN --paired-end "$mean" "$sd" \
        -p 1 --seed "$SEED" --settings-filename "$SETTINGS" > "$OUT/run.$t.$s.log" 2>&1
    fi
    T summ.$t.$s $PY -m misopy.summarize_miso --summarize-samples "$OUT/miso/$t/$s" \
      "$OUT/summary/$t/$s" > "$OUT/summ.$t.$s.log" 2>&1
  done
  T cmp.$t $PY -m misopy.compare_miso --compare-samples "$OUT/miso/$t/C2C12_MB" \
    "$OUT/miso/$t/C2C12_MT60h" "$OUT/compare/$t" > "$OUT/cmp.$t.log" 2>&1
done
echo "done: $OUT"
