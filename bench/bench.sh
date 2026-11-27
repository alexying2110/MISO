#!/bin/bash
# Back-to-back timing of the original (py2.7/Rosetta) and refactored MISO on the
# bench set (262 chr19 SE events x 2 samples), 3 rounds, plus pe_utils on one
# sample. Each round: old pipeline, then new pipeline (1 worker), then new (2 workers).
# Results: bench/results/<round>/<variant>/time.*.txt ; summary via bench/summarize_times.py
set -uo pipefail
ROOT=/Users/yingalex/code/optimizer/miso
R=$ROOT/bench/results
ENVO=/Users/yingalex/code/optimizer/.mamba/envs/miso-orig
ENVN=/Users/yingalex/code/optimizer/.mamba/envs/miso-dev
SNAP=${MISO_REPO:-$ROOT/repo}
BAM=$ROOT/data/bam/C2C12_MB.chr19.fixed.bam
CONST=$ROOT/data/const/ensGene67.chr19.min_1000.const_exons.gff
mkdir -p "$R"
for i in 1 2 3; do
  # full pipelines
  $ROOT/baseline/COMMANDS.sh bench 1 "$R/$i/old" > /dev/null 2>&1
  MISO_REPO=$SNAP $ROOT/bench/run_new.sh bench 1 "$R/$i/new_t1" cli > /dev/null 2>&1
  MISO_REPO=$SNAP THREADS=2 $ROOT/bench/run_new.sh bench 1 "$R/$i/new_t2" cli > /dev/null 2>&1
  # insert-length distribution (one sample)
  rm -rf "$R/$i/pe_old" "$R/$i/pe_new"; mkdir -p "$R/$i/pe_old" "$R/$i/pe_new"
  PATH=$ENVO/bin:$PATH /usr/bin/time -l -o "$R/$i/pe_old/time.pe_utils.txt" arch -x86_64 $ENVO/bin/python \
    $ENVO/bin/pe_utils --compute-insert-len "$BAM" "$CONST" --output-dir "$R/$i/pe_old" > /dev/null 2>&1
  PYTHONPATH=$SNAP:$SNAP/pysplicing /usr/bin/time -l -o "$R/$i/pe_new/time.pe_utils.txt" $ENVN/bin/python \
    -m misopy.cli.main insert-dist "$BAM" -c "$CONST" -o "$R/$i/pe_new/out" > /dev/null 2>&1
done
echo bench-done
