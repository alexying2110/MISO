#!/bin/bash
# Correctness gate: run the refactored MISO on smoke (+ bench with --bench) and
# diff against the golden outputs of the original MISO 0.5.4 (seed 1).
#   bench/check.sh            # smoke: 40 SE events x 2 samples (~1 min)
#   bench/check.sh --bench    # + bench: 262 SE events x 2 samples (~10 min with -t 2)
# Paths are those of the optimizer workspace (see bench/run_new.sh).
set -euo pipefail
ROOT=/Users/yingalex/code/optimizer/miso
HERE=$(cd "$(dirname "$0")" && pwd)
sets="smoke"; [ "${1:-}" = "--bench" ] && sets="smoke bench"
status=0
for s in $sets; do
  THREADS=2 MISO_REPO=$(dirname "$HERE") "$HERE/run_new.sh" "$s" 1 "$ROOT/bench/out/check/$s" cli > /dev/null
  echo "== $s"; python3 "$HERE/gate.py" "$ROOT/baseline/golden/$s/seed1" "$ROOT/bench/out/check/$s" || status=1
done
exit $status
