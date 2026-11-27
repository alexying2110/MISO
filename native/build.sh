#!/bin/bash
# Build the Rust extension and drop it next to misopy (misopy/miso_native.abi3.so).
# Usage: native/build.sh [python]   (python used for PyO3 config; default: python3)
set -euo pipefail
cd "$(dirname "$0")"
export PYO3_PYTHON=${1:-$(command -v python3)}
export MACOSX_DEPLOYMENT_TARGET=${MACOSX_DEPLOYMENT_TARGET:-12.0}
cargo build --release -j 2
lib=target/release/libmiso_native.dylib
[ -f "$lib" ] || lib=target/release/libmiso_native.so
cp "$lib" ../misopy/miso_native.abi3.so
echo "installed misopy/miso_native.abi3.so"
