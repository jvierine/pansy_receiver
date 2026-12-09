#!/usr/bin/env bash
# Separate display tools from frozen scientific detector binaries.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
export CARGO_TARGET_DIR="${CARGO_TARGET_DIR:-$ROOT/target}"
export CARGO_BUILD_JOBS="${CARGO_BUILD_JOBS:-2}"
cd "$ROOT"
cargo build --locked --release --manifest-path meteor/consensus/Cargo.toml --bin diagnostic_packet --bin search_diagnostic
mkdir -p monitor-bin
for name in diagnostic_packet search_diagnostic; do
    install -m755 "$CARGO_TARGET_DIR/release/$name" "monitor-bin/$name-x86_64"
    strip "monitor-bin/$name-x86_64"
done
sha256sum monitor-bin/*-x86_64 > monitor-bin/SHA256SUMS
git rev-parse HEAD > monitor-bin/source_commit.txt
