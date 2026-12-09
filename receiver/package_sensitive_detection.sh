#!/usr/bin/env bash
# Build the native supplemental detector in a Linux Git checkout.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"
git diff --quiet -- meteor/consensus meteor/matched_filter receiver/package_sensitive_detection.sh
export PANSY_NATIVE_BUILD_REVISION="$(git rev-parse HEAD)"
export CARGO_BUILD_JOBS="${CARGO_BUILD_JOBS:-2}"
export CARGO_TARGET_DIR="${CARGO_TARGET_DIR:-$ROOT/target}"
cargo build --locked --release --manifest-path meteor/consensus/Cargo.toml --lib --bin raw_sensitive --bin select_sensitive --bin weak_trigger --bin merge_sensitive --bin diagnostic_packet --bin audit_mode
mkdir -p replay-bin
for binary in raw_sensitive select_sensitive weak_trigger merge_sensitive diagnostic_packet audit_mode; do
  install -m755 "$CARGO_TARGET_DIR/release/$binary" "replay-bin/$binary-x86_64"
  strip "replay-bin/$binary-x86_64"
done
install -m755 "$CARGO_TARGET_DIR/release/libpansy_meteor_consensus.so" replay-bin/libpansy_meteor_consensus.so
strip replay-bin/libpansy_meteor_consensus.so
printf '%s\n' "$PANSY_NATIVE_BUILD_REVISION" > replay-bin/detection_source_commit.txt
rustc --version --verbose > replay-bin/detection_toolchain.txt
sha256sum replay-bin/{raw_sensitive,select_sensitive,weak_trigger,merge_sensitive,diagnostic_packet,audit_mode}-x86_64 replay-bin/libpansy_meteor_consensus.so > replay-bin/DETECTION_SHA256SUMS
cat replay-bin/DETECTION_SHA256SUMS
