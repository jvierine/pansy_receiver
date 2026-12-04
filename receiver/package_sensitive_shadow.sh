#!/usr/bin/env bash
# Run in an isolated Linux build checkout; publish the resulting package through Git.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"
git diff --quiet -- meteor/consensus meteor/matched_filter receiver/package_sensitive_shadow.sh
export PANSY_NATIVE_BUILD_REVISION="$(git rev-parse HEAD)"
export CARGO_BUILD_JOBS="${CARGO_BUILD_JOBS:-2}"
export CARGO_TARGET_DIR="${CARGO_TARGET_DIR:-$ROOT/target}"
cargo build --locked --release --manifest-path meteor/consensus/Cargo.toml --bin raw_sensitive --bin select_sensitive
mkdir -p replay-bin
for name in raw_sensitive select_sensitive; do
  install -m 755 "$CARGO_TARGET_DIR/release/$name" "replay-bin/${name}-x86_64"
  strip "replay-bin/${name}-x86_64"
done
printf '%s\n' "$PANSY_NATIVE_BUILD_REVISION" > replay-bin/source_commit.txt
rustc --version --verbose > replay-bin/toolchain.txt
sha256sum replay-bin/raw_sensitive-x86_64 replay-bin/select_sensitive-x86_64 > replay-bin/SHA256SUMS
cat replay-bin/SHA256SUMS
