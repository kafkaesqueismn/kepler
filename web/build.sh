#!/bin/sh
set -eu
cd "$(dirname "$0")/.."
cargo build --release --target wasm32-unknown-unknown --manifest-path web/engine/Cargo.toml
cp "${CARGO_TARGET_DIR:-web/engine/target}/wasm32-unknown-unknown/release/kepler_web.wasm" web/kepler.wasm
