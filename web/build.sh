#!/bin/sh
# Build the browser shell: the wasm module, then the JS glue the page imports.
#
#   ./web/build.sh          release build (what you want for the page)
#   ./web/build.sh debug    faster to compile, much slower to run
#
# Needs the wasm32-unknown-unknown target (rustup target add wasm32-unknown-unknown)
# and wasm-bindgen on PATH (cargo install wasm-bindgen-cli, matching the
# wasm-bindgen version in Cargo.lock).
set -eu

here=$(cd "$(dirname "$0")" && pwd)
root=$(dirname "$here")
profile=${1:-release}

if [ "$profile" = "release" ]; then
    cargo build --manifest-path "$root/Cargo.toml" -p bridge-web --target wasm32-unknown-unknown --release
    wasm="$root/target/wasm32-unknown-unknown/release/bridge_web.wasm"
else
    cargo build --manifest-path "$root/Cargo.toml" -p bridge-web --target wasm32-unknown-unknown
    wasm="$root/target/wasm32-unknown-unknown/debug/bridge_web.wasm"
fi

wasm-bindgen --target web --no-typescript \
    --out-dir "$here/pkg" --out-name bridge_web "$wasm"

echo "built $here/pkg/bridge_web.js and bridge_web_bg.wasm"
echo "serve it:  python3 -m http.server 8099 --directory $here"
echo "then open: http://127.0.0.1:8099/index.html"
