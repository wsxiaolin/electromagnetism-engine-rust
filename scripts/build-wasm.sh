#!/bin/sh
set -eu

ROOT_DIR="$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)"
cd "$ROOT_DIR"

if ! command -v wasm-bindgen >/dev/null 2>&1; then
  echo "wasm-bindgen CLI is required. Install it with: cargo install wasm-bindgen-cli --locked" >&2
  exit 1
fi

cargo build --release --target wasm32-unknown-unknown
wasm-bindgen \
  --target web \
  --out-dir pkg \
  --out-name electromagnetism_engine \
  target/wasm32-unknown-unknown/release/electromagnetism_engine_rust.wasm

cat > pkg/package.json <<'EOF'
{
  "type": "module"
}
EOF
