#!/bin/sh
set -eu

WASM_BINDGEN_VERSION="0.2.130"
ROOT_DIR="$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)"
cd "$ROOT_DIR"

if ! command -v wasm-bindgen >/dev/null 2>&1; then
  echo "wasm-bindgen CLI ${WASM_BINDGEN_VERSION} is required. Install it with: cargo install wasm-bindgen-cli --version ${WASM_BINDGEN_VERSION} --locked --jobs 2" >&2
  exit 1
fi

actual_wasm_bindgen_version="$(wasm-bindgen --version)"
expected_wasm_bindgen_version="wasm-bindgen ${WASM_BINDGEN_VERSION}"
if [ "$actual_wasm_bindgen_version" != "$expected_wasm_bindgen_version" ]; then
  echo "Expected ${expected_wasm_bindgen_version}, found ${actual_wasm_bindgen_version}. Install the pinned version with: cargo install wasm-bindgen-cli --version ${WASM_BINDGEN_VERSION} --locked --jobs 2" >&2
  exit 1
fi

cargo build --locked --release --target wasm32-unknown-unknown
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
