#!/usr/bin/env bash
# Build the Linux/WSL portable directory and its archive from this checkout.
set -euo pipefail
root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd -P)"
cd -- "$root"
cargo build --release --locked "$@"
target_dir="$(cargo metadata --format-version 1 --no-deps --locked | python3 -c 'import json,sys; print(json.load(sys.stdin)["target_directory"])')"
python3 tools/package.py linux --binary "$target_dir/release/ariadne-studio"
