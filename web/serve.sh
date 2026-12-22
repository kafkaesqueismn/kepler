#!/bin/sh
# Opens Kepler's page at http://127.0.0.1:8741 (only reachable from this machine). Ctrl+C stops it.
cd "$(dirname "$0")"
[ -f kepler.wasm ] || ./build.sh
echo "Kepler is at http://127.0.0.1:${1:-8741}"
exec python3 -m http.server "${1:-8741}" --bind 127.0.0.1
