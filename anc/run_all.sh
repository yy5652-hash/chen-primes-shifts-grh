#!/bin/sh
# Recompute the certificates offline. Set PYTHON to the installed Python environment.
set -eu
cd "$(dirname "$0")"
case "${1-}" in
    "") mode=all ;;
    --v1-only) mode=v1 ;;
    --v2-only) mode=v2 ;;
    *) echo "Usage: PYTHON=/path/to/python $0 [--v1-only|--v2-only]" >&2; exit 2 ;;
esac
if [ "$#" -gt 1 ]; then
    echo "Expected at most one replay option." >&2
    exit 2
fi
PY=${PYTHON:-python3}
"$PY" -B -c 'import sys; sys.exit(0 if __debug__ else 1)' || {
    echo "Assertions are disabled (-O or PYTHONOPTIMIZE): refusing to run." >&2; exit 1; }
"$PY" -B -c 'from importlib.metadata import version as v; import sys
sys.exit(0 if v("python-flint") == "0.9.0" else 1)' || {
    echo "python-flint 0.9.0 is required." >&2; exit 1; }

if command -v shasum >/dev/null 2>&1; then
    grep -v '  out/' SHA256SUMS | shasum -a 256 -c - >/dev/null
else
    grep -v '  out/' SHA256SUMS | sha256sum -c - >/dev/null
fi
echo "source checksums agree"
mkdir -p out

# Keep the lower priority where supported, and keep the certificate logs portable.
run_python() {
    "$PY" -B "$@"
}
if nice_message=$(nice -n 10 true 2>&1) && [ -z "$nice_message" ]; then
    run_python() { nice -n 10 "$PY" -B "$@"; }
fi

run() {
    name=$1
    output=$2
    shift 2
    echo "== $name"
    run_python "$@" > "$output" 2>&1 || {
        tail -n 8 "$output" >&2; echo "FAILED: $name" >&2; exit 1; }
    tail -n 1 "$output"
}

if [ "$mode" != v2 ]; then
    run ext_certificate out/ext_certificate.out ext_certificate.py
    run ext_independent_check out/ext_independent_check.out ext_independent_check.py
    run ext_tests out/ext_tests.out ext_tests.py
    run check_chain out/check_chain.out chain/check_chain.py
    run check_pairs out/check_pairs.out chain/check_pairs.py
    run check_sums out/check_sums.out chain/check_sums.py
    echo "VERSION 1 CHECKS PASSED"
fi

if [ "$mode" != v1 ]; then
    build_dir=$(mktemp -d "$PWD/.replay.XXXXXXXX")
    trap 'rm -f "$build_dir/slab_native.so"; rmdir "$build_dir"' EXIT
    trap 'exit 1' HUP INT TERM
    CHEN_SLAB_NATIVE="$build_dir/slab_native.so"
    export CHEN_SLAB_NATIVE
    if command -v cc >/dev/null 2>&1 &&
        cc -O3 -std=c11 -shared -fPIC -o "$CHEN_SLAB_NATIVE" slab.c; then
        echo "using native exact-integer sweeps, with Python fallback on overflow"
    else
        rm -f "$CHEN_SLAB_NATIVE"
        echo "using Python exact-integer sweeps"
    fi
    run check out/v2_certificate.log check.py
    if [ "$(tail -n 1 out/v2_certificate.log)" != "ALL REQUESTED CHECKS PASSED" ]; then
        echo "Missing completion marker in the version 2 certificate." >&2
        exit 1
    fi
    echo "VERSION 2 CHECKS PASSED"
fi
echo "ALL CHECKS PASSED"
