#!/bin/sh
# Re-run every check used in the paper, one process at a time, and write the outputs to out/.
# Exits with nonzero status on the first failure. A full run takes about 8 minutes.
# Requirements: Python 3 with python-flint 0.9.0, mpmath, numpy and scipy (versions used: see README.md).
# Usage: PYTHON=/path/to/python ./run_all.sh
set -eu
cd "$(dirname "$0")"
PY=${PYTHON:-python3}
# Assertions are part of the certificate: refuse -O and PYTHONOPTIMIZE.
"$PY" -B -c 'import sys; sys.exit(0 if __debug__ else 1)' || {
    echo "Assertions are disabled (-O or PYTHONOPTIMIZE): refusing to run." >&2; exit 1; }
"$PY" -B -c 'from importlib.metadata import version as v; import sys
sys.exit(0 if v("python-flint") == "0.9.0" else 1)' || {
    echo "python-flint 0.9.0 is required." >&2; exit 1; }
# The sources must be the published ones. The recorded outputs in out/ are regenerated below.
if command -v shasum >/dev/null 2>&1; then SUM="shasum -a 256"; else SUM="sha256sum"; fi
LIST=$(grep -v '  out/' SHA256SUMS)
printf '%s\n' "$LIST" | $SUM -c - >/dev/null || { echo "Checksum mismatch." >&2; exit 1; }
echo "source checksums agree"
mkdir -p out
run() {
    name=$1
    shift
    echo "== $name"
    rm -f "out/$name.out"
    nice -n 10 "$PY" -B "$@" > "out/$name.out" 2>&1 || {
        tail -n 5 "out/$name.out" >&2; echo "FAILED: $name" >&2; exit 1; }
    tail -n 1 "out/$name.out"
}
run ext_certificate ext_certificate.py
run ext_independent_check ext_independent_check.py
run ext_tests ext_tests.py
rm -f out/exceptions_A.json out/exceptions_C.json
run check_chain chain/check_chain.py
run check_pairs chain/check_pairs.py
run check_sums chain/check_sums.py
echo "ALL CHECKS PASSED"
