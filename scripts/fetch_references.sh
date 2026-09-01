#!/bin/bash
#
# Regenerate the parity reference dumps from a Python RNAtwine checkout.
#
#     ./scripts/fetch_references.sh /path/to/RNAtwine
#
# The dumps are ~35 MB of generated floats and are NOT in this repository. The
# parity tests skip without them, so the suite runs green on a fresh clone; run
# this to turn them on. See README.md, "Parity references".
#
# Requires: the Python RNAtwine 0.44.0 source tree (with its `porting/`
# directory), python3, numpy and scipy.
#
# OMP_NUM_THREADS=1 is set for every generator. The reference values were
# produced single-threaded, and BLAS thread count changes the summation order in
# the elastic terms — enough to move the last few digits of a dumped float and
# turn an exact comparison into a near-miss.

set -euo pipefail

if [ $# -ne 1 ]; then
  echo "usage: $0 <path-to-RNAtwine>" >&2
  echo "  the Python RNAtwine 0.44.0 source tree, containing porting/" >&2
  exit 2
fi

PY_REPO="$1"
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"

if [ ! -d "$PY_REPO/porting" ]; then
  echo "error: $PY_REPO/porting does not exist." >&2
  echo "  Expected the Python RNAtwine source tree — the one with porting/dump_*.py." >&2
  exit 1
fi
if [ ! -d "$PY_REPO/src" ]; then
  echo "error: $PY_REPO/src does not exist, so PYTHONPATH=src would import nothing." >&2
  exit 1
fi
if ! python3 -c "import numpy, scipy" 2>/dev/null; then
  echo "error: numpy and scipy are required by the generators and are not importable." >&2
  echo "  Try: python3 -m pip install numpy scipy" >&2
  exit 1
fi

echo "Python repo:  $PY_REPO"
echo "Rust repo:    $REPO"
echo

CORE_REFS="$REPO/rnatwine-core/tests/refs"
PDB_REFS="$REPO/rnatwine-pdb/tests/refs"
mkdir -p "$CORE_REFS/elastic" "$CORE_REFS/kl" "$CORE_REFS/phase8" \
         "$CORE_REFS/structural" "$CORE_REFS/report" "$PDB_REFS"

cd "$PY_REPO"
export OMP_NUM_THREADS=1
export PYTHONPATH=src

# NOTE ON OUTPUT PATHS
#
# Several generators default to writing into a SIBLING `rnatwine-rs/` directory
# next to the Python repo — the layout the port was developed in, which a cloner
# will not have. Those that accept `--out` are given an explicit one below. The
# four that hardcode their destination (dump_elastic_core -> porting/
# reference_core, dump_report -> porting/reference_report, dump_pdb ->
# porting/reference_pdb, and export_elastic_refs, which reads reference_core and
# writes the sibling path) are run as-is and their output is copied afterwards.
#
# `--all` is passed only where the generator declares it; the `|| python3 ...`
# retry catches the ones that do not.

run() {
  local g="$1"; shift
  if [ ! -f "porting/$g" ]; then
    echo "error: porting/$g not found in $PY_REPO" >&2
    exit 1
  fi
  echo "==> $g $*"
  python3 "porting/$g" "$@"
}

# Parsers, structural and the main reference set take --out.
run dump_parsers.py    --out "$CORE_REFS"
run dump_structural.py --out "$CORE_REFS/structural" --all || run dump_structural.py --out "$CORE_REFS/structural"
run dump_reference.py  --out "$CORE_REFS" --all           || run dump_reference.py  --out "$CORE_REFS"
run dump_kl_terms.py   --out "$CORE_REFS/kl"
run dump_phase8.py     --out "$CORE_REFS/phase8"

# These write to fixed locations inside the Python repo.
run dump_elastic_core.py --all || run dump_elastic_core.py
run dump_report.py       --all || run dump_report.py
run dump_pdb.py          --all || run dump_pdb.py
run dump_optimiser.py

# export_elastic_refs reads porting/reference_core and writes the sibling
# rnatwine-rs path; run it, then copy from wherever it landed.
run export_elastic_refs.py || true

echo
echo "==> copying fixed-location output into $REPO"
copy_if() {  # copy_if <src dir> <dst dir> <glob>
  if compgen -G "$1/$3" > /dev/null 2>&1; then
    cp -r "$1"/$3 "$2"/ && echo "    $1/$3 -> $2"
  else
    echo "    (nothing at $1/$3)"
  fi
}
copy_if "$PY_REPO/porting/reference_report" "$CORE_REFS/report" '*.json'
# Phase 11: these used to land inside a vendored `fixtures/RNAtwine/porting/`
# tree that no longer exists — the repository ships no design data and no
# mirrored Python tree. Both the PDB dumps and the per-case construction dumps
# now go under the crate that reads them, beside the rest of its refs.
mkdir -p "$PDB_REFS/pdb" "$CORE_REFS/case"
copy_if "$PY_REPO/porting/reference_pdb" "$PDB_REFS/pdb" '*.json'
copy_if "$PY_REPO/porting/reference" "$CORE_REFS/case" '*.json'
# export_elastic_refs' sibling default, if that is where it went.
copy_if "$(dirname "$PY_REPO")/rnatwine-rs/rnatwine-core/tests/refs/elastic" "$CORE_REFS/elastic" '*.json'
copy_if "$PY_REPO/porting/reference_core" "$CORE_REFS/elastic" '*.json'

echo
echo "Done. Check what arrived:"
echo "  du -sh $CORE_REFS"
echo "Then run the suite — the parity tests stop skipping once their directory exists:"
echo "  cargo test --workspace --release"
