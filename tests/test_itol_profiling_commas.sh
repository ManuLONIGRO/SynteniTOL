#!/usr/bin/env bash
# Regression test for a comma inside the organism key of itol_profiling.txt.
#
# iTOL CSV has no quoting, so a strain such as "DC30,IBRC_10041,KCTC_4046"
# makes the row longer than the FIELD_LABELS list.  read_profiling() must
# split the trailing N values from the key instead of assuming fields[0] is
# the whole key.  No pipeline run is needed.
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT_DIR"

TMP_DIR="$(mktemp -d)"
trap 'rm -rf "$TMP_DIR"' EXIT

cat >"$TMP_DIR/itol_profiling.txt" <<'EOF'
DATASET_BINARY
SEPARATOR COMMA
DATASET_LABEL,Gene profiling
COLOR,#ff0000
FIELD_SHAPES,1,1
FIELD_LABELS,geneA,geneB
FIELD_COLORS,#0000FF,#FF0000
DATA
100|Species_one|strainA|NA|1,1,-1
200|Species_two|DC30,IBRC_10041,KCTC_4046|NA|1,-1,1
EOF

python3 - "$TMP_DIR/itol_profiling.txt" <<'PY'
import importlib.util
import sys

path = sys.argv[1]
spec = importlib.util.spec_from_file_location(
    "report", "bin/report.py")
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)

genes, keys, matrix = mod.read_profiling(path)
assert genes == ["geneA", "geneB"], genes
assert keys == [
    "100|Species_one|strainA|NA|1",
    "200|Species_two|DC30,IBRC_10041,KCTC_4046|NA|1",
], keys
expected = [[1.0, 0.0], [0.0, 1.0]]
assert matrix.tolist() == expected, matrix.tolist()
# The taxid extraction used later by the report must still work.
assert keys[1].split("|")[0] == "200", keys[1]
PY

echo "PASS: read_profiling() keeps commas inside the organism key"
