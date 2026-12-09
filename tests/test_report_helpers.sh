#!/usr/bin/env bash
# Unit tests for the report helpers that used to depend on ete3:
#   - missing taxids stay unassigned instead of consulting a taxdump;
#   - the phylogenetic signal is computed from the Newick tree with
#     Biopython, without ete3.
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT_DIR"

TMP_DIR="$(mktemp -d)"
trap 'rm -rf "$TMP_DIR"' EXIT

cat >"$TMP_DIR/tree.nwk" <<'EOF'
((A:1,B:1):1,(C:1,D:1):1);
EOF

python3 - "$TMP_DIR" <<'PY'
import importlib.util
import os
import sys

import numpy as np

tmp_dir = sys.argv[1]
spec = importlib.util.spec_from_file_location("report", "bin/report.py")
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)

# Missing taxids are explicitly marked as unassigned.  No ete3/taxdump is used.
cache = {"1": {rank: "known" for rank in mod.RANKS}}
cache = mod.resolve_missing_taxids(
    ["1", "2"], cache, os.path.join(tmp_dir, "taxonomy_cache.tsv"))
assert cache["1"]["phylum"] == "known"
assert cache["2"]["phylum"] == mod.NOT_FOUND
with open(os.path.join(tmp_dir, "taxonomy_cache.tsv")) as fh:
    assert "2\tNOT_FOUND\tNOT_FOUND\tNOT_FOUND\tNOT_FOUND\tNOT_FOUND" in fh.read()

# Tree signal uses Bio.Phylo.  The synthetic tree has four leaves and three
# nodes with at least two leaves: the two cherries and the root.
keys = ["A", "B", "C", "D"]
present = np.array([
    [1, 1],
    [1, 0],
    [0, 1],
    [0, 0],
], dtype=float)
taxon_of = {"phylum": np.array(["P1", "P1", "P2", "P2"], dtype=object)}
result = mod.tree_signal(
    os.path.join(tmp_dir, "tree.nwk"), keys, present, ["g1", "g2"],
    taxon_of, min_clade_size=2, alpha=0.05)

assert result["n_leaves"] == 4, result
assert result["n_tests"] == 3, result
assert set(result["table"]["gene"]) == {"g1", "g2"}, result["table"]
assert set(result["table"]["n_leaves"]) == {4}, result["table"]
PY

echo "PASS: report taxonomy/tree helpers work without ete3"
