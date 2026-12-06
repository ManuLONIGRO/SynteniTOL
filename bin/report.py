#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
report.py
=========

Phylogenetic and taxonomic analysis of a gene set, and of how much those
genes co-occur in the same organisms, based on the binary profiling dataset
exported for iTOL (DATASET_BINARY).

The report also integrates the operon-aware intergenic-distance analysis from
analysis/operon_intergenic_distance.py: it walks the synteny context of the
gene of interest (GOI) on the same strand and measures how many panel genes
are retained around it.  The GOI is the synteny reference of the run:
--query_profile when present in run_command.txt, otherwise the first gene in
--cogs.  synteny.log is always read from the results directory, so no
--synteny-log option is needed.

The analysis answers seven questions:

  1. Where are the genes?      -> gene breadth across the five ranks
                                   (domain, kingdom, phylum, class, order).
  2. Do they travel together?  -> genome-level co-occurrence (Fisher exact on
                                   the presence/absence matrix over all
                                   organisms) plus taxon-level co-occurrence.
  3. Do the groups travel together?
                                -> the same genes regrouped into the
                                   --color_by_group groups, tested globally
                                   and again inside each phylum, so that a
                                   shared evolutionary history can be
                                   separated from a genuine association.
  4. Is that signal phylogenetic?
                                -> for every gene, the best supported clade of
                                   the tree that carries it.
  5. Is it structured?         -> Bray-Curtis clustering of the taxa, and the
                                   coherence of the groups defined by the
                                   pipeline (--color_by_group).
  6. Can overlapping modules be scored?
                                -> optional user-defined modules read from
                                   syntenitol_modules.tsv or --modules; this
                                   is independent of --color_by_group and can
                                   combine overlapping gene sets.
  7. Are the genes in an operon?
                                -> same-strand walk around the GOI, stopping at
                                   an opposite-strand gene or at an intergenic
                                   gap larger than --max-gap; figures by
                                   --ranks, filled by --color-by.

The only required argument is the results directory produced by SynteniTOL.
Every input is read from there and the report is written there; optional flags
control the operon figures:

    python3 bin/report.py /path/to/results
    python3 bin/report.py          # current directory
    python3 bin/report.py results --max-gap 300 --ranks phylum,order \
        --color-by phylum --operon-min-org 10

Output (prefixed with "syntenitol_report").  Only the two reports stay in the
results directory; every TSV table goes to tsv/ and every figure to figures/:

    syntenitol_report.html                report with the figures embedded
    syntenitol_report.txt                 plain-text summary
    tsv/<prefix>_gene_breadth.tsv
    tsv/<prefix>_gene_presence_matrix.tsv
    tsv/<prefix>_cooccurrence_genome.tsv
    tsv/<prefix>_cooccurrence_taxa.tsv
    tsv/<prefix>_group_definitions.tsv
    tsv/<prefix>_group_prevalence.tsv
    tsv/<prefix>_group_cooccurrence.tsv
    tsv/<prefix>_tree_signal.tsv
    tsv/<prefix>_taxon_order.tsv
    tsv/<prefix>_group_coherence.tsv
    tsv/<prefix>_group_completeness.tsv
    tsv/<prefix>_module_definitions.tsv
    tsv/<prefix>_module_presence.tsv
    tsv/<prefix>_module_summary.tsv
    tsv/<prefix>_module_relationship.tsv
    tsv/<prefix>_operon_distances_long.tsv
    tsv/<prefix>_operon_distances_wide.tsv
    tsv/<prefix>_operon_summary.tsv
    tsv/<prefix>_operon_summary_by_rank.tsv
    tsv/<prefix>_taxid_map.tsv
    tsv/<prefix>_taxonomy_cache.tsv
    figures/fig01_*.png ... figures/fig20_*.png
    figures/fig01_*.svg ... figures/fig20_*.svg

Each figure is written twice: as a PNG (raster preview, embedded in the HTML
report) and as an SVG (vector copy, for editing in Inkscape or Illustrator).
Text in the SVG is kept as text (svg.fonttype="none"), not converted to paths.

Results directories written by older versions, where these tables lived in
the results directory itself, are migrated to tsv/ on the next run.  Existing
files in tsv/ are never overwritten by the migration.

An optional module definition file (``syntenitol_modules.tsv`` in the
results directory, or --modules FILE) adds a second, module-oriented
reading.  The file format is documented in README.md.  A module is a set of
steps; each step is satisfied by any of its alternative profiles and a module
is present when enough steps are.  Modules can share an alternative group, in
which case only the best route counts.  This is independent of
--color_by_group, so overlapping modules can be scored without changing the
pipeline groups.

The protein-level table of the pipeline (dataframe.tsv, in the same results
directory) adds two more outputs, the copy number per genome and the genomic
linkage around a focus gene:

    <prefix>_profile_specificity.tsv
    <prefix>_genomic_linkage.tsv

Taxonomy comes either from itol_fasta_taxid_map.tsv (when the auxiliary
itol_fasta_taxid_colors.py was run) or, more commonly, from df_complete.tsv +
taxonomy.tsv, which are always produced by the pipeline.  Nothing outside the
results directory is read except the local NCBI taxdump (used to resolve the
handful of taxids that are missing from the taxonomy).
"""

from __future__ import annotations

import argparse
import base64
import importlib.util
import os
import re
import shlex
import sys
import tempfile
from collections import Counter

import numpy as np
import pandas as pd

import matplotlib

matplotlib.use("Agg")
# Keep SVG text as editable text boxes instead of converting it to paths.
matplotlib.rcParams["svg.fonttype"] = "none"
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

from scipy.cluster.hierarchy import dendrogram, leaves_list, linkage
from scipy.spatial.distance import pdist
from scipy.stats import fisher_exact, hypergeom

# ---------------------------------------------------------------------------
# Analysis parameters (edit here if needed; the command line stays simple)
# ---------------------------------------------------------------------------
RANKS = ["domain", "kingdom", "phylum", "class", "order"]  # taxonomic ranks analysed
# The Bray-Curtis dendrogram is reported as a tree and as a leaf order only:
# cutting it into a fixed number of clusters would impose an arbitrary grouping
# that has no meaning outside the dataset it was chosen for.
MIN_CLADE_SIZE = 20    # min. leaves for a tree node to count as an enriched clade
ALPHA = 0.05           # Fisher exact threshold (p-values are Bonferroni-corrected)
TOP_PAIRS = 50         # co-occurring pairs listed in the report
TOP_PAIRS_FIG = 20     # pairs labelled in the co-occurrence summary figure
MIN_PAIR_FIG_SUPPORT = 3  # min. shared genomes for a pair in that figure
MIN_TAXON_SIZE = 5     # taxa with fewer organisms than this are flagged as
                        # "small" in the outputs; they are kept, never pooled,
                        # so no resolution is lost.

# The phylum dendrogram is drawn only for taxa with at least this many
# genomes.  The long tail of small (mostly Candidatus) phyla makes the tree
# unreadable, and it is still reported in tsv/<prefix>_taxon_order.tsv.
FIG_CLUSTER_MIN_GENOMES = 10
MIN_EXCLUSIVE_PRESENCE = 10  # a pair counts as mutually exclusive when both
                        # genes are present in at least this many genomes and
                        # yet never in the same one
NOT_FOUND = "NOT_FOUND"

# ---------------------------------------------------------------------------
# Groups (the evolutionary reading of the co-occurrence)
# ---------------------------------------------------------------------------
# The report has exactly one source of categories: --color_by_group, the
# synteny groups that the user defined for the run.  There is no hardcoded
# gene-set block, so the report works for any gene set.  The grouping is read
# from run_command.txt, where a group may carry a name:
#
#     --color_by_group "ModuleA:gene1-gene2,ModuleB:gene3-gene4-gene5"
#
# A group without a name is reported as "Group N".  Without --color_by_group
# the whole set is one group, "All profiles".
#
# A group counts as present in an organism when at least GROUP_MIN_FRACTION of
# its genes are present.  With the default 2/3 that means "both genes" for a
# two-gene group and "at least 3 of 4" for a four-gene group.
GROUP_MIN_FRACTION = 2.0 / 3.0

# A phylum needs this many organisms to enter the within-phylum test, the
# control that removes the differences between phyla from the association.
GROUP_PHYLUM_MIN = 40

# Genomic linkage: the neighbourhood of the focus gene is measured from the
# protein-level table, and a gene counts as linked when it lies at most
# LINKAGE_MAX_CDS coding sequences away from it.  The focus is the synteny
# reference: --query_profile when present, otherwise the first gene in
# --cogs.  --gene_order and --color_by_group do not choose that reference.
LINKAGE_MAX_CDS = 5

# A profile whose median copy number reaches this value is reported as a
# superfamily profile: it matches a whole protein family, not one enzyme, so
# its presence/absence cannot be read as a single function.
BROAD_PROFILE_MIN_COPIES = 2.5

# Optional: a tab-separated module definition file.  It is independent of
# --color_by_group and allows overlapping gene sets, which the pipeline groups
# cannot represent because they are disjoint.
MODULE_FILE = "syntenitol_modules.tsv"

# Files read from the results directory (all names are fixed except the tree,
# which the pipeline writes as tree_<input>_<run_id>.nwk).
PROFILING_FILE = "itol_profiling.txt"
RUN_COMMAND_FILE = "run_command.txt"
SYNTENY_FILE = "synteny.log"
OPERON_SCRIPT_NAME = "operon_intergenic_distance.py"
OPERON_MAX_GAP_DEFAULT = 300
OPERON_RANKS_DEFAULT = "phylum,order"
OPERON_COLOR_BY_DEFAULT = "phylum"
OPERON_MIN_ORG_DEFAULT = 10
# Taxonomy: either the map written by the auxiliary itol_fasta_taxid_colors.py,
# or the two files the pipeline always produces (df_complete.tsv maps the taxid
# of the FASTA header to the assembly, taxonomy.tsv maps the assembly to the
# ranks).  The second option is used when the map is absent.
TAXID_MAP_FILE = "itol_fasta_taxid_map.tsv"
DF_COMPLETE_FILE = "df_complete.tsv"
TAXONOMY_FILE = "taxonomy.tsv"
# Optional: the protein-level table of the pipeline.  When present it adds the
# copy-number (profile specificity) and genomic-linkage analyses; when absent
# those two parts of the report are simply skipped.
DATAFRAME_FILE = "dataframe.tsv"

OUTPUT_PREFIX = "syntenitol_report"

# Every table this script writes.  They all live in tsv/ so that the results
# directory itself keeps only the two reports (plus the pipeline inputs).
OUTPUT_TSVS = [
    "gene_breadth.tsv", "gene_presence_matrix.tsv",
    "cooccurrence_genome.tsv", "cooccurrence_taxa.tsv",
    "tree_signal.tsv", "taxon_order.tsv",
    "group_coherence.tsv", "group_completeness.tsv",
    "group_definitions.tsv", "group_prevalence.tsv",
    "group_cooccurrence.tsv", "genomic_linkage.tsv",
    "profile_specificity.tsv", "module_definitions.tsv",
    "module_presence.tsv", "module_summary.tsv",
    "module_relationship.tsv", "operon_distances_long.tsv",
    "operon_distances_wide.tsv", "operon_summary.tsv",
    "operon_summary_by_rank.tsv", "taxid_map.tsv", "taxonomy_cache.tsv",
]

# Optional NCBI taxdump, used only to resolve the few taxids that are missing
# from the taxonomy map.  The first existing candidate is used; when none is
# found those organisms simply stay unassigned.  The environment variable
# TAXDUMP_FILE overrides the search.
TAXDUMP_NAME = "taxdump.tar.gz"

# Embedded fallback palette (Glasbey et al. 2007), used only when the
# repository's bin/color_palettes.py cannot be located.
FALLBACK_PALETTE = [
    "#0000FF", "#FF0000", "#00FF00", "#000033", "#FF00B6", "#005300",
    "#FFD300", "#009FFF", "#9A4D42", "#00FFBE", "#783FC1", "#1F9698",
    "#FFACFD", "#B1CC71", "#F1085C", "#FE8F42", "#DD00FF", "#201A01",
    "#720055", "#766C95", "#02AD24", "#C8FF00", "#886C00", "#FFB79F",
    "#858567", "#A10300", "#14F9FF", "#00479E", "#DC5E93", "#93D4FF",
    "#004CFF", "#F2F318",
]

# Colours of the kingdoms in the phylum dendrogram.  Fixed on purpose: a
# kingdom must keep the same colour across runs, and these hues are not used
# by the group palette of the prevalence heatmaps.  The NCBI 2024 kingdom
# names are listed first; any other kingdom gets a fallback colour and the
# unresolved taxa (NOT_FOUND) are always grey.
KINGDOM_COLORS = {
    "Bacillati": "#2E6FB7",
    "Pseudomonadati": "#D1495B",
    "Methanobacteriati": "#2E7D32",
    "Thermoproteati": "#EF6C00",
    "Promethearchaeati": "#6A1B9A",
    "Nanobdellati": "#00838F",
    "Thermotogati": "#8D6E63",
    "Fusobacteriati": "#C2185B",
    "Nitrososphaerati": "#7CB342",
    NOT_FOUND: "#7F7F7F",
}
UNKNOWN_KINGDOM_COLOR = "#4E4E4E"

FIG_NUMBER = {"domain": 9, "kingdom": 18, "phylum": 2, "class": 10, "order": 11}


# ---------------------------------------------------------------------------
# Small helpers
# ---------------------------------------------------------------------------
def die(msg):
    sys.stderr.write("ERROR: %s\n" % msg)
    sys.exit(1)


def info(msg):
    print(msg, flush=True)


def warn(msg):
    sys.stderr.write("WARNING: %s\n" % msg)


def find_taxdump():
    """Locate the NCBI taxdump archive, or return None.

    The search is relative so that the script keeps working when it is
    copied to another directory.
    """
    here = os.path.dirname(os.path.abspath(__file__))
    candidates = [
        os.environ.get("TAXDUMP_FILE"),
        os.path.join(os.getcwd(), TAXDUMP_NAME),
        os.path.join(here, TAXDUMP_NAME),
        os.path.join(os.path.expanduser("~"), TAXDUMP_NAME),
    ]
    for path in candidates:
        if path and os.path.isfile(path):
            return path
    return None


def load_palette(n):
    """Return n distinct categorical colours, preferring the repo palette."""
    here = os.path.dirname(os.path.abspath(__file__))
    candidates = [
        os.path.join(here, "color_palettes.py"),
        os.path.join(here, "..", "..", "bin", "color_palettes.py"),
    ]
    for path in candidates:
        if not os.path.isfile(path):
            continue
        try:
            spec = importlib.util.spec_from_file_location("color_palettes", path)
            mod = importlib.util.module_from_spec(spec)
            spec.loader.exec_module(mod)
            return list(mod.categorical_colors(n))
        except Exception:
            break
    if n <= len(FALLBACK_PALETTE):
        return FALLBACK_PALETTE[:n]
    extra = []
    for i in range(n - len(FALLBACK_PALETTE)):
        extra.append("#%02X%02X%02X" % (int((37 * (i + 1)) % 256),
                                         int((91 * (i + 1) + 60) % 256),
                                         int((149 * (i + 1) + 120) % 256)))
    return FALLBACK_PALETTE + extra


def find_input(filename, search_dirs, what):
    """Locate a required input file; fail with an explicit message."""
    for directory in search_dirs:
        candidate = os.path.join(directory, filename)
        if os.path.isfile(candidate):
            return os.path.abspath(candidate)
    searched = "\n".join("    %s" % os.path.join(d, filename) for d in search_dirs)
    die("could not find the %s (%s).\nSearched:\n%s" % (what, filename, searched))


def find_optional(filename, search_dirs):
    """Locate an optional input file, or return None."""
    return find_input(filename, search_dirs, "file") if any(
        os.path.isfile(os.path.join(d, filename)) for d in search_dirs) else None


def find_tree(workdir):
    """Locate the Newick tree in the results directory.

    The pipeline names it tree_<input>_<run_id>.nwk, so the file name varies
    between runs.  When a folder holds more than one (for example after a
    re-run), the most recently modified one is used.
    """
    found = [os.path.join(workdir, name)
             for name in os.listdir(workdir)
             if name.endswith(".nwk") and
             os.path.isfile(os.path.join(workdir, name))]
    if not found:
        die("no Newick tree (*.nwk) found in %s" % workdir)
    found = sorted(found, key=os.path.getmtime, reverse=True)
    if len(found) > 1:
        warn("several *.nwk files found; using the most recent one: %s"
             % found[0])
        for path in found[1:]:
            warn("  ignored: %s" % path)
    return os.path.abspath(found[0])


def move_legacy_tsvs(outdir, tsvdir, prefix):
    """Move TSV outputs written by older versions into the tsv/ directory.

    Only the known output names are touched, and a file is never overwritten:
    when tsv/ already holds the same table, the older copy in the results
    directory is left in place.
    """
    moved = 0
    for name in OUTPUT_TSVS:
        src = os.path.join(outdir, "%s_%s" % (prefix, name))
        dst = os.path.join(tsvdir, "%s_%s" % (prefix, name))
        if os.path.isfile(src) and not os.path.exists(dst):
            os.replace(src, dst)
            moved += 1
    if moved:
        info("[tables] moved %d legacy TSV file(s) to %s" % (moved, tsvdir))


def unique(seq):
    """Return seq without duplicates, preserving the original order."""
    seen = set()
    out = []
    for item in seq:
        if item not in seen:
            seen.add(item)
            out.append(item)
    return out


def normalise_leaf(header):
    """Same transformation make_tree.nf applies to build the leaf names."""
    return re.sub(r"[:(),]", "_", header)


def read_run_command(path):
    """Parse the pipeline command line into {flag: value}."""
    with open(path) as fh:
        tokens = shlex.split(fh.read())
    out = {}
    for i, tok in enumerate(tokens):
        if tok.startswith("--") and i + 1 < len(tokens):
            out[tok[2:]] = tokens[i + 1]
    return out


def synteny_reference(run_cmd):
    """Profile used as the reference for the synteny plots.

    This mirrors main.nf: ``--query_profile`` wins when present, otherwise the
    first gene in ``--cogs`` is used.  ``--gene_order`` and
    ``--color_by_group`` only order and group the profiles; they do not choose
    the synteny reference.
    """
    query = (run_cmd.get("query_profile") or "").strip()
    if query:
        return query
    cogs = [g.strip() for g in (run_cmd.get("cogs") or "").split(",")
            if g.strip()]
    return cogs[0] if cogs else None


# ---------------------------------------------------------------------------
# Operon-aware intergenic distances (reuses analysis/operon_intergenic_distance.py)
# ---------------------------------------------------------------------------
def find_operon_module():
    """Locate the standalone operon script next to this report."""
    here = os.path.dirname(os.path.abspath(__file__))
    candidates = [
        os.path.join(here, "..", "analysis", OPERON_SCRIPT_NAME),
        os.path.join(here, "analysis", OPERON_SCRIPT_NAME),
        os.path.join(os.getcwd(), "analysis", OPERON_SCRIPT_NAME),
    ]
    for path in candidates:
        if os.path.isfile(path):
            return os.path.abspath(path)
    return None


def load_operon_module(path):
    """Import the operon script as a module without running its main()."""
    spec = importlib.util.spec_from_file_location(
        "operon_intergenic_distance", path)
    if spec is None or spec.loader is None:
        raise ImportError("cannot load %s" % path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def operon_taxonomy_map(keys, taxon_of):
    """Map every taxid of the profiling file to its rank names."""
    mapping = {}
    for i, key in enumerate(keys):
        taxid = str(key).split("|")[0]
        if taxid not in mapping:
            mapping[taxid] = {rank: taxon_of[rank][i] for rank in RANKS}
    return mapping


def add_operon_taxonomy(df, taxid_map, taxid_col="taxid"):
    """Add the report taxonomy columns to an operon table."""
    if df is None or df.empty:
        return df
    out = df.copy()
    if taxid_col not in out.columns:
        if "organism" not in out.columns:
            return out
        out[taxid_col] = (out["organism"].astype(str)
                          .str.split("|").str[0])
    for rank in RANKS:
        out[rank] = out[taxid_col].map(
            lambda tid: taxid_map.get(str(tid), {}).get(rank, "unassigned"))
    return out


def operon_summary_by_rank(summary_df, ranks):
    """Aggregate the per-organism operon summary by taxonomic rank."""
    if summary_df is None or summary_df.empty:
        return pd.DataFrame()
    rows = []
    for rank in ranks:
        if rank not in summary_df.columns:
            continue
        values = summary_df[rank].fillna("unassigned").astype(str)
        for taxon in sorted(set(values) - {"unassigned"}):
            sub = summary_df[values == taxon]
            rows.append({
                "rank": rank,
                "taxon": taxon,
                "n_organisms": int(len(sub)),
                "median_n_total": float(sub["n_total"].median()),
                "mean_n_total": float(sub["n_total"].mean()),
                "pct_no_retained": 100.0 * float((sub["n_total"] == 0).mean()),
                "median_operon_span_bp": float(sub["operon_span_bp"].median()),
            })
    return pd.DataFrame(rows)


def compute_operon_analysis(workdir, run_cmd, genes, keys, taxon_of,
                            max_gap, ranks):
    """Run the operon analysis for the synteny reference of the run.

    The GOI is --query_profile when present in run_command.txt, otherwise the
    first gene in --cogs.  synteny.log is always read from the results
    directory.  Any problem is reported as ``reason`` and leaves the rest of
    the report untouched.
    """
    synteny_path = os.path.join(workdir, SYNTENY_FILE)
    result = {
        "summary": pd.DataFrame(),
        "long": pd.DataFrame(),
        "wide": pd.DataFrame(),
        "by_rank": pd.DataFrame(),
        "goi": None,
        "missing_goi": 0,
        "reason": None,
        "synteny_path": synteny_path,
    }
    if not os.path.isfile(synteny_path):
        result["reason"] = "synteny.log not found in %s" % workdir
        return result

    goi = synteny_reference(run_cmd)
    result["goi"] = goi
    if not goi:
        result["reason"] = ("no --query_profile or --cogs in %s"
                            % RUN_COMMAND_FILE)
        return result
    if goi not in set(genes):
        result["reason"] = ("GOI %s is not among the FIELD_LABELS of %s"
                            % (goi, PROFILING_FILE))
        return result

    operon_path = find_operon_module()
    if not operon_path:
        result["reason"] = ("analysis/%s not found next to report.py"
                            % OPERON_SCRIPT_NAME)
        return result

    try:
        operon = load_operon_module(operon_path)
        contexts = operon.parse_context_file(synteny_path)
        if not contexts:
            result["reason"] = "no contexts parsed from %s" % synteny_path
            return result
        reference_start = operon.infer_reference_start(contexts, goi)
        long_df, summary_df, missing_goi = operon.build_long_table(
            contexts, goi, set(genes) - {goi}, reference_start,
            max_gap if max_gap and max_gap > 0 else None,
            strand_filter=True)
        if summary_df.empty and missing_goi:
            result["missing_goi"] = missing_goi
            result["reason"] = ("GOI %s not found in any synteny context"
                                % goi)
            return result
        wide_df = operon.build_wide_table(long_df, summary_df)
        taxid_map = operon_taxonomy_map(keys, taxon_of)
        long_df = add_operon_taxonomy(long_df, taxid_map)
        summary_df = add_operon_taxonomy(summary_df, taxid_map)
        wide_df = add_operon_taxonomy(wide_df, taxid_map)
        result.update({
            "long": long_df,
            "summary": summary_df,
            "wide": wide_df,
            "by_rank": operon_summary_by_rank(summary_df, ranks),
            "missing_goi": missing_goi,
        })
        info("[operon] GOI %s, %d contexts, %d organisms processed"
             % (goi, len(contexts), len(summary_df)))
        if missing_goi:
            warn("[operon] GOI not found in %d context(s)" % missing_goi)
        missing_tax = sorted({
            str(t) for t in summary_df.get("taxid", [])
            if str(t) not in taxid_map})
        if missing_tax:
            warn("[operon] %d taxid(s) have no taxonomy in the report: %s"
                 % (len(missing_tax), ", ".join(missing_tax[:10])))
    except Exception as exc:
        result["reason"] = "operon analysis failed: %s" % exc
        warn("[operon] %s" % result["reason"])
    return result


def profile_sources(run_cmd):
    """Map every requested profile to its origin (COG or custom HMM).

    Custom names follow the pipeline rule: the file name without ``.hmm`` and
    without the optional ``profile_`` prefix (main.nf).  Only used to label
    the profiles in the report; the profiles that are really analysed are the
    FIELD_LABELS of the profiling file.
    """
    cogs = [g.strip() for g in run_cmd.get("cogs", "").split(",") if g.strip()]
    custom = []
    for raw in run_cmd.get("custom_hmm_profiles", "").split(","):
        name = os.path.basename(raw.strip())
        if not name:
            continue
        name = re.sub(r"\.hmm$", "", name)
        name = re.sub(r"^profile_", "", name)
        custom.append(name)
    source = {}
    for gene in cogs:
        source.setdefault(gene, "COG")
    for gene in custom:
        source.setdefault(gene, "custom HMM")
    return source, cogs, custom


def parse_groups(spec):
    """Parse --color_by_group into [(name_or_None, [genes]), ...].

    The pipeline syntax is a comma-separated list of groups, each group a
    hyphen-separated list of genes::

        gene1-gene2,gene3

    An optional name may be given before the members, separated by the first
    colon::

        ModuleA:gene1-gene2,ModuleB:gene3-gene4-gene5

    The first colon wins, so names may contain any other character (spaces
    included, as long as the whole value is quoted on the command line).  A
    colon cannot appear inside a gene name, and a comma cannot appear inside
    a name or a gene.  Groups keep the order of the command line; a group
    without a name is left as None and numbered later.
    """
    groups = []
    seen_genes = {}
    seen_names = {}
    if not spec:
        return groups
    for raw in spec.split(","):
        token = raw.strip()
        if not token:
            continue
        if ":" in token:
            name, members_spec = token.split(":", 1)
            name = name.strip() or None
        else:
            name, members_spec = None, token
        members = [p.strip() for p in members_spec.split("-") if p.strip()]
        if not members:
            continue
        if name:
            if name in seen_names:
                warn("name %r is used by more than one --color_by_group group; "
                     "the next one is renamed" % name)
                seen_names[name] += 1
                name = "%s#%d" % (name, seen_names[name])
            else:
                seen_names[name] = 1
        kept = []
        for gene in members:
            if gene in seen_genes:
                warn("%s appears in more than one --color_by_group group; it "
                     "is kept only in the first one" % gene)
                continue
            seen_genes[gene] = True
            kept.append(gene)
        if kept:
            groups.append((name, kept))
    return groups


def read_profiling(path):
    """Read an iTOL DATASET_BINARY file.

    Returns (genes_in_file_order, organism_keys, presence_matrix) where the
    matrix is 0/1 with 1 meaning "gene present".

    An iTOL CSV dataset has no quoting, so a comma inside the organism key
    (a strain such as "DC30,IBRC_10041,KCTC_4046") makes the row longer than
    the others.  The number of FIELD_LABELS is the only reliable reference:
    the last N fields are the values and everything before them is the key.
    """
    with open(path) as fh:
        lines = fh.read().splitlines()
    try:
        data_at = lines.index("DATA")
    except ValueError:
        die("%s is not an iTOL dataset (no DATA section found)" % path)

    genes = None
    for line in lines[:data_at]:
        if line.startswith("FIELD_LABELS,"):
            genes = line.split(",")[1:]
    if not genes:
        die("%s has no FIELD_LABELS row" % path)

    keys, rows = [], []
    n_genes = len(genes)
    for line in lines[data_at + 1:]:
        if not line.strip():
            continue
        fields = line.split(",")
        if len(fields) < n_genes + 1:
            die("%s: data row has %d fields but %d genes are declared: %s"
                % (path, len(fields), n_genes, fields[0]))
        # Commas inside the key are kept in it; only the trailing values are
        # the presence data.
        key = ",".join(fields[:len(fields) - n_genes])
        values = fields[len(fields) - n_genes:]
        keys.append(key)
        rows.append([1.0 if float(v) > 0 else 0.0 for v in values])
    if not rows:
        die("%s contains no data rows" % path)
    matrix = np.vstack(rows)
    if matrix.shape[1] != n_genes:
        die("%s: %d fields per row but %d FIELD_LABELS"
            % (path, matrix.shape[1], n_genes))
    return genes, keys, matrix


def read_taxid_map(path):
    """Read the header/taxid/rank table produced by itol_fasta_taxid_colors.py.

    Older maps were written before kingdom was part of RANKS: the missing
    column is added as NOT_FOUND here and filled later from taxonomy.tsv when
    possible.
    """
    df = pd.read_csv(path, sep="\t", dtype=str)
    required = {"header", "taxid"} | (set(RANKS) - {"kingdom"})
    missing = required - set(df.columns)
    if missing:
        die("%s is missing the columns %s" % (path, ", ".join(sorted(missing))))
    for rank in RANKS:
        if rank not in df.columns:
            df[rank] = NOT_FOUND
    return df


def build_taxid_map(workdir):
    """Build the taxid -> rank table from df_complete.tsv + taxonomy.tsv.

    Both files are produced by every SynteniTOL run.  ``df_complete.tsv``
    maps the taxid written in the FASTA header (``local_taxid``) to the
    assembly, and ``taxonomy.tsv`` holds one row per rank for each assembly.
    The result has the same columns as itol_fasta_taxid_map.tsv, so the rest
    of the analysis does not need to know where the taxonomy came from.
    Returns None when the two files (or the expected columns) are missing.
    """
    df_complete = os.path.join(workdir, DF_COMPLETE_FILE)
    taxonomy = os.path.join(workdir, TAXONOMY_FILE)
    if not (os.path.isfile(df_complete) and os.path.isfile(taxonomy)):
        return None

    organisms = pd.read_csv(df_complete, sep="\t", dtype=str)
    if not {"local_taxid", "assembly"} <= set(organisms.columns):
        return None
    tax = pd.read_csv(taxonomy, sep="\t", dtype=str)
    if not {"assembly", "scientific_name", "rank"} <= set(tax.columns):
        return None

    # The local taxid identifies the organism, so one assembly is enough.
    asm_of_taxid = (organisms.dropna(subset=["local_taxid", "assembly"])
                    .drop_duplicates("local_taxid")
                    .set_index("local_taxid")["assembly"])
    rank_of = {}
    for rank in RANKS:
        rows = tax[tax["rank"] == rank]
        rank_of[rank] = dict(zip(rows["assembly"], rows["scientific_name"]))

    records = []
    for taxid, assembly in asm_of_taxid.items():
        rec = {"header": taxid, "leaf": taxid, "taxid": str(taxid)}
        for rank in RANKS:
            rec[rank] = rank_of[rank].get(assembly, NOT_FOUND)
        records.append(rec)
    out = pd.DataFrame(records)
    info("[taxonomy] built the taxid map from %s + %s (%d taxids)"
         % (DF_COMPLETE_FILE, TAXONOMY_FILE, len(out)))
    return out


def fill_kingdom_from_taxonomy(taxid_map, workdir):
    """Complete a missing kingdom column from df_complete.tsv + taxonomy.tsv.

    The optional itol_fasta_taxid_map.tsv can predate the kingdom rank.  When
    the pipeline's taxonomy files are available, recover kingdom by taxid so
    that the kingdom heatmap is still populated.
    """
    if taxid_map is None or "kingdom" not in taxid_map.columns:
        return taxid_map
    missing = (taxid_map["kingdom"].isna() |
               (taxid_map["kingdom"] == NOT_FOUND))
    if not missing.any():
        return taxid_map
    built = build_taxid_map(workdir)
    if built is None or "kingdom" not in built.columns:
        return taxid_map
    kingdom_of = (built.dropna(subset=["taxid"])
                  .drop_duplicates("taxid")
                  .set_index("taxid")["kingdom"])
    recovered = taxid_map.loc[missing, "taxid"].map(kingdom_of).fillna(NOT_FOUND)
    taxid_map.loc[missing, "kingdom"] = recovered
    n_recovered = int((taxid_map.loc[missing, "kingdom"] != NOT_FOUND).sum())
    if n_recovered:
        info("[taxonomy] recovered kingdom for %d taxid(s) from %s + %s"
             % (n_recovered, DF_COMPLETE_FILE, TAXONOMY_FILE))
    return taxid_map


def load_taxonomy_cache(path):
    """Read a taxid -> rank cache file into {taxid: {rank: name}}."""
    cache = {}
    if not path or not os.path.isfile(path):
        return cache
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            rec = dict(zip(header, line.rstrip("\n").split("\t")))
            tid = rec.get("taxid", "")
            if tid.isdigit():
                cache[tid] = {r: rec.get(r, NOT_FOUND) for r in RANKS}
    return cache


def resolve_missing_taxids(taxids, cache, taxdump, out_cache_path):
    """Resolve taxids that are not in the taxonomy map using NCBI.

    The cache is read from (in order) an existing output cache and the cache
    written by itol_fasta_taxid_colors.py, so a second run needs no taxdump
    access at all.
    """
    pending = sorted({t for t in taxids if t not in cache})
    if not pending:
        return cache

    from ete3 import NCBITaxa

    kwargs = {}
    if taxdump and os.path.isfile(taxdump):
        kwargs = {"taxdump_file": taxdump}
    else:
        info("  [!] no taxdump available; %d taxid(s) stay unresolved"
             % len(pending))
        for tid in pending:
            cache[tid] = {r: NOT_FOUND for r in RANKS}
        return cache

    # ete3 writes syn.tab / merged.tab / taxa.tab into the CWD while it
    # parses the taxdump: build it in a scratch directory instead.
    cwd = os.getcwd()
    scratch = tempfile.mkdtemp(prefix="itol_taxdump_")
    try:
        os.chdir(scratch)
        ncbi = NCBITaxa(**kwargs)
    finally:
        os.chdir(cwd)
        for leftover in ("syn.tab", "merged.tab", "taxa.tab"):
            path = os.path.join(scratch, leftover)
            if os.path.exists(path):
                os.remove(path)
        try:
            os.rmdir(scratch)
        except OSError:
            pass

    for tid in pending:
        rec = {r: NOT_FOUND for r in RANKS}
        try:
            lineage = ncbi.get_lineage(int(tid))
            rank_map = ncbi.get_rank(lineage)
            names = ncbi.get_taxid_translator(lineage)
            for node in lineage:
                rank = rank_map.get(node)
                if rank in RANKS:
                    rec[rank] = names.get(node, NOT_FOUND)
        except Exception as exc:
            info("  [!] taxid %s: %s" % (tid, exc))
        cache[tid] = rec

    if out_cache_path:
        with open(out_cache_path, "w") as fh:
            fh.write("taxid\t" + "\t".join(RANKS) + "\n")
            for tid in sorted(cache, key=lambda x: (not x.isdigit(), x)):
                fh.write(tid + "\t" +
                         "\t".join(cache[tid].get(r, NOT_FOUND) for r in RANKS) +
                         "\n")
    return cache


def phi_coefficient(n11, n10, n01, n00):
    """Phi (Matthews) correlation coefficient of a 2x2 table."""
    denom = np.sqrt(float(n11 + n10) * float(n01 + n00) *
                    float(n11 + n01) * float(n10 + n00))
    if denom == 0:
        return float("nan")
    return (n11 * n00 - n10 * n01) / denom


def taxon_kingdom_map(rank, taxon_of):
    """Kingdom composition of every taxon of `rank`.

    Returns ``{taxon: {...}}`` with the most frequent kingdom of the genomes
    assigned to that taxon (so a taxon can always be painted with one colour),
    the counts per kingdom, the number of genomes and the fraction of the
    dominant kingdom.  ``mixed`` flags the rare case of a taxon gathering
    genomes from more than one kingdom, which normally means that a taxon name
    is reused in two lineages or that a taxid -> assembly join is wrong; it is
    reported instead of hidden behind a single colour.
    """
    kingdom_of = taxon_of.get("kingdom")
    if kingdom_of is None:
        return {}
    composition = {}
    for taxon, kingdom in zip(taxon_of[rank], kingdom_of):
        if taxon == "unassigned":
            continue
        if not kingdom or kingdom in (NOT_FOUND, "unassigned"):
            kingdom = NOT_FOUND
        composition.setdefault(taxon, Counter())[kingdom] += 1
    out = {}
    for taxon, counts in composition.items():
        n = int(sum(counts.values()))
        kingdom, best = counts.most_common(1)[0]
        out[taxon] = {
            "kingdom": kingdom,
            "counts": dict(counts),
            "n_genomes": n,
            "fraction": best / float(n) if n else float("nan"),
            "mixed": len(counts) > 1,
        }
    return out


def kingdom_palette(kingdoms):
    """Stable colour for every kingdom, grey for the unresolved ones."""
    names = sorted(set(k for k in kingdoms if k))
    palette = {}
    unknown = []
    for name in names:
        if name in KINGDOM_COLORS:
            palette[name] = KINGDOM_COLORS[name]
        else:
            unknown.append(name)
    for name, colour in zip(unknown, load_palette(max(1, len(unknown)))):
        palette[name] = colour
    return palette


# ---------------------------------------------------------------------------
# Group-level co-occurrence
# ---------------------------------------------------------------------------
def association(a, b):
    """Fold enrichment and Fisher p-value for two boolean vectors.

    Returns (fold, p, n_both, n_expected).  Fold and p are NaN when either
    vector is constant, because the 2x2 table is then degenerate.
    """
    a = np.asarray(a, dtype=bool)
    b = np.asarray(b, dtype=bool)
    n = len(a)
    na, nb = int(a.sum()), int(b.sum())
    if n == 0 or na in (0, n) or nb in (0, n):
        return float("nan"), float("nan"), 0, float("nan")
    both = int((a & b).sum())
    expected = na * nb / float(n)
    p = fisher_exact([[both, na - both], [nb - both, n - na - nb + both]])[1]
    return (both / expected if expected else float("nan")), p, both, expected


def group_presence(present, genes, groups, min_fraction):
    """Binary group matrix per organism.

    A group is present when at least `min_fraction` of its genes are present.
    A group is used only when *every* one of its genes is in the profiling
    file: a group that lost members would silently measure a different set,
    so it is skipped and reported instead of being redefined.  Without any
    usable group the whole gene set is one implicit group.
    """
    index = {g: i for i, g in enumerate(genes)}
    columns = {}
    resolved = []
    skipped = []
    for name, members in groups:
        missing = [g for g in members if g not in index]
        if missing:
            skipped.append({"group": name, "missing": ",".join(missing)})
            continue
        need = int(np.ceil(min_fraction * len(members)))
        values = present[:, [index[g] for g in members]].sum(axis=1) >= need
        columns[name] = values
        resolved.append({"group": name, "genes": ",".join(members),
                         "n_genes": len(members), "n_required": need})
    if not columns and groups:
        # keep the section meaningful instead of empty: the whole set as one
        # group, flagged as such in the definitions table
        members = list(genes)
        need = int(np.ceil(min_fraction * len(members)))
        columns["All profiles"] = present.sum(axis=1) >= need
        resolved.append({"group": "All profiles", "genes": ",".join(members),
                         "n_genes": len(members), "n_required": need})
    return (pd.DataFrame(columns), pd.DataFrame(resolved),
            pd.DataFrame(skipped))


def _module_cell(row, name):
    """Read an optional cell from a module definition row as stripped text."""
    value = row[name] if name in row.index else ""
    if value is None or (isinstance(value, float) and np.isnan(value)):
        return ""
    return str(value).strip()


def _module_bool(value):
    return str(value).strip().lower() in {"1", "true", "yes", "y", "t"}


def read_module_definitions(path):
    """Read a tab-separated module definition file.

    Required columns: ``module`` and ``steps``.  A step is a list of
    alternative profiles separated by ``|``; different steps are separated by
    ``;``.  Optional columns are ``min_steps`` (default: all steps), ``weight``,
    ``alternative_group``, ``required``, ``scores`` and ``description``.

    ``scores`` is a comma-separated list of score names.  Modules sharing an
    ``alternative_group`` are alternative routes: only the best one is used
    for the score, rather than summing them as independent evidence.
    """
    df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    missing = {"module", "steps"} - set(df.columns)
    if missing:
        die("%s is missing required column(s): %s"
            % (path, ", ".join(sorted(missing))))
    definitions = []
    for _, row in df.iterrows():
        name = _module_cell(row, "module")
        if not name:
            continue
        raw_steps = _module_cell(row, "steps")
        steps = []
        for raw_step in raw_steps.split(";"):
            alternatives = [g.strip() for g in raw_step.split("|") if g.strip()]
            if alternatives:
                steps.append(alternatives)
        if not steps:
            warn("module %s has no steps; skipped" % name)
            continue
        try:
            min_steps = int(_module_cell(row, "min_steps") or len(steps))
        except ValueError:
            warn("module %s has a non-integer min_steps; using all steps" % name)
            min_steps = len(steps)
        min_steps = max(1, min(min_steps, len(steps)))
        try:
            weight = float(_module_cell(row, "weight") or 1.0)
        except ValueError:
            weight = 1.0
        scores = [s.strip() for s in _module_cell(row, "scores").split(",")
                  if s.strip()]
        definitions.append({
            "module": name,
            "steps": steps,
            "raw_steps": raw_steps,
            "min_steps": min_steps,
            "weight": weight,
            "alternative_group": _module_cell(row, "alternative_group") or None,
            "required": _module_bool(_module_cell(row, "required")),
            "scores": scores,
            "description": _module_cell(row, "description"),
        })
    return definitions


def module_presence(present, genes, definitions):
    """Evaluate every module in every organism.

    Returns ``(module_df, fraction_df, definitions_df)``.  A step is present
    when any of its alternative profiles is present.  A module is present when
    at least ``min_steps`` of its available steps are present.  Steps whose
    profiles are absent from the profiling file are marked unavailable instead
    of being silently counted as absent.
    """
    index = {g: i for i, g in enumerate(genes)}
    n_org = present.shape[0]
    module_columns = {}
    fraction_columns = {}
    definition_rows = []
    for definition in definitions:
        name = definition["module"]
        step_available = []
        step_present = []
        available_steps = []
        missing_steps = []
        for step in definition["steps"]:
            available = [g for g in step if g in index]
            missing = [g for g in step if g not in index]
            available_steps.append("|".join(available))
            missing_steps.append("|".join(missing))
            step_available.append(bool(available))
            if available:
                step_present.append(
                    present[:, [index[g] for g in available]].any(axis=1))
            else:
                step_present.append(np.zeros(n_org, dtype=bool))
        n_available = int(sum(step_available))
        if step_present:
            n_present = np.vstack(step_present).sum(axis=0).astype(int)
        else:
            n_present = np.zeros(n_org, dtype=int)
        evaluable = n_available >= definition["min_steps"]
        is_present = evaluable & (n_present >= definition["min_steps"])
        if evaluable and n_available:
            fraction = n_present / float(n_available)
        else:
            fraction = np.full(n_org, np.nan)
        module_columns[name] = is_present
        fraction_columns[name] = fraction
        missing_flat = [gene for step in missing_steps
                        for gene in step.split("|") if gene]
        definition_rows.append({
            "module": name,
            "steps": definition["raw_steps"],
            "min_steps": definition["min_steps"],
            "weight": definition["weight"],
            "alternative_group": definition["alternative_group"] or "",
            "required": definition["required"],
            "scores": ",".join(definition["scores"]),
            "n_steps": len(definition["steps"]),
            "n_steps_available": n_available,
            "available_steps": ";".join(step if step else "-"
                                        for step in available_steps),
            "missing_steps": ",".join(unique(missing_flat)),
            "description": definition["description"],
        })
    module_df = pd.DataFrame(module_columns, index=range(n_org))
    fraction_df = pd.DataFrame(fraction_columns, index=range(n_org))
    return module_df, fraction_df, pd.DataFrame(definition_rows)


def module_scores(module_df, fraction_df, definitions):
    """Collapse alternative modules and score every requested score group.

    For each score name in the ``scores`` column, modules are grouped by
    ``alternative_group`` (or by their own name when they have none), the best
    route of each group is retained, and the score is the weighted mean of the
    group fractions.  The status of a score is ``complete`` when all required
    groups are present, ``partial`` when only some are, ``absent`` when none
    are, and ``not_evaluable`` when a required group has no usable profile in
    the panel.
    """
    score_labels = []
    for definition in definitions:
        for score in definition["scores"]:
            if score not in score_labels:
                score_labels.append(score)
    if not score_labels:
        return pd.DataFrame(index=module_df.index), [], {}

    output = {}
    score_groups = {}
    weight_of = {d["module"]: d["weight"] for d in definitions}
    for score in score_labels:
        modules = [d for d in definitions if score in d["scores"]]
        groups = {}
        for definition in modules:
            key = definition["alternative_group"] or definition["module"]
            groups.setdefault(key, []).append(definition["module"])
        required = {d["alternative_group"] or d["module"]
                    for d in modules if d["required"]}
        score_groups[score] = {"groups": groups, "required": required}
        values = []
        statuses = []
        n_required_present = []
        for i in module_df.index:
            group_fractions = []
            group_weights = []
            group_present = {}
            group_evaluable = {}
            for key, names in groups.items():
                fractions = [(name, fraction_df.at[i, name]) for name in names]
                usable = [(name, value) for name, value in fractions
                          if pd.notna(value)]
                if usable:
                    best_name, best_value = max(usable, key=lambda item: item[1])
                    group_fractions.append(float(best_value))
                    group_weights.append(float(weight_of.get(best_name, 1.0)))
                    group_evaluable[key] = True
                else:
                    group_evaluable[key] = False
                group_present[key] = any(bool(module_df.at[i, name])
                                         for name in names)
            finite = [(value, weight) for value, weight in
                      zip(group_fractions, group_weights)
                      if np.isfinite(value)]
            if finite:
                values_finite = [value for value, _ in finite]
                weights_finite = [weight for _, weight in finite]
                if sum(weights_finite) > 0:
                    score_value = float(np.average(values_finite,
                                                   weights=weights_finite))
                else:
                    score_value = float(np.mean(values_finite))
            else:
                score_value = float("nan")
            if required and not all(group_evaluable.get(key, False)
                                    for key in required):
                status = "not_evaluable"
            elif required and all(group_present.get(key, False)
                                  for key in required):
                status = "complete"
            elif (any(group_present.get(key, False) for key in required)
                  or (np.isfinite(score_value) and score_value > 0)):
                status = "partial"
            else:
                status = "absent"
            values.append(score_value)
            statuses.append(status)
            n_required_present.append(
                int(sum(group_present.get(key, False) for key in required)))
        output["%s_score" % score] = values
        output["%s_status" % score] = statuses
        output["%s_n_required_present" % score] = n_required_present
        output["%s_n_required" % score] = len(required)
    return pd.DataFrame(output, index=module_df.index), score_labels, score_groups


def module_summary(module_df, fraction_df, scores_df, taxon_of, score_labels):
    """Summarise score status and mean score for every taxon and rank."""
    rows = []
    for rank in RANKS:
        values = taxon_of[rank]
        for taxon in sorted(set(values) - {"unassigned"}):
            mask = values == taxon
            n = int(mask.sum())
            if not n:
                continue
            for score in score_labels:
                status = scores_df.loc[mask, "%s_status" % score]
                rec = {"rank": rank, "taxon": taxon, "n_organisms": n,
                       "score": score}
                for state in ("complete", "partial", "absent",
                              "not_evaluable"):
                    count = int((status == state).sum())
                    rec["n_%s" % state] = count
                    rec["pct_%s" % state] = 100.0 * count / n
                rec["mean_score"] = float(
                    scores_df.loc[mask, "%s_score" % score].mean())
                rows.append(rec)
    return pd.DataFrame(rows)


def module_relationship(scores_df, taxon_of, score_labels):
    """Count the joint status of the first two scores for every taxon."""
    if len(score_labels) < 2:
        return pd.DataFrame()
    first, second = score_labels[:2]
    a = "%s_status" % first
    b = "%s_status" % second
    rows = []
    for rank in RANKS:
        values = taxon_of[rank]
        for taxon in sorted(set(values) - {"unassigned"}):
            mask = values == taxon
            n = int(mask.sum())
            if not n:
                continue
            sub = scores_df.loc[mask, [a, b]]
            for (status_a, status_b), count in sub.groupby([a, b]).size().items():
                rows.append({
                    "rank": rank, "taxon": taxon,
                    "%s_status" % first: status_a,
                    "%s_status" % second: status_b,
                    "n_organisms": int(count),
                    "pct": 100.0 * int(count) / n,
                })
    return pd.DataFrame(rows)


def module_organism_table(keys, taxon_of, module_df, fraction_df, scores_df,
                          definitions):
    """Per-organism table of module presence, fractions and score status."""
    table = pd.DataFrame({"organism_key": keys})
    for rank in RANKS:
        table[rank] = taxon_of[rank]
    for definition in definitions:
        name = definition["module"]
        table[name] = module_df[name].values
        table["%s_fraction" % name] = fraction_df[name].values
    for column in scores_df.columns:
        table[column] = scores_df[column].values
    return table


def group_by_taxon(groups, taxon_of, rank, min_organisms=1):
    """Percentage of the genomes of each taxon in which each group is present."""
    values = taxon_of[rank]
    taxa = sorted(set(values) - {"unassigned"})
    rows = []
    for taxon in taxa:
        mask = values == taxon
        n = int(mask.sum())
        if n < min_organisms:
            continue
        rec = {"taxon": taxon, "n_organisms": n}
        for name in groups.columns:
            rec[name] = 100.0 * groups[name].values[mask].mean()
        rows.append(rec)
    return pd.DataFrame(rows)


def group_cooccurrence(groups, taxon_of, min_phylum, alpha):
    """Co-occurrence of every group pair, globally and within phyla.

    The global fold uses all organisms.  The within-phylum fold is computed
    separately inside every phylum with at least `min_phylum` organisms whose
    two groups are both non-constant, and summarised by its median and by the
    number of phyla in which the pair is significant with fold > 2.  A pair
    that is enriched globally but not within phyla is explained by the
    taxonomic composition rather than by the genes themselves.
    """
    names = list(groups.columns)
    phylum = taxon_of["phylum"]
    phyla = [t for t in pd.unique(phylum) if t != "unassigned"]
    rows = []
    for i, a in enumerate(names):
        for b in names[i + 1:]:
            fold, p, both, expected = association(groups[a].values,
                                                  groups[b].values)
            if np.isnan(fold) and np.isnan(p):
                continue
            folds = []
            n_sig = 0
            for taxon in phyla:
                mask = phylum == taxon
                if int(mask.sum()) < min_phylum:
                    continue
                f, pp, _, _ = association(groups[a].values[mask],
                                          groups[b].values[mask])
                if np.isnan(f) or np.isnan(pp):
                    continue
                folds.append(f)
                if pp < alpha and f > 2.0:
                    n_sig += 1
            rows.append({
                "group_a": a, "group_b": b,
                "n_both": both, "n_expected": expected,
                "fold_global": fold,
                # like the gene-level table, keep the ranking when the exact
                # p-value underflows the double precision floor
                "p_global": max(p, 1e-300),
                "n_phyla_tested": len(folds),
                "n_phyla_enriched": n_sig,
                "fold_within_phylum": float(np.median(folds)) if folds else float("nan"),
            })
    out = pd.DataFrame(rows)
    if out.empty:
        return out
    out["p_bonferroni"] = (out["p_global"] * len(out)).clip(upper=1.0)
    # "survives" = the association is still there once the phyla are compared
    # with themselves (at least two independent phyla) rather than across them.
    out["survives_phyla"] = out["n_phyla_enriched"] >= 2
    out["excludes"] = (out["n_both"] == 0) & (out["n_expected"] >= 5)
    order = out["fold_global"].fillna(0).sort_values(ascending=False).index
    return out.loc[order].reset_index(drop=True)


def read_protein_table(path):
    """Read the protein-level table of the pipeline (one row per hit)."""
    df = pd.read_csv(path, sep="\t", dtype=str)
    # Most runs call the profile column "gene"; accept "profile" as well.
    if "gene" not in df.columns and "profile" in df.columns:
        df = df.rename(columns={"profile": "gene"})
    needed = {"taxid", "locus_tag", "protein_id", "gene"}
    missing = needed - set(df.columns)
    if missing:
        warn("%s is missing the columns %s; skipping the protein-level "
             "analyses" % (path, ", ".join(sorted(missing))))
        return None
    df = df.drop_duplicates()
    if "evalue" in df.columns:
        df["evalue"] = pd.to_numeric(df["evalue"], errors="coerce")
        # one row per protein: the best hit, as in the pipeline
        df = df.sort_values("evalue").drop_duplicates("protein_id")
    else:
        df = df.drop_duplicates("protein_id")
    # The locus tag ends in a numeric index that is unique inside an assembly,
    # so "prefix + index" identifies both the assembly and the gene position.
    df["prefix"] = df["locus_tag"].str.replace(r"\d+$", "", regex=True)
    df["assembly"] = (df["taxid"].astype(str) + "|" +
                      df["prefix"].astype(str))
    df["asm_code"] = pd.factorize(df["assembly"])[0]
    df["pos"] = pd.to_numeric(df["locus_tag"].str.extract(r"(\d+)$")[0],
                              errors="coerce")
    return df


def profile_specificity(df, genes, min_copies):
    """Copies per genome of every gene, to separate markers from superfamilies.

    A gene detected in several copies in most genomes indicates an HMM profile
    that matches a whole protein superfamily rather than a single enzyme.
    """
    if df is None:
        return pd.DataFrame()
    sub = df[df["gene"].isin(genes)]
    if sub.empty:
        return pd.DataFrame()
    copies = (sub.groupby(["asm_code", "gene"]).size()
              .unstack(fill_value=0))
    rows = []
    for gene in genes:
        if gene not in copies.columns:
            continue
        values = copies[gene]
        detected = values[values > 0]
        rows.append({
            "gene": gene,
            "n_assemblies": int(len(detected)),
            "pct_single_copy": 100.0 * float((detected == 1).mean()),
            "median_copies": float(np.median(detected)),
            "max_copies": int(detected.max()),
        })
    out = pd.DataFrame(rows)
    if out.empty:
        return out
    out["profile_class"] = np.where(
        out["median_copies"] >= min_copies, "superfamily",
        np.where(out["median_copies"] >= 1.5, "broad", "marker"))
    out["informative"] = out["profile_class"] == "marker"
    return out.sort_values("median_copies", ascending=False).reset_index(drop=True)


def genomic_linkage(df, genes, focus, max_cds):
    """Percentage of genomes in which a gene sits next to the focus gene.

    The distance is counted in coding sequences along the assembly.  The
    background is the median over all genes, so a gene at background is no
    closer to the focus gene than an average gene of the set.
    """
    if df is None or focus not in set(df["gene"]):
        return pd.DataFrame()
    sub = df[df["gene"].isin(list(genes) + [focus])].dropna(subset=["pos"])
    focus_pos = (sub[sub["gene"] == focus][["asm_code", "pos"]]
                 .rename(columns={"pos": "focus_pos"}))
    other = sub[sub["gene"] != focus][["asm_code", "gene", "pos"]]
    if focus_pos.empty or other.empty:
        return pd.DataFrame()
    merged = other.merge(focus_pos, on="asm_code", how="inner")
    if merged.empty:
        return pd.DataFrame()
    merged["distance"] = (merged["pos"] - merged["focus_pos"]).abs()
    per_assembly = (merged.groupby(["asm_code", "gene"], observed=True)
                    ["distance"].min().reset_index())
    out = (per_assembly.groupby("gene")["distance"]
           .agg(n_assemblies="size", median_distance="median",
                pct_linked=lambda s: 100.0 * float((s <= max_cds).mean()))
           .reset_index())
    background = float(out["pct_linked"].median()) if len(out) else float("nan")
    out["background"] = background
    out["fold_over_background"] = (out["pct_linked"] / background
                                   if background else np.nan)
    return out.sort_values("pct_linked", ascending=False).reset_index(drop=True)


# ---------------------------------------------------------------------------
# Phylogenetic signal
# ---------------------------------------------------------------------------
def tree_signal(tree_path, keys, present, genes, taxon_of, min_clade_size, alpha):
    """For every gene, find the best supported clade of the tree carrying it.

    The tree is pruned to the leaves that have profiling data.  For each node
    the number of leaves carrying the gene is accumulated in post-order; the
    enrichment of a node is tested with an upper-tail hypergeometric test and
    corrected for the number of tested nodes (Bonferroni).
    """
    from ete3 import Tree

    empty = {"table": pd.DataFrame(), "composition": {}, "n_tests": 0}
    if not os.path.isfile(tree_path):
        return empty

    tree = Tree(tree_path, format=1)
    leaf_names = set(tree.get_leaf_names())

    # profiling key -> tree leaf (the tree may carry a "_2", "_3" suffix)
    leaf_of_key = {}
    for key in keys:
        base = normalise_leaf(key)
        if base in leaf_names:
            leaf_of_key[key] = base
            continue
        i = 2
        while "%s_%d" % (base, i) in leaf_names:
            leaf_of_key[key] = "%s_%d" % (base, i)
            i += 1
    if not leaf_of_key:
        return empty

    keep = sorted(set(leaf_of_key.values()))
    tree.prune(keep)

    nodes = list(tree.traverse("postorder"))
    index = {id(node): i for i, node in enumerate(nodes)}
    parents = np.full(len(nodes), -1, dtype=int)
    children = [[] for _ in nodes]
    leaf_slot = {}
    for i, node in enumerate(nodes):
        if node.is_leaf():
            leaf_slot[node.name] = i
        if node.up is not None:
            parents[i] = index[id(node.up)]
            children[parents[i]].append(i)

    n_leaves = np.zeros(len(nodes), dtype=int)
    for i, node in enumerate(nodes):
        n_leaves[i] = 1 if node.is_leaf() else 0
    for i in range(len(nodes)):
        p = parents[i]
        if p >= 0:
            n_leaves[p] += n_leaves[i]

    n_total = int(n_leaves.max())
    # In a post-order traversal the root is the last node visited, not the
    # first one; it holds the grand total of every accumulation.
    root = int(np.where(parents == -1)[0][0])
    eligible = np.where(n_leaves >= min_clade_size)[0]
    n_tests = len(eligible)
    if n_tests == 0 or n_total == 0:
        return empty

    key_of_leaf = {leaf: key for key, leaf in leaf_of_key.items()}
    row_of_key = {key: i for i, key in enumerate(keys)}

    # Compact leaf axis: leaf_pos indexes a (n_leaves x n_genes) presence
    # matrix, leaf_slot maps a tree leaf name to its position in that axis.
    leaf_slots = sorted(leaf_slot.values())
    pos_of_slot = {slot: i for i, slot in enumerate(leaf_slots)}
    leaf_present = np.zeros((len(leaf_slots), len(genes)), dtype=bool)
    name_by_pos = {}
    for name, slot in leaf_slot.items():
        pos = pos_of_slot[slot]
        name_by_pos[pos] = name
        key = key_of_leaf.get(name)
        if key is not None:
            leaf_present[pos] = present[row_of_key[key]]

    def leaves_under(node_index):
        """Positions in the leaf axis belonging to the subtree of node_index."""
        out, stack = [], [node_index]
        while stack:
            cur = stack.pop()
            if not children[cur]:          # leaf node
                out.append(pos_of_slot[cur])
            else:
                stack.extend(children[cur])
        return out

    rows = []
    composition = {}
    for gi, gene in enumerate(genes):
        counts = np.zeros(len(nodes), dtype=int)
        counts[leaf_slots] = leaf_present[:, gi]
        for i in range(len(nodes)):
            p = parents[i]
            if p >= 0:
                counts[p] += counts[i]

        k_global = int(counts[root])  # the root holds the grand total
        if k_global == 0:
            rows.append({"gene": gene, "n_leaves": n_total, "n_with_gene": 0,
                         "base_rate": 0.0,
                         "best_clade_size": 0, "best_clade_n_with_gene": 0,
                         "enrichment": float("nan"), "p_hypergeom": float("nan"),
                         "p_bonferroni": float("nan"), "significant": False,
                         "restricted": False, "covers_tree": False,
                         "widest_clade_size": 0,
                         "widest_clade_n_with_gene": 0,
                         "widest_clade_enrichment": float("nan"),
                         "widest_clade_p_bonferroni": float("nan"),
                         "best_clade_taxa": "", "best_clade_leaves": ""})
            continue

        base_rate = k_global / float(n_total)
        sizes = n_leaves[eligible]
        hits = counts[eligible]
        pvals = hypergeom.sf(hits - 1, n_total, k_global, sizes)
        pvals = np.where(hits > 0, pvals, 1.0)
        with np.errstate(divide="ignore", invalid="ignore"):
            enrich = np.where(sizes > 0,
                               (hits / sizes.astype(float)) / base_rate, 0.0)

        # Two clades are reported per gene:
        #   best_clade  = the most enriched significantly enriched node, i.e.
        #                 the tightest group that concentrates the gene. This
        #                 is the clade that answers "where does it live?".
        #   widest_clade = the significant node with the most leaves, i.e. the
        #                 scale over which the enrichment still holds. It
        #                 answers "how broad is the restriction?".
        p_adj_all = pvals * n_tests
        significant_nodes = p_adj_all <= alpha
        if significant_nodes.any():
            best = int(np.argmax(np.where(significant_nodes, enrich, -1.0)))
            widest = int(np.argmax(np.where(significant_nodes, sizes, -1)))
        else:
            # no significant restriction: report the most enriched clade
            best = widest = int(np.argmax(enrich))
        node = int(eligible[best])
        p_raw = float(pvals[best])
        p_adj = min(1.0, p_raw * n_tests)
        size = int(n_leaves[node])
        in_clade = int(counts[node])
        clade_positions = leaves_under(node)
        taxa_counter = Counter()
        clade_keys = []
        for pos in clade_positions:
            key = key_of_leaf.get(name_by_pos[pos])
            if key is not None:
                clade_keys.append(key)
                taxa_counter[taxon_of["phylum"][row_of_key[key]]] += 1
        composition[gene] = (dict(taxa_counter), size)
        rows.append({
            "gene": gene,
            "n_leaves": n_total,
            "n_with_gene": k_global,
            "base_rate": base_rate,
            "best_clade_size": size,
            "best_clade_n_with_gene": in_clade,
            "enrichment": float(enrich[best]),
            "p_hypergeom": p_raw,
            "p_bonferroni": p_adj,
            "significant": bool(p_adj <= alpha),
            # a gene counts as phylogenetically restricted only when the
            # enrichment is at least twice the background rate
            "restricted": bool(p_adj <= alpha and enrich[best] >= 2.0),
            "covers_tree": bool(size > 0.9 * n_total),
            "widest_clade_size": int(sizes[widest]),
            "widest_clade_n_with_gene": int(hits[widest]),
            "widest_clade_enrichment": float(enrich[widest]),
            "widest_clade_p_bonferroni": min(1.0, float(pvals[widest]) * n_tests),
            "best_clade_taxa": ";".join("%s:%d" % (t, c)
                                        for t, c in taxa_counter.most_common(12)),
            "best_clade_leaves": ";".join(sorted(clade_keys)[:15]),
        })

    table = pd.DataFrame(rows)
    if not table.empty:
        table = table.sort_values("p_bonferroni").reset_index(drop=True)
    return {"table": table, "composition": composition,
            "n_tests": n_tests, "n_leaves": n_total}


# ---------------------------------------------------------------------------
# Figures
# ---------------------------------------------------------------------------
def _save(fig, figdir, name):
    path = os.path.join(figdir, name)
    fig.savefig(path, dpi=150, bbox_inches="tight", facecolor="white")
    stem, ext = os.path.splitext(path)
    if ext.lower() == ".png":
        # Vector copy for editing; the PNG stays the version embedded in the
        # HTML report and is the one returned to the caller.
        fig.savefig(stem + ".svg", bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return path


def fig_breadth(breadth, genes, module_colors, module_names, gene_module, figdir):
    df = breadth.sort_values("n_phylum", ascending=True).reset_index(drop=True)
    y = np.arange(len(df))
    colors = [module_colors[gene_module[g]] for g in df["gene"]]
    fig, axes = plt.subplots(1, 2, figsize=(13, max(6, 0.22 * len(df))))

    ax = axes[0]
    ax.barh(y, df["n_phylum"], color=colors, edgecolor="none")
    ax.set_yticks(y)
    ax.set_yticklabels(df["gene"], fontsize=7)
    ax.set_xlabel("Number of phyla")
    ax.set_title("Gene breadth (phyla)")
    ax.grid(axis="x", alpha=0.25)
    for yi, (value, uni) in enumerate(zip(df["n_phylum"], df["universal"])):
        if uni:
            ax.text(value + 0.4, yi, "universal", va="center", fontsize=6,
                    color="#B00020")

    ax = axes[1]
    ax.barh(y, df["n_organisms"], color=colors, edgecolor="none")
    ax.set_yticks(y)
    ax.set_yticklabels([])
    ax.set_xscale("log")
    ax.set_xlabel("Number of organisms (log scale)")
    ax.set_title("Gene breadth (organisms)")
    ax.grid(axis="x", alpha=0.25)

    used = sorted(set(gene_module.values()))
    handles = []
    for i in used:
        n_genes_in_module = sum(1 for g in genes if gene_module[g] == i)
        handles.append(Patch(facecolor=module_colors[i],
                             label="%s (n=%d)" % (module_names[i], n_genes_in_module)))
    fig.legend(handles=handles, loc="lower center", ncol=4, frameon=False,
               fontsize=8, bbox_to_anchor=(0.5, -0.05))
    fig.suptitle("Gene breadth across phyla and organisms", y=1.0)
    fig.text(0.5, -0.10,
             "universal = detected in every phylum represented in the dataset",
             ha="center", va="top", fontsize=8, color="#444444")
    fig.tight_layout()
    return _save(fig, figdir, "fig01_gene_breadth.png")


def module_legend_handles(genes, module_names, gene_module, gene_color):
    """One legend patch per group, in group order, coloured as in the figures."""
    handles = []
    for mi in range(len(module_names)):
        members = [g for g in genes if gene_module.get(g) == mi]
        if not members:
            continue
        handles.append(Patch(facecolor=gene_color[members[0]], edgecolor="none",
                             label="%s (n = %d genes)" % (module_names[mi],
                                                          len(members))))
    return handles


def legend_below(ax, handles, ncol=4, fontsize=7, title=None):
    """Place a legend under the axes, below the rotated tick labels."""
    fig = ax.figure
    fig.tight_layout()
    fig.canvas.draw()
    inv = ax.transAxes.inverted()
    y_min = min(inv.transform((0, lbl.get_window_extent().y0))[1]
                for lbl in ax.get_xticklabels())
    leg = fig.legend(handles=handles, loc="upper left",
                     bbox_to_anchor=(ax.get_position().x0, y_min - 0.01),
                     bbox_transform=fig.transFigure, ncol=ncol,
                     frameon=False, fontsize=fontsize, title=title)
    if title:
        leg.get_title().set_fontsize(fontsize + 1)
    return leg


def fig_heatmap(presence_matrices, rank, clusters, genes, module_names,
                gene_module, gene_color, figdir):
    pm = presence_matrices[rank]
    taxa = pm["taxa"]
    if not taxa:
        fig, ax = plt.subplots(figsize=(9, 5))
        ax.text(0.5, 0.5, "no taxon assigned at the %s rank" % rank,
                ha="center", va="center", fontsize=11)
        ax.axis("off")
        return _save(fig, figdir, "fig%02d_%s_prevalence.png"
                     % (FIG_NUMBER[rank], rank))
    order = clusters[rank]["order"] if rank in clusters else taxa
    order = [t for t in order if t in set(taxa)]
    col_of = {t: i for i, t in enumerate(taxa)}
    cols = [col_of[t] for t in order]
    mat = pm["prevalence"][:, cols]

    gene_order = sorted(range(len(genes)),
                        key=lambda gi: (gene_module[genes[gi]], genes[gi]))
    mat = mat[gene_order]
    row_labels = [genes[gi] for gi in gene_order]
    row_colors = [gene_color[genes[gi]] for gi in gene_order]

    n_rows, n_cols = mat.shape
    height = max(5.0, 0.24 * n_rows)
    width = max(9.0, 0.16 * n_cols)
    fig, ax = plt.subplots(figsize=(width, height))
    im = ax.imshow(mat, aspect="auto", cmap="viridis", vmin=0, vmax=1,
                   interpolation="nearest")
    ax.set_xticks(np.arange(n_cols))
    ax.set_xticklabels(order, rotation=90, fontsize=6)
    ax.set_yticks(np.arange(n_rows))
    ax.set_yticklabels(row_labels, fontsize=6)
    # The group colour strip is drawn in a gutter on the left, OUTSIDE the
    # data area: the x limits are widened by 0.7 column so that the strip
    # cannot overlap the first column of the heatmap.
    ax.set_xlim(-1.20, n_cols - 0.5)
    for yi, colour in enumerate(row_colors):
        ax.add_patch(plt.Rectangle((-1.10, yi - 0.5), 0.60, 1.0, color=colour,
                                   clip_on=True, lw=0))
    cb = fig.colorbar(im, ax=ax, fraction=0.02, pad=0.01)
    cb.set_label("Prevalence within taxon (fraction of genomes)")
    ax.set_title("Gene prevalence per %s (rows grouped by color group)" % rank)
    ax.set_xlabel(rank)
    legend_below(ax, module_legend_handles(genes, module_names, gene_module,
                                            gene_color),
                 ncol=4, title="left strip = color group")
    fig.tight_layout()
    return _save(fig, figdir, "fig%02d_%s_prevalence.png"
                 % (FIG_NUMBER[rank], rank))


def fig_dendrogram(clusters, rank, presence_matrices, figdir,
                   kingdom_map=None, min_genomes=None):
    """Bray-Curtis dendrogram of the taxa of `rank`, coloured by kingdom.

    Only taxa with at least `min_genomes` genomes are drawn: the long tail of
    small (mostly Candidatus) taxa makes the tree unreadable, and keeping them
    out of the plot loses no information because the full clustering, with
    every taxon, is written to tsv/<prefix>_taxon_order.tsv.  The tree is
    recomputed on the displayed subset rather than pruned from the full one, so
    that the branch heights refer only to the taxa that are actually drawn.
    Labels are painted with the kingdom of each taxon when `kingdom_map` is
    available; unresolved taxa stay grey.
    """
    cl = clusters.get(rank)
    if cl is None:
        fig, ax = plt.subplots()
        ax.text(0.5, 0.5, "not enough taxa", ha="center")
        return _save(fig, figdir, "fig03_%s_dendrogram.png" % rank)
    if min_genomes is None:
        min_genomes = FIG_CLUSTER_MIN_GENOMES
    min_genomes = int(min_genomes)
    sizes = presence_matrices[rank]["sizes"]
    full_order = list(cl["order"])
    keep = [t for t in full_order if sizes.get(t, 0) >= min_genomes]
    if len(keep) < 3:
        # a threshold too high for this dataset: fall back to the full tree
        keep = full_order
        min_genomes = 0
    if len(keep) < len(cl["taxa"]):
        position = {t: i for i, t in enumerate(cl["taxa"])}
        prevalence = presence_matrices[rank]["prevalence"]
        subset = [position[t] for t in keep]
        condensed = pdist(prevalence[:, subset].T.astype(float),
                          metric="braycurtis")
        condensed = np.nan_to_num(condensed, nan=1.0, posinf=1.0)
        z = linkage(condensed, method="average")
        base = keep
    else:
        z = cl["linkage"]
        base = list(cl["taxa"])
    # leaves_list() gives the display order, while dendrogram() expects the
    # labels in the original leaf order and permutes them itself: keeping the
    # two lists apart is what ties every name to its own branch.
    leaves = [base[i] for i in leaves_list(z)]
    fig, ax = plt.subplots(figsize=(max(8.5, 0.30 * len(leaves) + 4.5),
                                    max(4.0, 0.34 * len(leaves) + 1.8)))
    dendrogram(z, labels=base, orientation="right", ax=ax,
               leaf_font_size=8, color_threshold=0)
    # Labels: "taxon (n genomes)" so that no leaf needs to be looked up in the
    # tables, and the colour of the kingdom of every taxon.
    kingdom_map = kingdom_map or {}
    palette = kingdom_palette(rec["kingdom"] for rec in kingdom_map.values())
    ax.set_yticklabels(["%s (%d)" % (taxon, sizes.get(taxon, 0))
                        for taxon in leaves])
    for tick, taxon in zip(ax.get_yticklabels(), leaves):
        rec = kingdom_map.get(taxon)
        kingdom = rec["kingdom"] if rec else NOT_FOUND
        tick.set_color(palette.get(kingdom, UNKNOWN_KINGDOM_COLOR))
    order = [k for k in KINGDOM_COLORS if k in palette]
    order += [k for k in sorted(palette) if k not in KINGDOM_COLORS]
    handles = []
    for kingdom in order:
        n = sum(1 for taxon in leaves
                if kingdom_map.get(taxon, {}).get("kingdom", NOT_FOUND)
                == kingdom)
        if n:
            label = "unresolved" if kingdom == NOT_FOUND else kingdom
            handles.append(Patch(facecolor=palette[kingdom], edgecolor="none",
                                 label="%s (%d taxa)" % (label, n)))
    if handles:
        ax.legend(handles=handles, title="kingdom", loc="lower right",
                  frameon=False, fontsize=7, title_fontsize=7)
    ax.set_title("Bray-Curtis clustering of the %s (average linkage; taxa "
                 "with \u2265 %d genomes; colour = kingdom)"
                 % (rank, min_genomes))
    ax.set_xlabel("Bray-Curtis distance")
    fig.tight_layout()
    return _save(fig, figdir, "fig03_%s_dendrogram.png" % rank)


def fig_cooccurrence_summary(cooc, figdir):
    """Two panels: phi association by group relation and the strongest pairs."""
    if cooc is None or cooc.empty:
        fig, ax = plt.subplots()
        ax.text(0.5, 0.5, "no co-occurrence data", ha="center")
        return _save(fig, figdir, "fig05_cooccurrence_scatter.png")

    plot = cooc.copy()
    plot["phi"] = pd.to_numeric(plot["phi"], errors="coerce")
    plot = plot[np.isfinite(plot["phi"])]
    if plot.empty:
        fig, ax = plt.subplots()
        ax.text(0.5, 0.5, "no phi values", ha="center")
        return _save(fig, figdir, "fig05_cooccurrence_scatter.png")

    # Individual pairs need a minimum amount of shared genomes to be worth
    # naming.  Prefer informative pairs and significant associations; fall
    # back progressively when a dataset is too small for that filter.
    candidates = plot[plot["n_both"] >= MIN_PAIR_FIG_SUPPORT].copy()
    informative = candidates[candidates["pair_informative"]]
    if not informative.empty:
        candidates = informative
    significant = candidates[candidates["significant"]]
    if not significant.empty:
        candidates = significant
    top = candidates.sort_values("phi", ascending=True).tail(TOP_PAIRS_FIG)
    if top.empty:
        top = plot.sort_values("phi", ascending=True).tail(TOP_PAIRS_FIG)

    fig, (ax1, ax2) = plt.subplots(
        1, 2,
        figsize=(15, max(6.5, 0.29 * len(top) + 2.6)),
        gridspec_kw={"width_ratios": [0.9, 1.35]})

    # -- left: within-group vs between-group distribution ------------------
    groups = []
    for label, mask, color in (
            ("between groups", ~plot["same_group"].astype(bool), "#8C8C8C"),
            ("within a group", plot["same_group"].astype(bool), "#D1495B")):
        values = plot.loc[mask, "phi"].values
        if len(values):
            groups.append((label, values, color))
    if groups:
        violins = ax1.violinplot(
            [group[1] for group in groups], positions=range(1, len(groups) + 1),
            widths=0.78, showextrema=False, showmedians=False,
            points=120, bw_method=0.2)
        for body, (_label, _values, color) in zip(violins["bodies"], groups):
            body.set_facecolor(color)
            body.set_edgecolor("#555555")
            body.set_linewidth(0.8)
            body.set_alpha(0.35)
            body.set_zorder(1)
        # A narrow box inside each violin keeps the median and IQR readable
        # without hiding the density estimated by the violin itself.
        bp = ax1.boxplot(
            [group[1] for group in groups], positions=range(1, len(groups) + 1),
            widths=0.12, patch_artist=True, showfliers=False,
            medianprops={"color": "#222222", "lw": 1.2},
            whiskerprops={"color": "#555555"},
            capprops={"color": "#555555"})
        for patch in bp["boxes"]:
            patch.set_facecolor("white")
            patch.set_alpha(0.78)
            patch.set_edgecolor("#444444")
        ax1.set_xticks(range(1, len(groups) + 1))
        ax1.set_xticklabels([group[0] for group in groups])
        all_values = np.concatenate([group[1] for group in groups])
        ymin = min(-0.05, float(np.min(all_values)) - 0.05)
        ymax = max(1.0, float(np.max(all_values)) + 0.05)
        ax1.set_ylim(ymin, ymax + 0.16)
        for i, (_label, values, _color) in enumerate(groups, start=1):
            ax1.text(i, ymax + 0.13,
                     "n=%d\nmedian=%.2f"
                     % (len(values), float(np.median(values))),
                     ha="center", va="top", fontsize=7)
    else:
        ax1.text(0.5, 0.5, "no phi values", ha="center")
        ax1.set_axis_off()
    ax1.axhline(0.0, ls="--", lw=0.8, color="#444444")
    ax1.set_ylabel("Phi association (presence/absence)")
    ax1.set_title("Association strength by group relation", fontsize=10)
    ax1.grid(axis="y", alpha=0.2)

    # -- right: strongest individual pairs ---------------------------------
    if top.empty:
        ax2.text(0.5, 0.5, "no pairs with enough support", ha="center")
        ax2.set_axis_off()
    else:
        y = np.arange(len(top))
        colors = ["#D1495B" if bool(value) else "#8C8C8C"
                  for value in top["same_group"]]
        ax2.barh(y, top["phi"].values, color=colors, height=0.72,
                 edgecolor="white")
        labels = ["%s-%s" % (a, b)
                  for a, b in zip(top["gene_a"], top["gene_b"])]
        ax2.set_yticks(y)
        ax2.set_yticklabels(labels, fontsize=7.5)
        xmin = min(0.0, float(top["phi"].min()))
        xmax = max(1.0, float(top["phi"].max()) + 0.35)
        ax2.set_xlim(xmin - 0.02, xmax)
        for yi, (_, row) in enumerate(top.iterrows()):
            ax2.text(row["phi"] + 0.008, yi,
                     "n=%d, fold=%.1f"
                     % (int(row["n_both"]), float(row["fold_enrichment"])),
                     va="center", fontsize=6)
        ax2.axvline(0.0, ls="--", lw=0.8, color="#444444")
        ax2.set_xlabel("Phi association (presence/absence)")
        ax2.set_title("Top %d pairs by phi association" % len(top),
                      fontsize=10)
        ax2.grid(axis="x", alpha=0.2)
        handles = [
            Patch(facecolor="#D1495B", label="within a group"),
            Patch(facecolor="#8C8C8C", label="between groups"),
        ]
        ax2.legend(handles=handles, frameon=False, fontsize=8,
                   loc="lower right")

    fig.suptitle("Co-occurrence: group relation and strongest pairs",
                 fontsize=11, y=0.995)
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    return _save(fig, figdir, "fig05_cooccurrence_scatter.png")


def fig_completeness(completeness, module_names, figdir):
    sub = completeness[completeness["rank"] == "phylum"]
    if sub.empty:
        sub = completeness
    piv = sub.pivot_table(index="group", columns="taxon",
                          values="pct_all_present", aggfunc="mean")
    piv = piv.loc[[m for m in module_names if m in piv.index]]
    piv = piv[sorted(piv.columns, key=lambda t: -piv[t].max())]
    fig, ax = plt.subplots(figsize=(max(10, 0.35 * len(piv.columns)),
                                    0.5 * len(piv.index) + 3))
    im = ax.imshow(piv.values, aspect="auto", cmap="magma", vmin=0, vmax=100)
    ax.set_xticks(np.arange(len(piv.columns)))
    ax.set_xticklabels(piv.columns, rotation=90, fontsize=6)
    ax.set_yticks(np.arange(len(piv.index)))
    ax.set_yticklabels(piv.index, fontsize=8)
    cb = fig.colorbar(im, ax=ax, fraction=0.02, pad=0.01)
    cb.set_label("% of organisms carrying every gene of the group")
    ax.set_title("Completeness of the groups per phylum")
    fig.tight_layout()
    return _save(fig, figdir, "fig06_group_completeness.png")


def fig_tree_signal(tree_res, taxon_of, figdir):
    table = tree_res.get("table", pd.DataFrame())
    composition = tree_res.get("composition", {})
    if table.empty:
        fig, ax = plt.subplots()
        ax.text(0.5, 0.5, "no tree signal computed", ha="center")
        return _save(fig, figdir, "fig08_tree_signal.png")
    top = table.nsmallest(8, "p_bonferroni")
    rows = []
    for _, row in top.iterrows():
        comp = composition.get(row["gene"], ({}, 0))[0]
        rows.append((row["gene"], comp, int(row["best_clade_size"])))
    all_taxa = Counter(v for v in taxon_of["phylum"] if v != "unassigned")
    taxa = [t for t, _ in all_taxa.most_common(12)]
    fig, axes = plt.subplots(1, 2, figsize=(14, max(4, 0.5 * len(rows) + 2)),
                             gridspec_kw={"width_ratios": [1.3, 1]})
    ax = axes[0]
    y = np.arange(len(rows))
    left = np.zeros(len(rows))
    for taxon in taxa:
        vals = np.array([100.0 * comp.get(taxon, 0) / max(1, size)
                         for _, comp, size in rows])
        ax.barh(y, vals, left=left, label=taxon, lw=0)
        left += vals
    ax.set_yticks(y)
    ax.set_yticklabels([r[0] for r in rows], fontsize=8)
    ax.set_xlabel("% of the best clade's leaves")
    ax.set_title("Composition of the best supported clade")
    ax.legend(fontsize=6, ncol=2, frameon=False, loc="lower right")

    ax = axes[1]
    vals = [-np.log10(max(p, 1e-300)) for p in top["p_bonferroni"]]
    colors = ["#D1495B" if s else "#8C8C8C" for s in top["significant"]]
    ax.barh(np.arange(len(top)), vals, color=colors)
    ax.set_yticks(np.arange(len(top)))
    ax.set_yticklabels(top["gene"], fontsize=8)
    ax.set_xlabel("-log10 Bonferroni-corrected p")
    ax.set_title("Phylogenetic signal of the top genes")
    ax.grid(axis="x", alpha=0.25)
    fig.suptitle("Phylogenetic signal: best supported clade per gene", y=1.0)
    fig.tight_layout()
    return _save(fig, figdir, "fig08_tree_signal.png")


# ---------------------------------------------------------------------------
# Figures: group level
# ---------------------------------------------------------------------------
GROUP_CMAP = "magma"


def fig_group_prevalence(by_phylum, group_order, figdir, min_organisms=40):
    if by_phylum.empty:
        fig, ax = plt.subplots()
        ax.text(0.5, 0.5, "no group defined for this gene set", ha="center")
        return _save(fig, figdir, "fig12_group_prevalence.png")
    sub = by_phylum[by_phylum["n_organisms"] >= min_organisms].copy()
    if sub.empty:
        sub = by_phylum.copy()
    cols = [g for g in group_order if g in sub.columns]
    sub = sub.assign(_richness=sub[cols].mean(axis=1))
    sub = sub.sort_values("_richness", ascending=False).drop(columns="_richness")
    mat = sub[cols].values.astype(float)
    fig, ax = plt.subplots(figsize=(max(9, 0.75 * len(cols) + 3),
                                    max(4, 0.32 * len(sub) + 1.6)))
    im = ax.imshow(mat, aspect="auto", cmap=GROUP_CMAP, vmin=0, vmax=100)
    ax.set_xticks(np.arange(len(cols)))
    ax.set_xticklabels(cols, rotation=40, ha="right", fontsize=7.5)
    ax.set_yticks(np.arange(len(sub)))
    ax.set_yticklabels(["%s (n=%d)" % (t, n) for t, n in
                        zip(sub["taxon"], sub["n_organisms"])], fontsize=7.5)
    for yi in range(mat.shape[0]):
        for xi in range(mat.shape[1]):
            if np.isfinite(mat[yi, xi]) and mat[yi, xi] >= 50:
                ax.text(xi, yi, "%.0f" % mat[yi, xi], ha="center", va="center",
                        fontsize=5.5, color="#111111")
    cb = fig.colorbar(im, ax=ax, fraction=0.02, pad=0.01)
    cb.set_label("% of the genomes of the phylum with the group")
    ax.set_title("Group prevalence per phylum")
    fig.tight_layout()
    return _save(fig, figdir, "fig12_group_prevalence.png")


def _group_matrix(table, names, value):
    """Symmetric matrix of a pair statistic, ordered as `names`."""
    pos = {n: i for i, n in enumerate(names)}
    mat = np.full((len(names), len(names)), np.nan)
    for _, row in table.iterrows():
        a, b = row["group_a"], row["group_b"]
        if a in pos and b in pos:
            v = row[value]
            mat[pos[a], pos[b]] = v
            mat[pos[b], pos[a]] = v
    return mat


def fig_group_cooccurrence(table, names, figdir):
    if table is None or table.empty:
        fig, ax = plt.subplots()
        ax.text(0.5, 0.5, "not enough groups to test", ha="center")
        return _save(fig, figdir, "fig13_group_cooccurrence.png")
    names = [n for n in names if n in set(table["group_a"]) |
             set(table["group_b"])]
    glob = _group_matrix(table, names, "fold_global")
    within = _group_matrix(table, names, "fold_within_phylum")
    survives = _group_matrix(table, names,
                             "survives_phyla").astype(float)
    with np.errstate(divide="ignore", invalid="ignore"):
        glob = np.clip(np.log2(glob), -2.5, 2.5)
        within = np.clip(np.log2(within), -2.5, 2.5)
    # the diagonal is not a pair; draw it neutral instead of "missing"
    np.fill_diagonal(glob, 0.0)
    np.fill_diagonal(within, 0.0)
    cmap = plt.get_cmap("RdBu_r").copy()
    cmap.set_bad("#d9d9d9")
    fig, axes = plt.subplots(1, 2, figsize=(max(14, 0.52 * len(names) * 2 + 4),
                                            max(6, 0.55 * len(names) + 2)))
    for ax, mat, title in ((axes[0], glob, "Global (all genomes)"),
                           (axes[1], within,
                            "Within phyla (median of the phylum-wise folds)")):
        im = ax.imshow(np.ma.masked_invalid(mat), cmap=cmap, vmin=-2.5,
                       vmax=2.5, aspect="equal")
        ax.set_xticks(np.arange(len(names)))
        ax.set_xticklabels(names, rotation=45, ha="right", fontsize=7)
        ax.set_yticks(np.arange(len(names)))
        ax.set_yticklabels(names, fontsize=7)
        ax.set_title(title)
        for yi in range(len(names)):
            for xi in range(len(names)):
                if xi >= yi or not np.isfinite(mat[yi, xi]):
                    continue
                value = 2.0 ** mat[yi, xi]
                text = "0" if value < 0.02 else "%.2g" % value
                if ax is axes[1] and np.isfinite(survives[yi, xi]) \
                        and survives[yi, xi] > 0:
                    text += "*"
                    ax.text(xi, yi, text, ha="center", va="center",
                            fontsize=5.5, fontweight="bold")
                else:
                    ax.text(xi, yi, text, ha="center", va="center",
                            fontsize=5.5)
        ax.set_xticks(np.arange(-0.5, len(names), 1), minor=True)
        ax.set_yticks(np.arange(-0.5, len(names), 1), minor=True)
        ax.grid(which="minor", color="white", lw=0.8)
        ax.tick_params(which="minor", length=0)
    cb = fig.colorbar(im, ax=axes, fraction=0.018, pad=0.02)
    cb.set_label("log2 fold enrichment (1 = independent)", fontsize=8)
    fig.suptitle("Group co-occurrence: global vs. within-phylum", y=1.0)
    return _save(fig, figdir, "fig13_group_cooccurrence.png")


def fig_genomic_linkage(linkage, focus, max_cds, figdir):
    if linkage is None or linkage.empty:
        fig, ax = plt.subplots()
        ax.text(0.5, 0.5, "no genomic-linkage data", ha="center")
        return _save(fig, figdir, "fig14_genomic_linkage.png")
    df = linkage.sort_values("pct_linked", ascending=True)
    background = float(df["background"].iloc[0])
    y = np.arange(len(df))
    colors = ["#0b6e8f" if f >= 2.0 else "#9E9E9E"
              for f in df["fold_over_background"]]
    fig, ax = plt.subplots(figsize=(9.5, max(5, 0.22 * len(df) + 1.6)))
    ax.barh(y, df["pct_linked"], color=colors, height=0.75)
    ax.axvline(background, ls="--", lw=1.0, color="#B00020")
    ax.text(background, len(df) - 0.2, " background %.2f%%" % background,
            color="#B00020", fontsize=7, va="bottom", ha="left")
    ax.set_yticks(y)
    ax.set_yticklabels(df["gene"], fontsize=7)
    ax.set_xlabel("%% of genomes with both genes at most %d CDS apart" % max_cds)
    ax.set_title("Genomic linkage with %s" % focus)
    ax.grid(axis="x", alpha=0.25)
    for yi, (pct, fold) in enumerate(zip(df["pct_linked"],
                                         df["fold_over_background"])):
        if pct > 0:
            ax.text(pct + 0.15, yi, "%.1f%% (%.1fx)" % (pct, fold),
                    va="center", fontsize=6)
    fig.tight_layout()
    return _save(fig, figdir, "fig14_genomic_linkage.png")


def fig_profile_specificity(specificity, figdir):
    if specificity is None or specificity.empty:
        fig, ax = plt.subplots()
        ax.text(0.5, 0.5, "protein-level table not available", ha="center")
        return _save(fig, figdir, "fig15_profile_specificity.png")
    df = specificity.sort_values("median_copies", ascending=True)
    colors = {"marker": "#2E7D32", "broad": "#EF6C00",
              "superfamily": "#B00020"}
    y = np.arange(len(df))
    fig, ax = plt.subplots(figsize=(9.5, max(5, 0.22 * len(df) + 1.8)))
    ax.barh(y, df["median_copies"],
            color=[colors.get(c, "#777777") for c in df["profile_class"]],
            height=0.75)
    ax.set_yticks(y)
    ax.set_yticklabels(df["gene"], fontsize=7)
    ax.set_xlabel("Median number of copies per genome")
    ax.set_title("Profile specificity: copies detected per genome")
    ax.grid(axis="x", alpha=0.25)
    for yi, (cop, single) in enumerate(zip(df["median_copies"],
                                           df["pct_single_copy"])):
        ax.text(cop + 0.25, yi, "%.1f copies, %.1f%% single" % (cop, single),
                va="center", fontsize=6)
    handles = [Patch(facecolor=c, label=k) for k, c in colors.items()]
    ax.legend(handles=handles, frameon=False, fontsize=8, loc="lower right",
              title="profile class")
    fig.tight_layout()
    return _save(fig, figdir, "fig15_profile_specificity.png")


# ---------------------------------------------------------------------------
# Figures: operon length (port of analysis/plot_operon_distance.R)
# ---------------------------------------------------------------------------
def resolve_fill_rank(plot_rank, color_by):
    """Rank used to fill an operon plot, with the R-script parent fallback.

    The requested rank is used only when it is coarser than the plotted rank;
    otherwise the parent of the plotted rank is used.  ``none`` disables the
    fill.  The domain plot has no parent, so it is coloured by domain itself.
    """
    if color_by == "none":
        return None
    levels = list(RANKS)
    if color_by not in levels or plot_rank not in levels:
        return None
    ci = levels.index(color_by)
    ri = levels.index(plot_rank)
    if ci < ri:
        return color_by
    if ri > 0:
        return levels[ri - 1]
    return plot_rank


def _operon_plot_data(summary_df, rank, min_org):
    """Filter and order the operon summary for one taxonomic rank."""
    if summary_df is None or summary_df.empty or rank not in summary_df.columns:
        return None
    df = summary_df.copy()
    df[rank] = df[rank].fillna("unassigned").astype(str)
    df = df[df[rank] != "unassigned"]
    if df.empty:
        return None
    counts = df.groupby(rank).size()
    keep = counts[counts >= min_org].index
    df = df[df[rank].isin(keep)]
    if df.empty:
        return None
    order = (df.groupby(rank)["n_total"].median()
             .sort_values().index.tolist())
    counts = counts.loc[order]
    return df, order, counts


def _operon_placeholder(name, message, figdir):
    fig, ax = plt.subplots(figsize=(8, 4))
    ax.text(0.5, 0.5, message, ha="center", va="center", fontsize=10)
    ax.axis("off")
    return _save(fig, figdir, name)


def _operon_fill_palette(df, rank, fill_rank):
    """Colour of every plotted group, plus the legend handles."""
    if fill_rank is None or fill_rank not in df.columns:
        return {}, []
    fill_of = (df.drop_duplicates(rank).set_index(rank)[fill_rank]
               .fillna("unassigned").astype(str).to_dict())
    categories = sorted(set(fill_of.values()))
    palette = dict(zip(categories, load_palette(max(1, len(categories)))))
    handles = [Patch(facecolor=palette[cat],
                     label="unresolved" if cat == "unassigned" else cat)
               for cat in categories]
    return {group: palette[value] for group, value in fill_of.items()}, handles


def _operon_facets(df, rank):
    """Subsets to draw: one per domain, or the whole table for a domain plot."""
    if rank == "domain" or "domain" not in df.columns:
        return [("all", df)]
    domains = [d for d in sorted(df["domain"].fillna("unassigned").astype(str)
                                 .unique()) if d != "unassigned"]
    if not domains:
        return [("all", df)]
    return [(domain, df[df["domain"].fillna("unassigned").astype(str)
                        == domain]) for domain in domains]


def _operon_figure_layout(df, rank, order, fill_rank):
    """Shared layout data for the box and violin operon figures."""
    facets = [(name, sub) for name, sub in _operon_facets(df, rank)
              if not sub.empty]
    n_rows = sum(len([g for g in order if g in set(sub[rank])])
                 for _, sub in facets)
    height = max(5.0, 0.24 * n_rows + 2.2)
    width = 9.5
    fig, axes = plt.subplots(
        len(facets), 1, figsize=(width, height), sharex=True,
        squeeze=False)
    axes = axes.ravel()
    colors, handles = _operon_fill_palette(df, rank, fill_rank)
    return facets, axes, colors, handles


def _operon_axes(ax, sub, rank, order, counts, facet_name,
                 show_facet_title):
    groups = [g for g in order if g in set(sub[rank])]
    positions = np.arange(len(groups))
    values = [sub.loc[sub[rank] == g, "n_total"].values for g in groups]
    ax.grid(axis="x", alpha=0.22)
    ax.set_axisbelow(True)
    if show_facet_title and facet_name != "all":
        ax.set_title(facet_name, loc="left", fontsize=8, fontweight="bold")
    return positions, values, groups


def _set_operon_ylabels(ax, positions, groups, counts):
    """Set the group labels after boxplot/violinplot have touched the axes."""
    ax.set_yticks(positions)
    ax.set_yticklabels(["%s (n=%d)" % (g, counts.get(g, 0)) for g in groups],
                       fontsize=6.5 if len(groups) > 40 else 8)


def fig_operon_length_box(summary_df, rank, color_by, min_org, figdir):
    """Boxplot of the number of retained same-strand genes per group."""
    name = "fig19_operon_length_by_%s.png" % rank
    data = _operon_plot_data(summary_df, rank, min_org)
    if data is None:
        return _operon_placeholder(
            name, "no operon data for rank '%s'" % rank, figdir)
    df, order, counts = data
    fill_rank = resolve_fill_rank(rank, color_by)
    facets, axes, colors, handles = _operon_figure_layout(
        df, rank, order, fill_rank)
    for ax, (facet_name, sub) in zip(axes, facets):
        positions, values, groups = _operon_axes(
            ax, sub, rank, order, counts, facet_name,
            show_facet_title=len(facets) > 1)
        bp = ax.boxplot(values, vert=False, positions=positions, widths=0.62,
                        patch_artist=True, showfliers=True,
                        medianprops={"color": "#222222", "lw": 1.0},
                        whiskerprops={"color": "#555555", "lw": 0.8},
                        capprops={"color": "#555555", "lw": 0.8},
                        flierprops={"markersize": 2.5, "markerfacecolor":
                                    "#777777", "markeredgecolor": "#777777"})
        for patch, group in zip(bp["boxes"], groups):
            patch.set_facecolor(colors.get(group, "#B0B0B0"))
            patch.set_edgecolor("#444444")
            patch.set_linewidth(0.6)
        _set_operon_ylabels(ax, positions, groups, counts)
    axes[-1].set_xlabel("Same-strand panel genes retained around the GOI")
    if handles:
        axes[-1].legend(handles=handles, loc="upper left",
                        bbox_to_anchor=(0.0, -0.22), ncol=4, frameon=False,
                        fontsize=7, title=fill_rank)
    fig = axes[0].figure
    fig.suptitle("Operon length by %s" % rank, y=1.0)
    fig.tight_layout()
    return _save(fig, figdir, name)


def fig_operon_length_violin(summary_df, rank, color_by, min_org, figdir):
    """Violin + box + median of the retained same-strand genes per group."""
    name = "fig20_operon_length_violin_by_%s.png" % rank
    data = _operon_plot_data(summary_df, rank, min_org)
    if data is None:
        return _operon_placeholder(
            name, "no operon data for rank '%s'" % rank, figdir)
    df, order, counts = data
    fill_rank = resolve_fill_rank(rank, color_by)
    facets, axes, colors, handles = _operon_figure_layout(
        df, rank, order, fill_rank)
    for ax, (facet_name, sub) in zip(axes, facets):
        positions, values, groups = _operon_axes(
            ax, sub, rank, order, counts, facet_name,
            show_facet_title=len(facets) > 1)
        for pos, group, vals in zip(positions, groups, values):
            colour = colors.get(group, "#B0B0B0")
            if len(vals) > 1 and float(np.max(vals) - np.min(vals)) > 0:
                vp = ax.violinplot([vals], positions=[pos], vert=False,
                                   widths=0.72, showextrema=False,
                                   points=100, bw_method=0.25)
                body = vp["bodies"][0]
                body.set_facecolor(colour)
                body.set_edgecolor("#555555")
                body.set_linewidth(0.6)
                body.set_alpha(0.75)
            else:
                # a constant group has no density to estimate: draw a line
                value = float(vals[0]) if len(vals) else 0.0
                ax.plot([value, value], [pos - 0.32, pos + 0.32],
                        color=colour, lw=4.0, solid_capstyle="round")
        bp = ax.boxplot(values, vert=False, positions=positions, widths=0.12,
                        patch_artist=True, showfliers=False,
                        medianprops={"color": "#111111", "lw": 1.1},
                        whiskerprops={"color": "#555555", "lw": 0.7},
                        capprops={"color": "#555555", "lw": 0.7})
        for patch in bp["boxes"]:
            patch.set_facecolor("white")
            patch.set_alpha(0.7)
            patch.set_edgecolor("#444444")
        for pos, vals in zip(positions, values):
            if len(vals):
                ax.plot(float(np.median(vals)), pos, marker="D",
                        color="#111111", markersize=3.5, linestyle="none")
        _set_operon_ylabels(ax, positions, groups, counts)
    axes[-1].set_xlabel("Same-strand panel genes retained around the GOI")
    if handles:
        axes[-1].legend(handles=handles, loc="upper left",
                        bbox_to_anchor=(0.0, -0.22), ncol=4, frameon=False,
                        fontsize=7, title=fill_rank)
    fig = axes[0].figure
    fig.suptitle("Distribution of operon length by %s" % rank, y=1.0)
    fig.tight_layout()
    return _save(fig, figdir, name)


def fig_module_status(summary, score_labels, figdir):
    """Stacked bars of module status per phylum and domain, one panel per score."""
    if summary is None or summary.empty or not score_labels:
        fig, ax = plt.subplots()
        ax.text(0.5, 0.5, "no module definitions", ha="center")
        return _save(fig, figdir, "fig16_module_status.png")

    phylum = summary[summary["rank"] == "phylum"].copy()
    phylum = phylum[phylum["n_organisms"] >= MIN_TAXON_SIZE].copy()
    # Domains are few and are the whole-dataset overview, so keep all of them
    # even when one is small; the phylum threshold controls phylum clutter.
    domain = summary[summary["rank"] == "domain"].copy()
    if phylum.empty and domain.empty:
        fig, ax = plt.subplots()
        ax.text(0.5, 0.5, "no taxonomy for module summary", ha="center")
        return _save(fig, figdir, "fig16_module_status.png")

    # Keep the domain rows together and in a stable order.  Bacteria and
    # Archaea come first; any other domain follows alphabetically.  They are
    # plotted above the phyla, separated by a gap, because they summarise the
    # whole domain rather than one phylum.
    domain_order = {"Bacteria": 0, "Archaea": 1}
    if not domain.empty:
        domain["_domain_order"] = domain["taxon"].map(domain_order).fillna(2)
        domain = domain.sort_values(["_domain_order", "taxon"])
        domain = domain.drop(columns="_domain_order")
    gap = 1.0 if not phylum.empty and not domain.empty else 0.0

    colors = {"complete": "#2E7D32", "partial": "#F2A900",
              "absent": "#B00020", "not_evaluable": "#9E9E9E"}
    states = ["complete", "partial", "absent", "not_evaluable"]
    max_rows = max(
        len(phylum[phylum["score"] == score])
        + len(domain[domain["score"] == score])
        for score in score_labels) + int(bool(gap))
    fig, axes = plt.subplots(
        1, len(score_labels),
        figsize=(max(8, 5.5 * len(score_labels)),
                 max(4.5, 0.28 * max_rows + 2.2)),
        squeeze=False)
    axes = axes.ravel()
    for ax, score in zip(axes, score_labels):
        table_phy = phylum[phylum["score"] == score].copy()
        table_dom = domain[domain["score"] == score].copy()
        if table_phy.empty and table_dom.empty:
            ax.text(0.5, 0.5, "no data", ha="center")
            ax.set_axis_off()
            continue
        table_phy = table_phy.sort_values(
            ["pct_complete", "pct_partial"], ascending=True)
        n_phy = len(table_phy)
        n_dom = len(table_dom)
        y_phy = np.arange(n_phy)
        # y grows upwards, so assign the domain rows in reverse order to keep
        # Bacteria first (top) and Archaea second.
        y_dom = (np.arange(n_phy + gap + n_dom - 1, n_phy + gap - 1, -1)
                 if n_dom else np.array([], dtype=float))
        y = np.concatenate([y_phy, y_dom])
        table = pd.concat([table_phy, table_dom], ignore_index=True)
        if n_dom:
            ax.axhspan(np.min(y_dom) - 0.5, np.max(y_dom) + 0.5,
                       color="#F2F2F2", zorder=0)
        left = np.zeros(len(table))
        for state in states:
            values = table["pct_%s" % state].values
            ax.barh(y, values, left=left, height=0.78,
                    color=colors[state], label=state.replace("_", " "))
            left += values
        ax.set_yticks(y)
        labels = ["%s (%s, n=%d)"
                  % (taxon, "domain" if is_domain else "phylum", n)
                  for taxon, n, is_domain in zip(
                      table["taxon"], table["n_organisms"],
                      [False] * n_phy + [True] * n_dom)]
        ax.set_yticklabels(labels, fontsize=6.5)
        for tick, is_domain in zip(
                ax.get_yticklabels(), [False] * n_phy + [True] * n_dom):
            if is_domain:
                tick.set_fontweight("bold")
        if n_phy and n_dom:
            ax.axhline(n_phy + (gap - 1) / 2.0, color="#666666",
                       lw=0.8, ls=(0, (3, 3)), zorder=0)
        ax.set_xlim(0, 100)
        if len(y):
            ax.set_ylim(-0.7, np.max(y) + 0.7)
        ax.set_xlabel("% of the genomes of the phylum or domain")
        ax.set_title(score)
        ax.grid(axis="x", alpha=0.2)
    handles = [Patch(facecolor=colors[state], label=state.replace("_", " "))
               for state in states]
    fig.legend(handles=handles, loc="lower center", ncol=4, frameon=False,
               fontsize=8, bbox_to_anchor=(0.5, -0.01))
    fig.suptitle("Module status per phylum and domain", y=1.0)
    fig.tight_layout()
    return _save(fig, figdir, "fig16_module_status.png")


def fig_module_relationship(scores_df, taxon_of, score_labels, figdir):
    """Scatter of the first two module scores, coloured by domain."""
    if scores_df is None or scores_df.empty or len(score_labels) < 2:
        fig, ax = plt.subplots()
        ax.text(0.5, 0.5, "two module scores are needed", ha="center")
        return _save(fig, figdir, "fig17_module_relationship.png")
    first, second = score_labels[:2]
    x = scores_df["%s_score" % first].values.astype(float)
    y = scores_df["%s_score" % second].values.astype(float)
    keep = np.isfinite(x) & np.isfinite(y)
    x, y = x[keep], y[keep]
    domains = taxon_of["domain"][keep]
    categories = sorted(set(domains))
    palette = load_palette(len(categories))
    # The scores are discrete fractions, so many organisms
    # share the same point.  A small deterministic jitter separates them
    # without changing the position of the score grid.
    rng = np.random.default_rng(0)
    jitter_x = rng.normal(0, 0.012, size=len(x))
    jitter_y = rng.normal(0, 0.012, size=len(y))
    fig, ax = plt.subplots(figsize=(4.5, 3.5))
    for category, colour in zip(categories, palette):
        mask = domains == category
        ax.scatter(x[mask] + jitter_x[mask], y[mask] + jitter_y[mask],
                   s=18, alpha=0.42, c=colour,
                   label="%s (n=%d)" % (category, int(mask.sum())),
                   lw=0)
    ax.set_xlim(-0.02, 1.02)
    ax.set_ylim(-0.02, 1.02)
    ax.set_xlabel("%s score" % first)
    ax.set_ylabel("%s score" % second)
    ax.set_title("Relationship between module scores")
    ax.legend(frameon=False, fontsize=8, markerscale=2)
    ax.grid(alpha=0.2)
    fig.tight_layout()
    return _save(fig, figdir, "fig17_module_relationship.png")


# ---------------------------------------------------------------------------
# Reports
# ---------------------------------------------------------------------------
def _fmt(value, digits=3):
    if value is None:
        return ""
    if isinstance(value, (bool, np.bool_)):
        return "yes" if value else "no"
    if isinstance(value, (float, np.floating)):
        value = float(value)
        if np.isnan(value):
            return "NA"
        if value != 0 and (abs(value) < 1e-3 or abs(value) >= 1e5):
            return "%.2e" % value
        if 100 <= abs(value) < 1e5:
            return "%.0f" % value
        if value.is_integer() and abs(value) < 1e9:
            return "%d" % int(value)
        return ("%." + str(digits) + "g") % value
    return str(value)


def html_table(df, columns=None, max_rows=40, note=None, wrap=()):
    """Render a DataFrame as a scrollable HTML table.

    Columns listed in `wrap` are allowed to break across lines; the rest stay on
    one line, which keeps numeric tables compact.
    """
    if df is None or len(df) == 0:
        return "<p class='empty'>No data.</p>"
    cols = [c for c in (columns or df.columns) if c in df.columns]
    shown = df.head(max_rows)
    head = "".join("<th>%s</th>" % c for c in cols)
    body = []
    for _, row in shown.iterrows():
        cells = []
        for c in cols:
            text = _fmt(row[c])
            cls = " class='wrap'" if c in wrap else ""
            cells.append("<td%s>%s</td>" % (cls, text.replace("&", "&amp;")
                                            .replace("<", "&lt;")
                                            .replace(">", "&gt;")))
        body.append("<tr>%s</tr>" % "".join(cells))
    caption = ""
    if len(df) > max_rows:
        caption += ("<p class='note'>Showing the first %d of %d rows "
                    "(the full table is in the TSV file).</p>"
                    % (max_rows, len(df)))
    if note:
        caption += "<p class='note'>%s</p>" % note
    return ("<div class='tablewrap'><table><thead><tr>%s</tr></thead>"
            "<tbody>%s</tbody></table></div>%s" % (head, "".join(body), caption))


def embed_png(path):
    with open(path, "rb") as fh:
        data = base64.b64encode(fh.read()).decode("ascii")
    return "data:image/png;base64,%s" % data


CSS = """
:root{
  --bg:#ffffff; --fg:#1c1c1e; --muted:#6b6b70; --line:#e3e3e6;
  --accent:#0b6e8f; --accent-soft:#eaf4f7; --warn:#b00020;
}
*{box-sizing:border-box}
body{margin:0;font:15px/1.6 -apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,Helvetica,Arial,sans-serif;color:var(--fg);background:var(--bg)}
.wrap{display:flex;align-items:flex-start;max-width:1500px;margin:0 auto}
nav{width:270px;flex:0 0 270px;position:sticky;top:0;height:100vh;overflow-y:auto;
    padding:26px 18px;border-right:1px solid var(--line);background:#fbfbfc}
nav h2{font-size:12px;text-transform:uppercase;letter-spacing:.08em;color:var(--muted);margin:0 0 10px}
nav ol{list-style:none;padding:0;margin:0;counter-reset:s}
nav li{counter-increment:s;margin:0 0 5px}
nav li a::before{content:counter(s) ". ";color:var(--muted)}
nav a{color:var(--fg);text-decoration:none;font-size:13.5px}
nav a:hover{color:var(--accent);text-decoration:underline}
main{flex:1;min-width:0;padding:34px 44px 90px}
h1{font-size:27px;margin:0 0 6px;letter-spacing:-.01em}
h2{font-size:20px;margin:44px 0 6px;padding-top:14px;border-top:1px solid var(--line);letter-spacing:-.01em}
h3{font-size:15.5px;margin:26px 0 4px}
p{margin:8px 0}
.sub{color:var(--muted);margin:0 0 18px}
.card{border:1px solid var(--line);border-radius:8px;padding:14px 18px;margin:14px 0;background:#fff}
.kpis{display:flex;flex-wrap:wrap;gap:12px;margin:16px 0}
.kpi{flex:1 1 160px;border:1px solid var(--line);border-radius:8px;padding:12px 14px;background:#fcfcfd}
.kpi .v{font-size:22px;font-weight:600;letter-spacing:-.02em}
.kpi .l{font-size:11.5px;color:var(--muted);text-transform:uppercase;letter-spacing:.05em;margin-top:2px}
figure{margin:18px 0 8px}
figure img{width:100%;border:1px solid var(--line);border-radius:6px;background:#fff}
figcaption{font-size:12.5px;color:var(--muted);margin-top:6px}
.fighelp{font-size:12px;color:#3f4a52;margin:6px 0 0;padding:9px 12px;
         background:#f6f9fa;border-left:3px solid var(--accent);
         border-radius:0 4px 4px 0}
table{border-collapse:collapse;width:100%;font-size:12.5px}
th,td{border-bottom:1px solid var(--line);padding:5px 8px;text-align:left;white-space:nowrap}
th{background:#f6f7f8;font-weight:600;position:sticky;top:0}
td{font-variant-numeric:tabular-nums}
td.wrap,th.wrap{white-space:normal;min-width:240px;max-width:560px}
.tablewrap{max-height:460px;overflow:auto;border:1px solid var(--line);border-radius:8px;margin:10px 0}
.note{font-size:12.5px;color:var(--muted);margin:4px 0 0}
.empty{color:var(--muted);font-style:italic}
code{background:#f4f4f6;padding:1px 5px;border-radius:4px;font-size:12.5px}
.tag{display:inline-block;padding:2px 9px;border-radius:10px;font-size:12px;
     border:1px solid var(--line);margin:0 4px 5px 0;background:var(--accent-soft)}
.warn{color:var(--warn);font-weight:600}
ul{padding-left:20px}
li{margin:3px 0}
footer{margin-top:50px;padding-top:16px;border-top:1px solid var(--line);
       color:var(--muted);font-size:12.5px}
@media (max-width:900px){nav{display:none}main{padding:20px}}
"""


FIGURE_HELP = {
    "fig01_gene_breadth.png": (
        "Two bar charts, one row per gene. The left panel counts the phyla in "
        "which the gene is detected; the right panel counts the organisms, on a "
        "logarithmic scale so that rare and common genes stay visible together. "
        "Bars are coloured by color group. Read a row across to compare how "
        "broadly a gene is distributed taxonomically (left) with how many "
        "genomes carry it (right); the genes labelled <i>universal</i> are "
        "present in every phylum and therefore cannot discriminate between "
        "them."),
    "fig02_phylum_prevalence.png": (
        "Heatmap of gene prevalence. Rows are genes, grouped by color group (the "
        "colour strip on the left marks the group); columns are phyla; colour "
        "is the fraction of the genomes of that phylum carrying the gene "
        "(dark = absent, yellow = present in every genome). Columns follow the "
        "Bray-Curtis clustering of the phyla, so similar phyla sit next to each "
        "other. Read it to see which genes are ubiquitous and which are "
        "confined to a few phyla."),
    "fig03_phylum_dendrogram.png": (
        "Hierarchical clustering of the phyla. The distance between two phyla "
        "is the Bray-Curtis distance between their gene-prevalence profiles "
        "(average linkage), so phyla joined close to the origin have similar "
        "gene content. Only phyla with at least %d genomes are drawn, to keep "
        "the tree readable; the remaining taxa, including the small and "
        "Candidatus phyla, keep their leaf position in the taxon table "
        "and in tsv/<prefix>_taxon_order.tsv. Labels are coloured by "
        "kingdom (grey = unresolved), and the number of genomes behind each "
        "phylum is given in the label." % FIG_CLUSTER_MIN_GENOMES),
    "fig05_cooccurrence_scatter.png": (
        "Two panels. Left: violin plots of phi, the presence/absence "
        "association of every tested pair, for pairs within a group and "
        "pairs between groups. Violin width shows the density of pairs at "
        "each phi value, and the narrow inner box marks the median and "
        "interquartile range; phi = 0 means no association. Right: the %d "
        "strongest significant pairs with at least %d shared genomes and no "
        "superfamily profile, ranked by phi. Bar colour distinguishes "
        "within-group and between-group pairs; the text gives shared genomes "
        "and fold enrichment. Phi, unlike fold enrichment, is not inflated by "
        "rare genes; exact p-values are in the table."
        % (TOP_PAIRS_FIG, MIN_PAIR_FIG_SUPPORT)),
    "fig06_group_completeness.png": (
        "Heatmap of group completeness per phylum: colour is the percentage of "
        "the organisms of that phylum carrying every gene of the group at "
        "once. Rows are groups, columns phyla. Read a cell as how often the "
        "whole block is present together; a low value in a phylum where the "
        "individual genes are common indicates a block that is frequently "
        "partial."),
    "fig08_tree_signal.png": (
        "Left panel: for the genes with the strongest phylogenetic signal, the "
        "taxonomic composition of the best supported clade, each segment being "
        "the share of the clade's leaves that belongs to a phylum. Right panel: "
        "-log10 of the Bonferroni-corrected p-value of that clade, with red bars "
        "for the significant ones. Read the left panel to see which lineage the "
        "signal comes from and the right panel to see how strong it is."),
    "fig09_domain_prevalence.png": (
        "Heatmap of gene prevalence per domain, in the same layout as the "
        "phylum heatmap: rows are genes grouped by color group, columns are domains, "
        "colour is the fraction of the genomes of the domain carrying the gene. "
        "It is the coarsest view of the same table and is meant to be read "
        "before the kingdom and phylum versions."),
    "fig10_class_prevalence.png": (
        "Heatmap of gene prevalence per class: rows are genes grouped by "
        "color group, columns are classes, colour is the fraction of the genomes of "
        "the class carrying the gene. Same layout as the phylum heatmap, at an "
        "intermediate taxonomic depth."),
    "fig11_order_prevalence.png": (
        "Heatmap of gene prevalence per order: rows are genes grouped by "
        "color group, columns are orders, colour is the fraction of the genomes of "
        "the order carrying the gene. Same layout as the phylum heatmap, at the "
        "finest rank analysed."),
    "fig18_kingdom_prevalence.png": (
        "Heatmap of gene prevalence per kingdom: rows are genes grouped by "
        "color group, columns are kingdoms, colour is the fraction of the genomes "
        "of the kingdom carrying the gene. Same layout as the phylum heatmap, "
        "at a depth between domain and phylum."),
    "fig12_group_prevalence.png": (
        "Heatmap of group prevalence per phylum. Rows are the phyla with "
        "enough genomes to enter the within-phylum test (the same threshold "
        "used in the next figure), labelled with their number of genomes and "
        "ordered by their mean prevalence across groups; "
        "columns are the groups taken from --color_by_group, and colour is the "
        "percentage of the genomes of the phylum in which the group is "
        "complete (at least two thirds of its genes detected), with the value "
        "printed inside the cells above 50%. Read a row to see which groups a "
        "phylum uses, and a column to see how widely a group is distributed."),
    "fig13_group_cooccurrence.png": (
        "Two heatmaps of the same group pairs. Left: fold enrichment of "
        "co-occurrence over all genomes (observed divided by expected, so 1 "
        "means independence). Right: median fold enrichment computed separately "
        "inside each phylum with enough genomes, that is, after removing the "
        "differences between phyla. A pair that is enriched on the left but not "
        "on the right is explained by the taxonomic composition of the dataset; "
        "a pair enriched on both sides is not. Cells marked with an asterisk "
        "are significant with fold above 2 in at least two independent phyla; "
        "grey cells have no phylum where the test could be run."),
    "fig14_genomic_linkage.png": (
        "Horizontal bars: for each gene, the percentage of the genomes carrying "
        "both that gene and the focus gene in which the two lie at most the "
        "configured number of coding sequences apart. The dashed vertical line "
        "is the background rate, the median over all genes; bars far to its "
        "right are genes that sit in the same genomic neighbourhood as the "
        "focus gene, and bars at the background show no physical association. "
        "The label gives the percentage and the fold over the background."),
    "fig15_profile_specificity.png": (
        "Horizontal bars: the median number of copies per genome detected for "
        "each gene, with the percentage of genomes carrying exactly one copy "
        "printed next to the bar. Bars are coloured by profile class. A gene "
        "detected in several copies in most genomes indicates an HMM profile "
        "that matches a whole protein superfamily rather than one specific "
        "enzyme, so its presence/absence should be read with caution."),
    "fig16_module_status.png": (
        "Stacked bars: for each score defined in the module file, the "
        "percentage of genomes whose module status is complete, partial, "
        "absent or not evaluable. Every domain is shown, together with each "
        "phylum with at least %d genomes. Domain rows (Bacteria, Archaea) "
        "are shown first, "
        "separated from the phyla, because they summarise all genomes of the "
        "domain. Phyla are ordered by their percentage of complete genomes. "
        "This is the module-oriented view, independent of the "
        "--color_by_group groups, and it can combine overlapping gene sets."
        % MIN_TAXON_SIZE),
    "fig17_module_relationship.png": (
        "Scatter of the first two module scores defined in the module file, "
        "one point per organism, coloured by domain. "
        "A small deterministic jitter separates organisms that share the same "
        "discrete score. Scores above two thirds indicate a largely complete "
        "module, so organisms in the upper-right region are high for both "
        "modules, whereas those near one axis are high for only one. Gene "
        "presence is not proof of function; use the per-organism table to "
        "inspect the underlying modules."),
}


def figure_help(name):
    """Help text for a figure, including the per-rank operon figures."""
    if name in FIGURE_HELP:
        return FIGURE_HELP[name]
    if name.startswith("fig19_operon_length_by_"):
        rank = name[len("fig19_operon_length_by_"):-4]
        return (
            "Horizontal boxplot of the number of same-strand panel genes "
            "retained around the GOI in each %s. The walk stops on that side "
            "at an opposite-strand gene, at an intergenic gap larger than the "
            "configured maximum, or at the window edge. Groups with fewer "
            "than the configured minimum number of organisms are omitted. "
            "The label gives the number of organisms behind each %s, and the "
            "fill colour is the resolved colour-by rank." % (rank, rank))
    if name.startswith("fig20_operon_length_violin_by_"):
        rank = name[len("fig20_operon_length_violin_by_"):-4]
        return (
            "Violin + box + median of the number of same-strand panel genes "
            "retained around the GOI in each %s. The violin shows the "
            "smoothed density of the operon length, the white box marks the "
            "median and interquartile range, and the diamond is the median. "
            "A group with a constant length is drawn as a line because it has "
            "no density to estimate. Groups with fewer than the configured "
            "minimum number of organisms are omitted." % rank)
    return ""


def build_html(ctx):
    figures = ctx["figures"]
    path_of = {name: path for name, _, path in figures}
    title_of = {name: title for name, title, _ in figures}

    def figure(name, caption=None):
        if name not in path_of:
            warn("[report] figure not produced, skipped in the HTML: %s" % name)
            return ""
        help_text = figure_help(name)
        return ("<figure><img src='%s' alt='%s'><figcaption>%s</figcaption>"
                "%s</figure>"
                % (embed_png(path_of[name]), title_of.get(name, name),
                   caption or title_of.get(name, name),
                   "<p class='fighelp'>%s</p>" % help_text if help_text else ""))

    cooc = ctx["cooc"]
    breadth = ctx["breadth"]
    significant = cooc[cooc["significant"]]
    top = cooc[cooc["n_both"] >= MIN_PAIR_FIG_SUPPORT].sort_values(
        ["phi", "fold_enrichment"], ascending=[False, False]).head(TOP_PAIRS)
    tree_df = ctx["tree_df"]
    n_taxa = ctx["n_taxa_total"]
    odds, pval = ctx["coherence_test"]
    prefix = ctx["prefix"]

    p = []
    p.append("<!DOCTYPE html><html lang='en'><head><meta charset='utf-8'>")
    p.append("<meta name='viewport' content='width=device-width,initial-scale=1'>")
    p.append("<title>SynteniTOL report</title>")
    p.append("<style>%s</style></head><body><div class='wrap'>" % CSS)

    p.append("<nav><h2>Contents</h2><ol>")
    for anchor, title in [("overview", "Dataset overview"),
                           ("breadth", "Gene breadth and distribution"),
                           ("cooc", "Genome-level co-occurrence"),
                           ("group", "Co-occurrence by group"),
                           ("operon", "Operon structure around the GOI"),
                           ("taxa", "Co-occurrence across ranks"),
                           ("tree", "Phylogenetic signal"),
                           ("cluster", "Taxon clustering"),
                           ("modules", "Group coherence"),
                           ("scores", "Module scores"),
                           ("files", "Output files")]:
        p.append("<li><a href='#%s'>%s</a></li>" % (anchor, title))
    p.append("</ol></nav><main>")

    p.append("<h1>SynteniTOL report</h1>")
    p.append("<p class='sub'>Distribution of the %d genes of the profiling "
             "dataset over %d organisms, their taxonomic signal, their "
             "genome-level co-occurrence and their operon structure around "
             "the GOI.</p>"
             % (ctx["n_genes"], ctx["n_org"]))

    # 1 overview
    p.append("<h2 id='overview'>1. Dataset overview</h2>")
    p.append("<div class='kpis'>")
    for value, label in [(ctx["n_org"], "organisms"),
                          (ctx["n_genes"], "genes"),
                          (len(ctx["modules"]), "color groups"),
                          (len(cooc), "gene pairs tested"),
                          (len(significant), "significant pairs"),
                          (n_taxa["kingdom"], "kingdoms"),
                          (n_taxa["phylum"], "phyla"),
                          (n_taxa["order"], "orders")]:
        p.append("<div class='kpi'><div class='v'>%s</div><div class='l'>%s</div>"
                 "</div>" % (_fmt(value), label))
    p.append("</div>")
    p.append("<div class='card'><h3>Inputs</h3><ul>")
    for label, path in ctx["inputs"].items():
        p.append("<li><b>%s</b>: <code>%s</code></li>" % (label, path))
    p.append("</ul><h3>Groups</h3>")
    p.append("<p class='note'>The groups are exactly the groups of "
             "<code>--color_by_group</code>, the only categories this report "
             "uses. A group may carry a name in the command line "
             "(<code>name:gene1-gene2</code>); unnamed groups are numbered "
             "here. Section 4 uses the same groups.</p>")
    if ctx.get("skipped_groups") is not None and not ctx["skipped_groups"].empty:
        p.append("<p class='note'>Skipped groups (some of their genes are not "
                 "in <code>%s</code>, so the group would measure a different "
                 "set): %s.</p>"
                 % (PROFILING_FILE,
                    "; ".join("%s (missing %s)" % (r["group"], r["missing"])
                              for _, r in ctx["skipped_groups"].iterrows())))
    p.append("<table><thead><tr><th>group</th><th>genes</th>"
             "</tr></thead><tbody>")
    for mi, (_, members, _r) in enumerate(ctx["modules"]):
        colour = ctx["module_colors"][mi]
        cell = "; ".join("<b>%s</b>" % gene for gene in members)
        p.append("<tr><td><span style='display:inline-block;width:9px;height:9px;"
                 "border-radius:50%%;background:%s;margin-right:6px'></span>"
                 "%s</td><td style='white-space:normal'>%s</td></tr>"
                 % (colour, ctx["module_names"][mi], cell))
    p.append("</tbody></table>")
    p.append("<h3>Profiles analysed</h3>")
    p.append("<p class='note'>Every profile present in <code>%s</code> is "
             "reported: that file lists the profiles actually searched "
             "(<code>--cogs</code> plus <code>--custom_hmm_profiles</code>). "
             "<code>--gene_order</code>, when present, only fixes the order; "
             "profiles missing from it are appended instead of dropped. The "
             "source column comes from <code>%s</code>.</p>"
             % (PROFILING_FILE, RUN_COMMAND_FILE))
    p.append("<table><thead><tr><th>profile</th><th>group</th>"
             "<th>source</th></tr></thead><tbody>")
    for gene in ctx["genes"]:
        p.append("<tr><td><b>%s</b></td><td>%s</td><td>%s</td></tr>"
                 % (gene,
                    ctx["module_names"][ctx["gene_module"][gene]],
                    ctx["source_of"].get(gene, "not listed in run command")))
    p.append("</tbody></table>")
    if ctx["unassigned"]:
        p.append("<p class='note'>%d organism/rank assignments have no taxon "
                 "at that rank (the taxon is simply not defined in the NCBI "
                 "taxonomy used); those organisms are excluded from the "
                 "taxon-level matrices of that rank.</p>" % ctx["unassigned"])
    p.append("</div>")

    # 2 breadth and profile specificity
    p.append("<h2 id='breadth'>2. Gene breadth and distribution</h2>")
    p.append("<p>How widely each gene is distributed. 'Universal' flags the "
             "genes present in every phylum: they carry no taxonomic signal, "
             "so the binary taxon-level correlations are reported as NA for "
             "them.</p>")
    p.append(figure("fig01_gene_breadth.png"))

    # The copy number is the quality check of the hits, so it comes right
    # after the breadth bar chart, before the breadth table.
    p.append("<h3>Profile specificity: copies detected per genome</h3>")
    if ctx["specificity"] is not None and not ctx["specificity"].empty:
        p.append("<p>The protein-level table also gives the number of copies "
                 "detected per genome. A gene found in many copies in most "
                 "genomes marks an HMM profile that covers a protein "
                 "superfamily rather than a single enzyme; such genes are "
                 "flagged as <i>superfamily</i> and their presence/absence is "
                 "not informative about one specific function. Read this "
                 "figure before the table below: it tells which rows describe "
                 "one enzyme and which describe a family.</p>")
        p.append(figure("fig15_profile_specificity.png"))
    else:
        p.append("<p class='empty'>The protein-level table "
                 "(<code>%s</code>) was not found next to the script, so the "
                 "copy-number analysis is skipped.</p>" % DATAFRAME_FILE)

    p.append("<h3>Gene breadth per profile</h3>")
    p.append("<p>One row per HMM profile. The <code>gene</code> column is the "
             "identifier of the profile (a COG accession or the name of a "
             "custom profile), so in this dataset each <i>gene</i> is a "
             "profile. The copy-number columns come from the protein-level "
             "table and repeat the numbers of the figure above: "
             "<code>median_copies</code> = median number of copies per genome "
             "among the genomes where the profile is detected; "
             "<code>pct_single_copy</code> = percentage of those genomes with "
             "exactly one copy; <code>max_copies</code> = maximum observed; "
             "<code>profile_class</code> = marker / broad / superfamily.</p>")
    if "median_copies" in breadth.columns:
        breadth_cols = ["gene", "group", "n_organisms",
                        "median_copies", "pct_single_copy", "max_copies",
                        "profile_class", "n_domain", "n_kingdom", "n_phylum",
                        "n_class", "n_order", "universal", "informative"]
    else:
        breadth_cols = ["gene", "group", "n_organisms",
                        "n_domain", "n_kingdom", "n_phylum", "n_class",
                        "n_order", "universal", "informative"]
    p.append(html_table(breadth, [c for c in breadth_cols if c in breadth.columns],
                        max_rows=60))
    p.append("<p class='note'><b>informative = no</b> marks genes whose HMM "
             "profile matches a protein superfamily (several copies per genome "
             "in most organisms; see the profile specificity figure above). "
             "Their presence/absence measures the family, not one specific "
             "enzyme.</p>")

    # 3 co-occurrence
    p.append("<h2 id='cooc'>3. Genome-level co-occurrence</h2>")
    p.append("<p>For every pair of genes, a Fisher exact test on the 2x2 "
             "table of presence/absence over all %d organisms. The fold "
             "enrichment is the observed over the expected number of genomes "
             "carrying both genes; p-values are Bonferroni corrected over all "
             "%d pairs (alpha = %s).</p>"
             % (ctx["n_org"], ctx["n_tests"], ctx["alpha"]))
    broad = sorted(set(ctx["breadth"].loc[~ctx["breadth"]["informative"], "gene"]))
    if broad:
        p.append("<p class='note'><b>Superfamily profiles.</b> The HMM profile "
                 "of %s matches a whole protein family (several copies per "
                 "genome in most organisms; see section 2), so any pair that "
                 "involves one of them describes the family rather than one "
                 "specific enzyme. Those pairs are marked "
                 "<code>pair_informative = no</code>.</p>" % ", ".join(
                     "<code>%s</code>" % g for g in broad))
    p.append("<p>The figure has two panels. The left panel compares phi, a "
             "presence/absence association measure, for pairs within a group "
             "and pairs between groups using violin plots; the inner box "
             "marks the median and interquartile range. The right panel labels "
             "the %d strongest significant pairs with at least %d shared "
             "genomes and no superfamily profile, ranked by phi. The table "
             "below lists the %d pairs with the highest phi association.</p>"
             % (TOP_PAIRS_FIG, MIN_PAIR_FIG_SUPPORT, TOP_PAIRS))
    p.append(figure("fig05_cooccurrence_scatter.png"))
    p.append("<h3>Top %d co-occurring pairs</h3>" % TOP_PAIRS)
    p.append("<p>The %d pairs with the highest phi association and at least "
             "%d shared genomes. The same columns are in "
             "<code>tsv/%s_cooccurrence_genome.tsv</code> for every tested "
             "pair.</p>" % (TOP_PAIRS, MIN_PAIR_FIG_SUPPORT, prefix))
    p.append(html_table(top, ["gene_a", "gene_b", "n_both", "n_organisms_a",
                               "n_organisms_b", "fold_enrichment", "jaccard",
                               "phi", "p_bonferroni", "significant",
                               "pair_informative"], max_rows=TOP_PAIRS))
    p.append("<p class='note'><b>Column notes.</b> <b>phi</b> = correlation "
             "between the two presence/absence vectors: 0 means independence, "
             "1 means the two genes always occur together, and -1 means they "
             "never share a genome. Unlike fold enrichment, phi is not "
             "inflated by how rare the genes are. <b>jaccard</b> = "
             "|A&nbsp;&cap;&nbsp;B| / |A&nbsp;&cup;&nbsp;B|: the fraction of "
             "the genomes that carry at least one of the two genes in which "
             "both are present. It ranges from 0 (the two genes never share a "
             "genome) to 1 (every genome carrying one carries the other); "
             "unlike the fold enrichment it is not inflated by how common the "
             "genes are, so it measures how tightly the two genes share their "
             "carrier genomes. <b>p_bonferroni</b> = the Fisher exact p-value "
             "of the 2&times;2 presence/absence table multiplied by the number "
             "of pairs tested (%d) and capped at 1; it is the "
             "multiple-testing-corrected probability of seeing an association "
             "at least this strong by chance, and a pair is flagged "
             "<code>significant</code> when it is &le; %s.</p>"
             % (ctx["n_tests"], ctx["alpha"]))

    # 3b mutual exclusion
    excl = ctx["exclusive"]
    p.append("<h3>Mutually exclusive pairs</h3>")
    if excl.empty:
        p.append("<p class='empty'>No pair of genes is mutually exclusive in "
                 "this dataset.</p>")
    else:
        p.append("<p>%d pairs of genes are never found in the same genome, "
                 "even though each of them is present in at least %d genomes. "
                 "This is the opposite of co-occurrence and it is worth "
                 "separating from it: the two blocks below split the "
                 "organisms that carry either gene into disjoint sets.</p>"
                 % (len(excl), MIN_EXCLUSIVE_PRESENCE))
        p.append("<p class='note'>Read the <i>expected</i> column together "
                 "with the p-value: a zero overlap is only informative when "
                 "the number of genomes expected to carry both genes is "
                 "clearly above zero. When the expected count is close to "
                 "zero the absence of co-occurrence is what chance alone "
                 "would produce, and the p-value says so.</p>")
        p.append(html_table(excl, ["gene_a", "gene_b", "group_a", "group_b",
                                   "n_organisms_a", "n_organisms_b", "n_both",
                                   "n_expected", "p_fisher", "p_bonferroni",
                                   "significant", "pair_informative"],
                             max_rows=40))

    # 4 group level
    p.append("<h2 id='group'>4. Co-occurrence by group</h2>")
    p.append("<p>Sections 2 and 3 treat the genes one by one. This section "
             "regroups them into the <code>--color_by_group</code> groups, "
             "reads a group as present when most of its genes are, and "
             "repeats the analysis after removing the differences between "
             "phyla.</p>")

    defs = ctx.get("group_definitions")
    if defs is None or defs.empty:
        p.append("<p class='empty'>No group has all of its genes in the "
                 "profiling file.</p>")
    else:
        p.append("<h3>Group definitions</h3>")
        p.append("<p>A group counts as present in an organism when at least "
                 "%d%% of its genes are detected; the exact number required "
                 "for each group is in the table below. A group is used only "
                 "when every one of its genes is in the profiling file, so "
                 "that it never measures a redefined set.</p>"
                 % round(100 * ctx["group_min_fraction"]))
        p.append(html_table(defs, ["group", "genes", "n_genes",
                                   "n_required"], max_rows=30,
                            wrap=("genes",)))

        p.append("<h3>Prevalence by domain</h3>")
        p.append("<p>Percentage of the genomes of each domain in which the "
                 "group is complete. The same numbers per phylum are in the "
                 "figure and in the TSV file.</p>")
        p.append(html_table(ctx["group_domain"], max_rows=30))

        p.append("<h3>Prevalence per phylum</h3>")
        p.append(figure("fig12_group_prevalence.png"))

        p.append("<h3>Co-occurrence: global vs. within phylum</h3>")
        p.append("<p>For every pair of groups, the fold enrichment over all "
                 "genomes and the median of the fold enrichments computed "
                 "separately inside each phylum with at least %d organisms. "
                 "The second column is the control for a shared evolutionary "
                 "history: a pair that is enriched only globally is explained "
                 "by the taxonomic composition of the dataset. The "
                 "within-phylum tests are uncorrected; the last two columns "
                 "give the number of phyla tested and the number in which the "
                 "pair is significant with fold above 2.</p>"
                 % ctx["group_phylum_min"])
        p.append(figure("fig13_group_cooccurrence.png"))
        pw = ctx.get("group_cooc")
        if pw is not None and not pw.empty:
            p.append(html_table(pw, ["group_a", "group_b", "n_both",
                                     "n_expected", "fold_global", "p_global",
                                     "fold_within_phylum", "n_phyla_tested",
                                     "n_phyla_enriched", "survives_phyla"],
                                max_rows=60))

    # 4b linkage
    p.append("<h3>Genomic linkage</h3>")
    p.append("<p class='note'>Profile specificity (copies per genome) is "
             "reported in section 2, next to the gene breadth figure and in "
             "the breadth table.</p>")
    linkage = ctx.get("linkage")
    if linkage is None or linkage.empty:
        reason = ctx.get("linkage_reason")
        if reason:
            p.append("<p class='empty'>The genomic-linkage analysis was "
                     "skipped: %s.</p>" % reason)
        else:
            p.append("<p class='empty'>The protein-level table "
                     "(<code>%s</code>) was not found next to the script, so "
                     "the genomic-linkage analysis is skipped. It only needs "
                     "the locus tags of the same hits.</p>" % DATAFRAME_FILE)
    else:
        if ctx.get("linkage_reason"):
            p.append("<p class='note'>Genomic-linkage note: %s.</p>"
                     % ctx["linkage_reason"])
        p.append("<p>Co-occurrence in the same genome does not imply that the "
                 "genes sit together. This part uses the locus tags of the "
                 "protein-level table to measure, for every gene, the "
                 "percentage of the genomes that carry it together with "
                 "<code>%s</code> in which the two lie at most %d coding "
                 "sequences apart. The background is the median over all "
                 "genes.</p>" % (ctx["linkage_focus"], ctx["linkage_max_cds"]))
        p.append(figure("fig14_genomic_linkage.png"))
        p.append(html_table(linkage, ["gene", "n_assemblies", "pct_linked",
                                      "median_distance", "fold_over_background"],
                            max_rows=60))

    # 4c operon structure
    p.append("<h3 id='operon'>Operon structure around the GOI</h3>")
    operon_summary = ctx.get("operon_summary")
    if operon_summary is None or operon_summary.empty:
        reason = ctx.get("operon_reason")
        if reason:
            p.append("<p class='empty'>The operon analysis was skipped: %s."
                     "</p>" % reason)
        else:
            p.append("<p class='empty'>The operon analysis produced no rows."
                     "</p>")
    else:
        goi = ctx.get("operon_goi") or ctx.get("linkage_focus")
        p.append("<p>Starting from <code>%s</code>, the genomic context is "
                 "walked independently in both directions. Only genes on the "
                 "same strand as the GOI are retained; an opposite-strand gene "
                 "stops the walk on that side only. Two consecutive genes stay "
                 "in the same operon while their intergenic gap is at most "
                 "<strong>%d bp</strong>.</p>"
                 % (goi, ctx["operon_max_gap"]))
        p.append("<p class='note'>synteny.log: <code>%s</code>. The GOI is "
                 "<code>--query_profile</code> when present in "
                 "<code>run_command.txt</code>, otherwise the first gene in "
                 "<code>--cogs</code>. Groups with fewer than %d organisms are "
                 "not plotted; the fill colour is the resolved "
                 "<code>--color-by</code> rank.</p>"
                 % (ctx["operon_synteny_path"], ctx["operon_min_org"]))
        kpi = pd.DataFrame([
            {"metric": "GOI", "value": goi},
            {"metric": "Maximum intergenic gap (bp)",
             "value": ctx["operon_max_gap"]},
            {"metric": "Organisms with the GOI",
             "value": int(len(operon_summary))},
            {"metric": "GOI not found in context",
             "value": int(ctx.get("operon_missing_goi") or 0)},
            {"metric": "Median retained genes",
             "value": round(float(operon_summary["n_total"].median()), 2)},
            {"metric": "Mean retained genes",
             "value": round(float(operon_summary["n_total"].mean()), 2)},
        ])
        p.append(html_table(kpi, ["metric", "value"], max_rows=20))
        for rank in ctx["operon_ranks"]:
            p.append("<h4>%s</h4>" % rank.capitalize())
            p.append(figure("fig20_operon_length_violin_by_%s.png" % rank))
            by_rank = ctx.get("operon_by_rank")
            if by_rank is not None and not by_rank.empty:
                sub = by_rank[by_rank["rank"] == rank]
                p.append(html_table(
                    sub, ["taxon", "n_organisms", "median_n_total",
                          "mean_n_total", "pct_no_retained",
                          "median_operon_span_bp"], max_rows=60))
        p.append("<p class='note'>The boxplot version of each operon figure "
                 "is also written to <code>figures/fig19_operon_length_by_"
                 "&lt;rank&gt;.png</code> and <code>.svg</code>.</p>")
        p.append("<h4>Per-organism operon summary (first 40 rows)</h4>")
        p.append(html_table(
            operon_summary,
            ["organism", "n_left", "n_right", "n_total", "left_block",
             "right_block", "operon_span_bp", "domain", "phylum", "order"],
            max_rows=40, wrap=("organism",)))

    # 5 taxa
    p.append("<h2 id='taxa'>5. Co-occurrence across taxonomic ranks</h2>")
    p.append("<p>The same question one level up: instead of whether two genes "
             "sit in the same genome, whether they co-occur in the same taxon. "
             "The phi coefficient measures the association between the two "
             "genes across taxa.</p>")
    for rank in RANKS:
        sub = ctx["tax_cooc"][ctx["tax_cooc"]["rank"] == rank]
        sub = sub.dropna(subset=["phi"]).sort_values("phi", ascending=False)
        p.append("<h3>%s (n = %d taxa)</h3>" % (rank.capitalize(), n_taxa[rank]))
        p.append(figure("fig%02d_%s_prevalence.png" % (
            FIG_NUMBER[rank], rank)))
        p.append(html_table(sub, ["gene_a", "gene_b", "n_taxa_both", "n_taxa_a",
                                  "n_taxa_b", "jaccard", "phi"], max_rows=25))

    # 5 tree
    p.append("<h2 id='tree'>6. Phylogenetic signal</h2>")
    if tree_df.empty:
        p.append("<p class='empty'>The tree could not be matched to the "
                 "profiling data.</p>")
    else:
        p.append("<p>The tree is pruned to the leaves that have profiling "
                 "data. For every gene, each node of the pruned tree is tested "
                 "for enrichment with an upper-tail hypergeometric test, and "
                 "two clades are reported: the <b>best clade</b> is the most "
                 "enriched significant node, i.e. the tightest group that "
                 "concentrates the gene, and the <b>widest clade</b> is the "
                 "significant node with the most leaves, i.e. the scale over "
                 "which the enrichment still holds. A gene is flagged as "
                 "<b>restricted</b> when its best clade concentrates it at "
                 "least twice above the background rate. Nodes with fewer than "
                 "%d leaves are ignored and the p-values are corrected for the "
                 "%d tested nodes.</p>"
                 % (ctx["min_clade_size"], ctx["tree_res"].get("n_tests", 0)))
        p.append(figure("fig08_tree_signal.png"))
        p.append(html_table(tree_df, ["gene", "n_leaves", "n_with_gene",
                                       "best_clade_size",
                                       "best_clade_n_with_gene", "enrichment",
                                       "p_bonferroni", "significant",
                                       "restricted", "widest_clade_size",
                                       "widest_clade_enrichment",
                                       "best_clade_taxa"],
                             max_rows=60, wrap=("best_clade_taxa",)))

    # 6 clustering
    p.append("<h2 id='cluster'>7. Taxon clustering</h2>")
    p.append("<p>Taxa are ordered by hierarchical clustering with Bray-Curtis "
             "distances computed on the gene-by-taxon prevalence matrix (the "
             "fraction of the genomes of each taxon carrying each gene), using "
             "average linkage. The tree is reported as such, without being cut "
             "into a fixed number of clusters: how many groups the taxa form, "
             "and where they separate, depends on the dataset and on the "
             "distance at which the tree is read, so the branch heights carry "
             "the information and an arbitrary cut would impose a grouping that "
             "has no meaning in another dataset. The figure draws only the "
             "phyla with at least %d genomes, because the long tail of small "
             "and <i>Candidatus</i> phyla makes the tree unreadable; the leaf "
             "order of every taxon and rank, including those not drawn, is in "
             "the table below and in <code>tsv/%s_taxon_order.tsv</code>. "
             "Labels are coloured by kingdom (grey = unresolved) and carry the "
             "number of genomes behind each phylum.</p>"
             % (FIG_CLUSTER_MIN_GENOMES, prefix))
    if ctx.get("unclustered_ranks"):
        p.append("<p class='note'>%s not clustered: %s. A rank needs at least "
                 "three taxa before a dendrogram is meaningful.</p>"
                 % (", ".join(r for r, _ in ctx["unclustered_ranks"]),
                    "; ".join("the %s rank has only %d taxa" % (r, n)
                              for r, n in ctx["unclustered_ranks"])))
    p.append(figure("fig03_phylum_dendrogram.png"))
    order_rows = []
    for rank in RANKS:
        if rank not in ctx["clusters"]:
            continue
        cl = ctx["clusters"][rank]
        sizes = ctx["presence_matrices"][rank]["sizes"]
        for position, taxon in enumerate(cl["order"], start=1):
            order_rows.append({"rank": rank, "taxon": taxon,
                               "position": position,
                               "n_organisms": sizes[taxon],
                               "small_taxon": sizes[taxon] < MIN_TAXON_SIZE})
    p.append("<p class='note'>Leaf order of every rank along its own tree "
             "(position 1 is the first leaf); ranks are ordered independently, "
             "so positions are not comparable between ranks.</p>")
    p.append(html_table(pd.DataFrame(order_rows), max_rows=120))

    # 7 groups
    p.append("<h2 id='modules'>8. Coherence of the groups</h2>")
    p.append("<p>Are the genes that the user grouped together also the ones "
             "that co-occur in the same organisms? Fisher exact test on the "
             "2x2 table of significant pairs within versus between groups: "
             "odds ratio %s, p = %s.</p>" % (_fmt(odds), _fmt(pval)))
    p.append(html_table(ctx["group_coherence"], max_rows=30))
    p.append(figure("fig06_group_completeness.png"))

    # 9 module scores
    p.append("<h2 id='scores'>9. Module scores</h2>")
    module_defs = ctx.get("module_defs")
    if module_defs is None or module_defs.empty:
        p.append("<p class='empty'>No module definition file was found. Add "
                 "<code>%s</code> to the results directory, or pass "
                 "<code>--modules FILE</code>, to score overlapping "
                 "user-defined modules.</p>" % MODULE_FILE)
    else:
        labels = ctx.get("module_score_labels") or []
        if labels:
            p.append("<p class='note'>Scores defined in the module file: %s.</p>"
                     % ", ".join("<code>%s</code>"
                                 % label.replace("&", "&amp;")
                                 .replace("<", "&lt;")
                                 .replace(">", "&gt;")
                                 for label in labels))
        p.append("<p>Modules are evaluated independently of "
                 "<code>--color_by_group</code>, so they can overlap. Each "
                 "module is a set of steps; a step is satisfied by any of its "
                 "alternative profiles (separated by <code>|</code>), and the "
                 "module is present when at least <code>min_steps</code> of "
                 "its available steps are detected. Modules sharing an "
                 "<code>alternative_group</code> are alternative routes: only "
                 "the best one is used for the score. The score is the "
                 "weighted mean of its module fractions and ranges from 0 to "
                 "1. Status is "
                 "<b>complete</b> when every required group is present, "
                 "<b>partial</b> when only some are, <b>absent</b> when none "
                 "are, and <b>not evaluable</b> when a required group has no "
                 "usable profile in this panel.</p>")
        p.append("<p class='note'>A gene-level module is a hypothesis about "
                 "functional potential, not proof that the module is active. "
                 "Use expression, proteomics, metabolomics or biochemical "
                 "evidence to distinguish gene presence from function.</p>")
        p.append("<p class='note'>Definitions: <code>%s</code>. The file is "
                 "read from the results directory or from "
                 "<code>--modules</code>. A module with an empty "
                 "<code>scores</code> column is reported but not folded into "
                 "any score; this is useful for partial alternatives that "
                 "should be inspected separately.</p>"
                 % (ctx.get("module_path") or MODULE_FILE))
        p.append("<h3>Module definitions</h3>")
        p.append(html_table(module_defs, ["module", "steps", "min_steps",
                                          "required", "scores", "n_steps",
                                          "n_steps_available",
                                          "missing_steps", "description"],
                            max_rows=60,
                            wrap=("steps", "missing_steps", "description")))

        summary = ctx.get("module_summary")
        if summary is not None and not summary.empty:
            p.append("<h3>Status by domain</h3>")
            p.append("<p>Percentage of the genomes of each domain in each "
                     "module status, and the mean score. The same table is in "
                     "<code>tsv/%s_module_summary.tsv</code> for every rank.</p>"
                     % prefix)
            domain = summary[summary["rank"] == "domain"].copy()
            p.append(html_table(domain, ["score", "taxon", "n_organisms",
                                          "pct_complete", "pct_partial",
                                          "pct_absent", "pct_not_evaluable",
                                          "mean_score"], max_rows=30))

            p.append("<h3>Status per phylum and domain</h3>")
            p.append("<p>The figure repeats the domain rows (Bacteria, "
                     "Archaea) at the top, separated from the phyla. The "
                     "table below lists phyla only; the domain values are in "
                     "the table above.</p>")
            p.append(figure("fig16_module_status.png"))
            phylum = summary[summary["rank"] == "phylum"].copy()
            phylum = phylum[phylum["n_organisms"] >= MIN_TAXON_SIZE]
            phylum = phylum.sort_values(["score", "pct_complete"],
                                         ascending=[True, False])
            p.append(html_table(phylum, ["score", "taxon", "n_organisms",
                                          "pct_complete", "pct_partial",
                                          "pct_absent", "pct_not_evaluable",
                                          "mean_score"], max_rows=60))

        relationship = ctx.get("module_relationship")
        if relationship is not None and not relationship.empty:
            p.append("<h3>Relationship between the first two scores</h3>")
            p.append("<p>Joint status of <code>%s</code> and "
                     "<code>%s</code> for every phylum. A row with both "
                     "scores complete is a genome with the two modules; a row "
                     "with one complete and the other absent separates the "
                     "modules. This is the table behind the next figure.</p>"
                     % (ctx["module_score_labels"][0],
                        ctx["module_score_labels"][1]))
            p.append(figure("fig17_module_relationship.png"))
            rel = relationship[relationship["rank"] == "phylum"].copy()
            p.append(html_table(rel, max_rows=80))

    # 10 files
    p.append("<h2 id='files'>10. Output files</h2>")
    p.append("<div class='card'><ul>")
    for name in ["report.html", "report.txt"]:
        p.append("<li><code>%s%s</code></li>"
                 % (prefix, os.path.splitext(name)[1]))
    for name in OUTPUT_TSVS:
        p.append("<li><code>tsv/%s_%s</code></li>" % (prefix, name))
    p.append("</ul><p class='note'>Figures are in <code>figures/</code>; the "
             "TSV tables are in <code>tsv/</code>.</p>")
    p.append("</div>")

    p.append("<footer>Generated by <code>report.py</code>. "
             "Co-occurrence is an inference from presence/absence patterns "
             "across genomes; on its own it does not demonstrate physical "
             "linkage.</footer>")
    p.append("</main></div></body></html>")
    return "".join(p)


def build_text_report(ctx):
    cooc = ctx["cooc"]
    breadth = ctx["breadth"]
    tree_df = ctx["tree_df"]
    odds, pval = ctx["coherence_test"]
    significant = cooc[cooc["significant"]]
    lines = []
    add = lines.append
    add("=" * 78)
    add("SYNTENITOL REPORT")
    add("=" * 78)
    add("")
    add("Inputs")
    for label, path in ctx["inputs"].items():
        add("  %-12s %s" % (label, path))
    add("")
    add("Dataset")
    add("  organisms          %d" % ctx["n_org"])
    add("  genes              %d" % ctx["n_genes"])
    source = ctx["source_of"]
    add("    COG              %d" % sum(1 for g in ctx["genes"]
                                         if source.get(g) == "COG"))
    add("    custom HMM       %d" % sum(1 for g in ctx["genes"]
                                         if source.get(g) == "custom HMM"))
    if any(g not in source for g in ctx["genes"]):
        add("    not in run cmd   %d" % sum(1 for g in ctx["genes"]
                                            if g not in source))
    add("  groups             %d" % len(ctx["modules"]))
    for mi, (_, members, _r) in enumerate(ctx["modules"]):
        add("    %-16s %s" % (ctx["module_names"][mi] + ":",
                               ", ".join(members)))
    add("  gene pairs tested  %d" % ctx["n_tests"])
    add("  significant pairs  %d (Bonferroni, alpha = %s)"
        % (len(significant), ctx["alpha"]))
    add("")
    add("Taxon counts")
    for rank in RANKS:
        add("  %-8s %d" % (rank, ctx["n_taxa_total"][rank]))
    if ctx.get("unclustered_ranks"):
        add("")
        for rank, n in ctx["unclustered_ranks"]:
            add("  %s not clustered: only %d taxa, too few to cluster"
                % (rank, n))
    add("")
    if ctx.get("unassigned"):
        add("  %d organism/rank assignments have no taxon at that rank (the"
            % ctx["unassigned"])
        add("  taxon is not defined in the NCBI taxonomy used); those")
        add("  organisms are excluded from the matrices of that rank.")
        add("")
    add("Gene breadth (top 15 by number of phyla)")
    add("  %-14s %-14s %10s %8s %8s" % ("gene", "group", "organisms",
                                         "phyla", "orders"))
    for _, row in breadth.head(15).iterrows():
        add("  %-14s %-14s %10d %8d %8d" % (row["gene"], row["group"],
                                            row["n_organisms"], row["n_phylum"],
                                            row["n_order"]))
    add("")
    add("Top %d co-occurring pairs by phi (genome level; >= %d shared "
        "genomes)" % (TOP_PAIRS, MIN_PAIR_FIG_SUPPORT))
    add("  %-24s %8s %8s %10s %12s"
        % ("pair", "n_both", "phi", "fold", "p_bonf"))
    report_pairs = cooc[cooc["n_both"] >= MIN_PAIR_FIG_SUPPORT]
    for _, row in (report_pairs.sort_values("phi", ascending=False)
                   .head(TOP_PAIRS).iterrows()):
        add("  %-24s %8d %8.3f %10.2f %12.2e"
            % ("%s-%s" % (row["gene_a"], row["gene_b"]), row["n_both"],
               row["phi"], row["fold_enrichment"], row["p_bonferroni"]))
    add("")
    add("Mutually exclusive pairs (never in the same genome)")
    excl = ctx["exclusive"]
    if excl.empty:
        add("  none")
    else:
        add("  a zero overlap is informative only when the expected number")
        add("  of co-carriers is well above zero")
        add("  %-24s %10s %10s %10s %12s"
            % ("pair", "genomes_a", "genomes_b", "expected", "p_fisher"))
        for _, row in excl.iterrows():
            add("  %-24s %10d %10d %10.1f %12.2e"
                % ("%s-%s" % (row["gene_a"], row["gene_b"]),
                   row["n_organisms_a"], row["n_organisms_b"],
                   row["n_expected"], row["p_fisher"]))
    add("")
    add("Group coherence")
    add("  within-group pairs   : %d, significant %d (%.1f%%)"
        % (int(cooc["same_group"].sum()),
           int(cooc[cooc["same_group"]]["significant"].sum()),
           100.0 * cooc[cooc["same_group"]]["significant"].mean()))
    add("  between-group pairs  : %d, significant %d (%.1f%%)"
        % (int((~cooc["same_group"]).sum()),
           int(cooc[~cooc["same_group"]]["significant"].sum()),
           100.0 * cooc[~cooc["same_group"]]["significant"].mean()))
    add("  Fisher exact: odds ratio %.2f, p = %.3e" % (odds, pval))
    add("")
    if not tree_df.empty:
        n_restricted = int(tree_df["restricted"].sum())
        add("Phylogenetic signal")
        add("  %d of %d genes are significantly enriched in some clade of the tree"
            % (int(tree_df["significant"].sum()), len(tree_df)))
        add("  %d of them concentrate the gene at least twice above the "
            "background rate (phylogenetically restricted)" % n_restricted)
        add("")
        add("  %-14s %8s %8s %8s %10s %10s"
            % ("gene", "clade", "hits", "enrich", "p_bonf", "wide_clade"))
        for _, row in tree_df.head(10).iterrows():
            add("  %-14s %8d %8d %8.2f %10.2e %10d"
                % (row["gene"], row["best_clade_size"],
                   row["best_clade_n_with_gene"], row["enrichment"],
                   row["p_bonferroni"], row["widest_clade_size"]))
        add("")
    pw = ctx.get("group_cooc")
    defs = ctx.get("group_definitions")
    if defs is not None and not defs.empty:
        add("Group prevalence by domain (%)")
        dom = ctx.get("group_domain")
        if dom is not None and not dom.empty:
            add("  %-28s %8s %8s" % ("group", "Archaea", "Bacteria"))
            by = {r["taxon"]: r for _, r in dom.iterrows()}
            for _, d in defs.iterrows():
                name = d["group"]
                add("  %-28s %8.1f %8.1f"
                    % (name, by.get("Archaea", {}).get(name, float("nan")),
                       by.get("Bacteria", {}).get(name, float("nan"))))
        add("")
        if pw is not None and not pw.empty:
            add("Group co-occurrence, global and within phyla")
            add("  %-58s %7s %7s %5s %5s"
                % ("pair", "fold_g", "fold_w", "sig", "n_ph"))
            for _, row in pw.head(20).iterrows():
                add("  %-58s %7.2f %7.2f %5d %5d"
                    % ("%s x %s" % (row["group_a"], row["group_b"]),
                       row["fold_global"], row["fold_within_phylum"],
                       row["n_phyla_enriched"], row["n_phyla_tested"]))
            add("  fold_g = over all genomes; fold_w = median of the per-phylum")
            add("  folds; sig = phyla with p < alpha and fold > 2; n_ph = phyla")
            add("  where the within-phylum test could be run")
            add("")
    module_defs = ctx.get("module_defs")
    if module_defs is not None and not module_defs.empty:
        add("Module scores")
        add("  definitions: %s" % (ctx.get("module_path") or MODULE_FILE))
        if ctx.get("module_score_labels"):
            add("  scores: %s" % ", ".join(ctx["module_score_labels"]))
        add("  modules are independent of --color_by_group and may overlap")
        add("  %-28s %-42s %6s %6s %8s"
            % ("module", "steps", "min", "avail", "scores"))
        for _, row in module_defs.iterrows():
            add("  %-28s %-42s %6d %6d %8s"
                % (row["module"], row["steps"], int(row["min_steps"]),
                   int(row["n_steps_available"]), row["scores"]))
        add("  modules with an empty scores column are reported but not scored")
        add("")
        summary = ctx.get("module_summary")
        if summary is not None and not summary.empty:
            add("  Status by domain (%)")
            add("  %-20s %-12s %8s %8s %8s %8s %8s"
                % ("score", "domain", "complete", "partial", "absent",
                   "not_eval", "mean"))
            domain = summary[summary["rank"] == "domain"]
            for _, row in domain.iterrows():
                add("  %-20s %-12s %8.1f %8.1f %8.1f %8.1f %8.3f"
                    % (row["score"], row["taxon"], row["pct_complete"],
                       row["pct_partial"], row["pct_absent"],
                       row["pct_not_evaluable"], row["mean_score"]))
            add("")
        relationship = ctx.get("module_relationship")
        if relationship is not None and not relationship.empty:
            first, second = ctx["module_score_labels"][:2]
            add("  Relationship between %s and %s (domain)" % (first, second))
            add("  %-12s %-14s %-14s %8s %8s"
                % ("domain", "%s_status" % first, "%s_status" % second,
                   "n", "%"))
            rel = relationship[relationship["rank"] == "domain"]
            for _, row in rel.iterrows():
                add("  %-12s %-14s %-14s %8d %8.1f"
                    % (row["taxon"], row["%s_status" % first],
                       row["%s_status" % second], row["n_organisms"],
                       row["pct"]))
            add("")
        add("  Note: module presence is potential, not proof of function;")
        add("  use experimental evidence to distinguish presence from activity.")
        add("")
    linkage = ctx.get("linkage")
    if linkage is not None and not linkage.empty:
        add("Genomic linkage with %s (<= %d coding sequences)"
            % (ctx["linkage_focus"], ctx["linkage_max_cds"]))
        add("  background (median over all genes) %.2f%%"
            % float(linkage["background"].iloc[0]))
        add("  %-14s %10s %10s" % ("gene", "%linked", "x_background"))
        for _, row in linkage.head(12).iterrows():
            add("  %-14s %9.1f%% %10.1f"
                % (row["gene"], row["pct_linked"], row["fold_over_background"]))
        add("")
    elif ctx.get("linkage_reason"):
        add("Genomic linkage skipped: %s" % ctx["linkage_reason"])
        add("")
    operon_summary = ctx.get("operon_summary")
    if operon_summary is not None and not operon_summary.empty:
        add("Operon structure around the GOI %s (same strand, gap <= %d bp)"
            % (ctx.get("operon_goi") or ctx.get("linkage_focus"),
               ctx["operon_max_gap"]))
        add("  synteny.log       %s" % ctx["operon_synteny_path"])
        add("  organisms         %d" % len(operon_summary))
        add("  GOI not found     %d" % int(ctx.get("operon_missing_goi") or 0))
        add("  retained genes    median %.2f, mean %.2f"
            % (float(operon_summary["n_total"].median()),
               float(operon_summary["n_total"].mean())))
        by_rank = ctx.get("operon_by_rank")
        if by_rank is not None and not by_rank.empty:
            for rank in ctx["operon_ranks"]:
                sub = by_rank[by_rank["rank"] == rank]
                if sub.empty:
                    continue
                add("")
                add("  %s" % rank.capitalize())
                add("  %-24s %8s %10s %10s %8s"
                    % ("taxon", "n_org", "median", "mean", "% empty"))
                for _, row in sub.head(12).iterrows():
                    add("  %-24s %8d %10.2f %10.2f %7.1f%%"
                        % (row["taxon"], row["n_organisms"],
                           row["median_n_total"], row["mean_n_total"],
                           row["pct_no_retained"]))
        top = operon_summary.sort_values("n_total", ascending=False).head(8)
        add("")
        add("  Top organisms by retained genes")
        add("  %-24s %8s %8s %8s" % ("organism", "left", "right", "total"))
        for _, row in top.iterrows():
            add("  %-24s %8d %8d %8d"
                % (str(row["organism"])[:24], row["n_left"], row["n_right"],
                   row["n_total"]))
        add("")
    elif ctx.get("operon_reason"):
        add("Operon analysis skipped: %s" % ctx["operon_reason"])
        add("")
    spec = ctx.get("specificity")
    if spec is not None and not spec.empty:
        broad = spec[spec["profile_class"] != "marker"]
        add("Superfamily / broad profiles (presence cannot be read as one enzyme)")
        if broad.empty:
            add("  none")
        else:
            for _, row in broad.iterrows():
                add("  %-14s %6.1f copies, %5.1f%% single copy  (%s)"
                    % (row["gene"], row["median_copies"], row["pct_single_copy"],
                       row["profile_class"]))
        add("")
    add("-" * 78)
    add("Note: co-occurrence is inferred from presence/absence patterns across")
    add("genomes. On its own it does not demonstrate physical linkage.")
    add("-" * 78)
    return "\n".join(lines) + "\n"


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(
        prog="report.py",
        description=(
            "Analyse the phylogenetic and taxonomic distribution of a gene "
            "set, how much the genes co-occur in the same organisms, and "
            "their operon structure around the synteny reference. The input "
            "is the binary profiling dataset exported for iTOL and the "
            "synteny.log written next to it."),
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    ap.add_argument("--modules", metavar="FILE", default=None,
                    help="optional tab-separated module definition file "
                         "(default: syntenitol_modules.tsv in the results "
                         "directory, when present)")
    ap.add_argument("--max-gap", type=int, default=OPERON_MAX_GAP_DEFAULT,
                    help="maximum intergenic gap (bp) between two same-strand "
                         "genes of an operon; 0 disables the gap limit")
    ap.add_argument("--ranks", dest="operon_ranks", metavar="RANKS",
                    default=OPERON_RANKS_DEFAULT,
                    help="comma-separated taxonomic ranks for the operon "
                         "figures")
    ap.add_argument("--color-by", dest="operon_color_by", metavar="RANK",
                    default=OPERON_COLOR_BY_DEFAULT,
                    help="taxonomic rank used to fill the operon figures, or "
                         "'none'")
    ap.add_argument("--operon-min-org", type=int,
                    default=OPERON_MIN_ORG_DEFAULT,
                    help="minimum number of organisms for an operon group to "
                         "be plotted")
    ap.add_argument("results_dir", nargs="?", default=".",
                    help="SynteniTOL results directory (default: the current "
                         "directory). The report is written there too.")
    args = ap.parse_args()

    operon_ranks = unique([r.strip().lower()
                           for r in args.operon_ranks.split(",")
                           if r.strip()])
    if not operon_ranks:
        operon_ranks = OPERON_RANKS_DEFAULT.split(",")
    bad_ranks = [r for r in operon_ranks if r not in RANKS]
    if bad_ranks:
        die("--ranks must be a comma-separated subset of %s; unknown: %s"
            % (", ".join(RANKS), ", ".join(bad_ranks)))
    color_by = args.operon_color_by.strip().lower()
    if color_by not in list(RANKS) + ["none"]:
        die("--color-by must be one of %s or 'none'"
            % ", ".join(RANKS))
    if args.max_gap < 0:
        die("--max-gap must be >= 0")
    if args.operon_min_org < 0:
        die("--operon-min-org must be >= 0")
    args.operon_ranks = operon_ranks
    args.operon_color_by = color_by

    workdir = os.path.abspath(args.results_dir)
    if not os.path.isdir(workdir):
        die("results directory not found: %s" % workdir)
    outdir = workdir
    figdir = os.path.join(outdir, "figures")
    tsvdir = os.path.join(outdir, "tsv")
    os.makedirs(figdir, exist_ok=True)
    os.makedirs(tsvdir, exist_ok=True)
    prefix = OUTPUT_PREFIX
    move_legacy_tsvs(outdir, tsvdir, prefix)

    def out(name):
        # The two report files are named syntenitol_report.html/.txt; every
        # other output keeps the <prefix>_<name> convention.
        if name in ("report.html", "report.txt"):
            return os.path.join(outdir, "%s%s" % (
                prefix, os.path.splitext(name)[1]))
        return os.path.join(outdir, "%s_%s" % (prefix, name))

    def out_tsv(name):
        return os.path.join(tsvdir, "%s_%s" % (prefix, name))

    search_dirs = [workdir]

    profiling_path = find_input(PROFILING_FILE, search_dirs, "iTOL profiling file")
    run_command_path = find_input(RUN_COMMAND_FILE, search_dirs,
                                  "pipeline command line")
    tree_path = find_tree(workdir)
    if args.modules:
        modules_path = os.path.abspath(args.modules)
        if not os.path.isfile(modules_path):
            die("module definition file not found: %s" % modules_path)
    else:
        modules_path = find_optional(MODULE_FILE, search_dirs)

    # Taxonomy: prefer the map written by itol_fasta_taxid_colors.py; if it is
    # absent, build the same table from the two files every run produces.
    map_file = os.path.join(workdir, TAXID_MAP_FILE)
    if os.path.isfile(map_file):
        taxid_map_path = map_file
        taxid_map = read_taxid_map(taxid_map_path)
        taxid_map = fill_kingdom_from_taxonomy(taxid_map, workdir)
    else:
        taxid_map = build_taxid_map(workdir)
        if taxid_map is None:
            die("no taxonomy source found in %s: expected %s, or %s + %s"
                % (workdir, TAXID_MAP_FILE, DF_COMPLETE_FILE, TAXONOMY_FILE))
        taxid_map_path = out_tsv("taxid_map.tsv")
        taxid_map.to_csv(taxid_map_path, sep="\t", index=False)
        info("[taxonomy] wrote %s" % taxid_map_path)

    info("[inputs]")
    info("  results      : %s" % workdir)
    info("  profiling    : %s" % profiling_path)
    info("  taxonomy     : %s" % taxid_map_path)
    info("  run_command  : %s" % run_command_path)
    info("  tree         : %s" % tree_path)
    if modules_path:
        info("  modules      : %s" % modules_path)

    # -- pipeline command line -------------------------------------------
    run_cmd = read_run_command(run_command_path)
    gene_order = [g.strip() for g in run_cmd.get("gene_order", "").split(",")
                  if g.strip()]
    raw_groups = parse_groups(run_cmd.get("color_by_group", ""))
    if not raw_groups:
        warn("%s has no --color_by_group: all genes are reported in a single "
             "'All profiles' group" % run_command_path)

    # -- profiling --------------------------------------------------------
    file_genes, keys, matrix = read_profiling(profiling_path)
    # The profiling file lists every profile that was searched (--cogs plus
    # --custom_hmm_profiles, without duplicates).  --gene_order only fixes the
    # order: profiles missing from it are appended, never dropped, so the
    # report always covers the complete analysis.
    seen = set()
    keep = []
    for i, gene in enumerate(file_genes):
        if gene not in seen:
            seen.add(gene)
            keep.append(i)
    if len(keep) != len(file_genes):
        warn("%s repeats some FIELD_LABELS; keeping the first of each"
             % profiling_path)
        file_genes = [file_genes[i] for i in keep]
        matrix = matrix[:, keep]

    available = set(file_genes)
    ordered = [gene for gene in gene_order if gene in available]
    unknown = [gene for gene in gene_order if gene not in available]
    if unknown:
        warn("--gene_order lists genes absent from the profiling file: %s"
             % ", ".join(unknown))
    genes = ordered + [gene for gene in file_genes if gene not in set(ordered)]
    if not genes:
        die("%s contains no profiles" % profiling_path)
    matrix = matrix[:, [file_genes.index(gene) for gene in genes]]
    n_org, n_genes = matrix.shape
    present = matrix.astype(bool)
    info("[profiling] %d organisms x %d genes" % (n_org, n_genes))

    # Which profiles were requested with --cogs / --custom_hmm_profiles, and
    # whether the profiling file matches that list.
    source_of, cogs_used, customs_used = profile_sources(run_cmd)
    requested = unique(cogs_used + customs_used)
    not_profiled = [gene for gene in requested if gene not in available]
    unexpected = [gene for gene in genes if gene not in set(requested)]
    if not_profiled:
        warn("profiles requested in %s but absent from %s: %s"
             % (RUN_COMMAND_FILE, PROFILING_FILE, ", ".join(not_profiled)))
    if unexpected:
        warn("profiles present in %s but not requested in %s: %s"
             % (PROFILING_FILE, RUN_COMMAND_FILE, ", ".join(unexpected)))
    info("[profiles] %d analysed (%d COG, %d custom HMM, %d other)"
         % (len(genes),
            sum(1 for g in genes if source_of.get(g) == "COG"),
            sum(1 for g in genes if source_of.get(g) == "custom HMM"),
            sum(1 for g in genes if g not in source_of)))

    # Keep only genes that are actually in the analysis, and drop any group
    # that is missing one of the members named on the command line: a group
    # that lost a gene would silently measure a different set, so it is
    # reported as skipped instead (its genes become Unassigned).  A group
    # without genes at all is dropped the same way.  Without --color_by_group
    # the whole set is a single "All profiles" group.
    modules = []          # (name, members_in_analysis, requested_members)
    skipped_groups = []
    for name, members in raw_groups:
        missing = [gene for gene in members if gene not in available]
        if missing:
            skipped_groups.append(
                {"group": name if name else "Group %d" % (len(modules) + 1),
                 "missing": ",".join(missing)})
            continue
        kept = unique(members)
        if kept:
            modules.append((name, kept, list(members)))
    if not modules:
        if raw_groups:
            # every named group was skipped: fall back to one group so that
            # section 4 is not empty, but say so
            modules = [(None, list(genes), list(genes))]
        else:
            modules = [("All profiles", list(genes), list(genes))]
    skipped_groups = pd.DataFrame(skipped_groups,
                                  columns=["group", "missing"])
    gene_module = {}
    for gi, (_, members, _) in enumerate(modules):
        for gene in members:
            gene_module.setdefault(gene, gi)
    for gene in genes:
        gene_module.setdefault(gene, len(modules))
    module_names = []
    for gi, (name, _, _) in enumerate(modules):
        module_names.append(name if name else "Group %d" % (gi + 1))
    if any(gene_module[g] == len(modules) for g in genes):
        module_names.append("Unassigned")
    module_colors = load_palette(len(module_names))
    gene_color = {g: module_colors[gene_module[g]] for g in genes}

    # -- taxonomy ---------------------------------------------------------
    taxid_of_key = {key: key.split("|")[0] for key in keys}

    tax_by_taxid = {}
    for taxid, group in taxid_map.groupby("taxid"):
        rec = {}
        for rank in RANKS:
            values = [v for v in group[rank].tolist()
                      if v and v != NOT_FOUND]
            rec[rank] = Counter(values).most_common(1)[0][0] if values else NOT_FOUND
        tax_by_taxid[taxid] = rec

    needed = sorted({taxid_of_key[key] for key in keys
                     if taxid_of_key[key] not in tax_by_taxid
                     and taxid_of_key[key] != "NA"})
    if needed:
        info("[taxonomy] %d taxid(s) missing from the map: %s"
             % (len(needed), ", ".join(needed)))
    # Read the cache from tsv/ and, for results written by older versions,
    # also from the results directory itself.
    cache = load_taxonomy_cache(os.path.join(outdir,
                                              "%s_taxonomy_cache.tsv" % prefix))
    cache.update(load_taxonomy_cache(out_tsv("taxonomy_cache.tsv")))
    cache.update(load_taxonomy_cache(
        os.path.join(os.path.dirname(taxid_map_path),
                     "itol_fasta_taxonomy_cache.tsv")))
    cache = resolve_missing_taxids(needed, cache, find_taxdump(),
                                    out_tsv("taxonomy_cache.tsv"))

    # -- taxon assignment -------------------------------------------------
    taxon_of = {}
    unassigned = 0
    for rank in RANKS:
        values = []
        for key in keys:
            tid = taxid_of_key[key]
            rec = tax_by_taxid.get(tid) or cache.get(tid)
            value = rec.get(rank, NOT_FOUND) if rec else NOT_FOUND
            if not value or value == NOT_FOUND:
                value = "unassigned"
                unassigned += 1
            values.append(value)
        taxon_of[rank] = np.array(values, dtype=object)
    n_taxa_total = {rank: len(set(taxon_of[rank]) - {"unassigned"})
                    for rank in RANKS}
    info("[taxonomy] %d organism/rank assignments have no taxon at that rank"
         % unassigned)

    # -- module analysis (optional) ----------------------------------------
    module_defs_raw = []
    module_df = pd.DataFrame(index=range(n_org))
    module_fraction = pd.DataFrame(index=range(n_org))
    module_defs = pd.DataFrame()
    module_scores_df = pd.DataFrame(index=range(n_org))
    module_score_labels = []
    module_score_groups = {}
    module_summary_df = pd.DataFrame()
    module_relationship_df = pd.DataFrame()
    module_org = pd.DataFrame()
    if modules_path:
        info("[modules] %s" % modules_path)
        module_defs_raw = read_module_definitions(modules_path)
        if module_defs_raw:
            module_df, module_fraction, module_defs = module_presence(
                present, genes, module_defs_raw)
            module_scores_df, module_score_labels, module_score_groups = \
                module_scores(module_df, module_fraction, module_defs_raw)
            module_summary_df = module_summary(
                module_df, module_fraction, module_scores_df, taxon_of,
                module_score_labels)
            module_relationship_df = module_relationship(
                module_scores_df, taxon_of, module_score_labels)
            module_org = module_organism_table(
                keys, taxon_of, module_df, module_fraction, module_scores_df,
                module_defs_raw)
            info("[modules] %d modules, %d scores, %d organisms scored"
                 % (len(module_defs), len(module_score_labels), n_org))
            missing = sorted({gene for row in module_defs["missing_steps"]
                              for gene in re.split(r"[;,]", str(row))
                              if gene and gene != "nan"})
            if missing:
                warn("[modules] profiles absent from %s: %s"
                     % (PROFILING_FILE, ", ".join(missing)))
        else:
            warn("[modules] %s contains no usable module; scoring skipped"
                 % modules_path)
    else:
        info("[modules] no %s found: module scoring skipped" % MODULE_FILE)

    # -- protein-level table (optional) ------------------------------------
    dataframe_path = find_optional(DATAFRAME_FILE, search_dirs)
    protein_table = None
    specificity = pd.DataFrame()
    if dataframe_path:
        info("[proteins] %s" % dataframe_path)
        protein_table = read_protein_table(dataframe_path)
        specificity = profile_specificity(protein_table, genes,
                                          BROAD_PROFILE_MIN_COPIES)
        if not specificity.empty:
            info("[proteins] %d genes with copy-number data; %d superfamily "
                 "profiles" % (len(specificity),
                               int((specificity["profile_class"] ==
                                    "superfamily").sum())))
    else:
        info("[proteins] %s not found: copy-number and genomic-linkage "
             "analyses are skipped" % DATAFRAME_FILE)

    # -- gene breadth -----------------------------------------------------
    # Without dataframe.tsv there is no copy-number evidence, so no profile is
    # flagged as broad: the fallback is empty.
    broad_fallback = set()
    if not specificity.empty:
        broad_fallback = set(specificity.loc[~specificity["informative"], "gene"])
    breadth_rows = []
    for gi, gene in enumerate(genes):
        rec = {"gene": gene, "group": module_names[gene_module[gene]],
               "informative": gene not in broad_fallback,
               "n_organisms": int(present[:, gi].sum())}
        for rank in RANKS:
            values = taxon_of[rank][present[:, gi]]
            rec["n_%s" % rank] = len(set(values) - {"unassigned"})
            rec["pct_%s" % rank] = (100.0 * rec["n_%s" % rank] /
                                    max(1, n_taxa_total[rank]))
        breadth_rows.append(rec)
    breadth = pd.DataFrame(breadth_rows)
    breadth["universal"] = breadth["n_phylum"] >= n_taxa_total["phylum"]
    # Copy number per genome of every profile, from the protein-level table.
    # Kept in the same table as the breadth so that the hit quality of each
    # row can be checked next to the profile specificity figure.
    if not specificity.empty:
        breadth = breadth.merge(
            specificity[["gene", "n_assemblies", "pct_single_copy",
                         "median_copies", "max_copies", "profile_class"]],
            on="gene", how="left")
    breadth = breadth.sort_values("n_phylum", ascending=False).reset_index(drop=True)

    # -- genome-level co-occurrence ---------------------------------------
    n_present = present.sum(axis=0).astype(int)
    cooc_rows = []
    for i in range(n_genes):
        for j in range(i + 1, n_genes):
            a, b = int(n_present[i]), int(n_present[j])
            both = int((present[:, i] & present[:, j]).sum())
            n10, n01 = a - both, b - both
            n00 = n_org - a - b + both
            p = fisher_exact([[both, n10], [n01, n00]])[1]
            expected = a * b / float(n_org)
            union = a + b - both
            cooc_rows.append({
                "gene_a": genes[i], "gene_b": genes[j],
                "same_group": gene_module[genes[i]] == gene_module[genes[j]],
                "n_organisms_a": a, "n_organisms_b": b,
                "n_both": both, "n_only_a": n10, "n_only_b": n01,
                "n_neither": n00,
                "n_expected": expected,
                "fold_enrichment": both / expected if expected > 0 else float("nan"),
                "jaccard": both / float(union) if union else 0.0,
                "phi": phi_coefficient(both, n10, n01, n00),
                # p values below the double precision floor are reported as
                # 1e-300 instead of 0, so that the ranking is preserved
                "p_fisher": max(p, 1e-300),
                # mutual exclusion: both genes are common but never in the
                # same genome
                "exclusive": bool(both == 0 and a >= MIN_EXCLUSIVE_PRESENCE
                                  and b >= MIN_EXCLUSIVE_PRESENCE),
            })
    cooc = pd.DataFrame(cooc_rows)
    n_tests = len(cooc)
    cooc["p_bonferroni"] = (cooc["p_fisher"] * n_tests).clip(upper=1.0)
    cooc["significant"] = cooc["p_bonferroni"] <= ALPHA
    cooc = cooc.sort_values(["p_bonferroni", "fold_enrichment"],
                            ascending=[True, False]).reset_index(drop=True)
    cooc["group_a"] = cooc["gene_a"].map(lambda g: module_names[gene_module[g]])
    cooc["group_b"] = cooc["gene_b"].map(lambda g: module_names[gene_module[g]])
    # a pair is only as informative as its two profiles: when either gene is a
    # superfamily profile, the pair measures the family, not one enzyme
    cooc["pair_informative"] = (~cooc["gene_a"].isin(broad_fallback) &
                                ~cooc["gene_b"].isin(broad_fallback))
    exclusive = cooc[cooc["exclusive"]].copy()
    if not exclusive.empty:
        exclusive = exclusive.sort_values("p_fisher").reset_index(drop=True)

    # -- taxon-level matrices ---------------------------------------------
    presence_matrices = {}
    tax_cooc_rows = []
    for rank in RANKS:
        values = taxon_of[rank]
        taxa = sorted(set(values) - {"unassigned"})
        lookup = {t: i for i, t in enumerate(taxa)}
        n_taxa = len(taxa)
        counts = np.zeros((n_genes, n_taxa))     # genes x taxa, organism counts
        binary = np.zeros((n_taxa, n_genes), dtype=bool)  # taxa x genes
        for oi, value in enumerate(values):
            if value == "unassigned":
                continue
            ti = lookup[value]
            counts[present[oi], ti] += 1
            binary[ti] |= present[oi]
        sizes = Counter(values)
        prevalence = np.zeros_like(counts)
        for ti, taxon in enumerate(taxa):
            n = sizes.get(taxon, 0)
            if n:
                prevalence[:, ti] = counts[:, ti] / float(n)
        presence_matrices[rank] = {
            "taxa": taxa, "counts": counts, "prevalence": prevalence,
            "sizes": {t: sizes.get(t, 0) for t in taxa},
        }

        taxon_counts = binary.sum(axis=0).astype(int)
        for i in range(n_genes):
            for j in range(i + 1, n_genes):
                both = int((binary[:, i] & binary[:, j]).sum())
                a, b = int(taxon_counts[i]), int(taxon_counts[j])
                union = a + b - both
                tax_cooc_rows.append({
                    "rank": rank, "gene_a": genes[i], "gene_b": genes[j],
                    "n_taxa": n_taxa, "n_taxa_a": a, "n_taxa_b": b,
                    "n_taxa_both": both,
                    "jaccard": both / float(union) if union else 0.0,
                    "phi": phi_coefficient(both, a - both, b - both,
                                           n_taxa - a - b + both),
                    "gene_a_universal": a == n_taxa,
                    "gene_b_universal": b == n_taxa,
                })
    tax_cooc = pd.DataFrame(tax_cooc_rows)
    tax_cooc["phi_degenerate"] = (tax_cooc["gene_a_universal"] |
                                  tax_cooc["gene_b_universal"])
    tax_cooc.loc[tax_cooc["phi_degenerate"], "phi"] = np.nan

    # -- taxon clustering (Bray-Curtis + average linkage) ------------------
    clusters = {}
    unclustered_ranks = []
    for rank in RANKS:
        pm = presence_matrices[rank]
        taxa = pm["taxa"]
        if len(taxa) < 3:
            unclustered_ranks.append((rank, len(taxa)))
            continue
        condensed = pdist(pm["prevalence"].T.astype(float), metric="braycurtis")
        condensed = np.nan_to_num(condensed, nan=1.0, posinf=1.0)
        z = linkage(condensed, method="average")
        clusters[rank] = {"linkage": z, "taxa": taxa,
                          "order": [taxa[i] for i in leaves_list(z)]}
    info("[clusters] %s" % ", ".join("%s: %d taxa" % (r, len(c["taxa"]))
                                     for r, c in clusters.items()))
    for rank, n in unclustered_ranks:
        info("[clusters] %s skipped: only %d taxa, too few to cluster"
             % (rank, n))

    # -- group-level co-occurrence -----------------------------------------
    # The groups are exactly the --color_by_group groups, with their names.
    # The ones that lost a member were removed above.
    for _, row in skipped_groups.iterrows():
        warn("[group] %s skipped: missing from %s: %s"
             % (row["group"], PROFILING_FILE, row["missing"]))
    group_defs = [(module_names[gi], requested)
                  for gi, (_, _members, requested) in enumerate(modules)]
    groups, group_definitions, _ = group_presence(
        present, genes, group_defs, GROUP_MIN_FRACTION)
    group_order = list(groups.columns)
    group_domain = pd.DataFrame()
    group_phylum = pd.DataFrame()
    group_cooc = pd.DataFrame()
    if not groups.empty:
        group_domain = group_by_taxon(groups, taxon_of, "domain")
        group_phylum = group_by_taxon(groups, taxon_of, "phylum")
        group_cooc = group_cooccurrence(groups, taxon_of,
                                        GROUP_PHYLUM_MIN, ALPHA)
        info("[group] %d groups, %d pairs tested"
             % (len(group_order), len(group_cooc)))
    else:
        warn("[group] no group has all of its genes in the profiling file")

    # -- genomic linkage ---------------------------------------------------
    # The focus is the synteny reference: --query_profile when present,
    # otherwise the first gene in --cogs.  This is the same rule that main.nf
    # uses for the conserved-synteny plot.
    focus = synteny_reference(run_cmd)
    linkage_reason = None
    if not focus:
        focus = modules[0][1][0]
        linkage_reason = ("no --query_profile or --cogs in run_command.txt; "
                          "using the first gene of the first group")
        warn("[linkage] %s" % linkage_reason)
    if (protein_table is not None
            and focus not in set(protein_table["gene"])):
        linkage_reason = ("synteny reference %s is not in the protein-level "
                          "table" % focus)
        warn("[linkage] %s; genomic linkage skipped" % linkage_reason)
    linkage_table = genomic_linkage(protein_table, genes, focus,
                                   LINKAGE_MAX_CDS)
    if not linkage_table.empty:
        info("[linkage] %d genes measured against %s"
             % (len(linkage_table), focus))

    # -- operon-aware intergenic distances ---------------------------------
    # synteny.log is always read from the results directory.  The GOI is the
    # synteny reference of the run: --query_profile when present in
    # run_command.txt, otherwise the first gene in --cogs.
    operon = compute_operon_analysis(workdir, run_cmd, genes, keys, taxon_of,
                                     args.max_gap, args.operon_ranks)
    operon_summary = operon["summary"]
    operon_long = operon["long"]
    operon_wide = operon["wide"]
    operon_by_rank = operon["by_rank"]
    operon_reason = operon["reason"]
    if operon_reason:
        warn("[operon] %s; section skipped" % operon_reason)

    # -- phylogenetic signal ----------------------------------------------
    tree_res = tree_signal(tree_path, keys, present, genes, taxon_of,
                            MIN_CLADE_SIZE, ALPHA)
    tree_df = tree_res["table"]
    if not tree_df.empty:
        # the most phylogenetically restricted genes first
        tree_df = tree_df.sort_values(
            ["restricted", "significant", "enrichment", "p_bonferroni"],
            ascending=[False, False, False, True]).reset_index(drop=True)
        info("[tree] %d leaves, %d tested nodes, %d/%d genes significant, "
             "%d restricted"
             % (tree_res["n_leaves"], tree_res["n_tests"],
                int(tree_df["significant"].sum()), len(tree_df),
                int(tree_df["restricted"].sum())))

    # -- group coherence ---------------------------------------------------
    intra = cooc[cooc["same_group"]]
    inter = cooc[~cooc["same_group"]]
    group_rows = []
    for gi, (_, members, _r) in enumerate(modules):
        sub = cooc[(cooc["gene_a"].isin(members)) & (cooc["gene_b"].isin(members))]
        group_rows.append({
            "group": module_names[gi],
            "n_genes": len(members),
            "genes": ",".join(members),
            "n_pairs": len(sub),
            "n_significant": int(sub["significant"].sum()),
            "pct_significant": (100.0 * sub["significant"].sum() / len(sub)
                                if len(sub) else 0.0),
            "mean_fold": sub["fold_enrichment"].mean() if len(sub) else float("nan"),
            "median_fold": sub["fold_enrichment"].median() if len(sub) else float("nan"),
            "max_fold": sub["fold_enrichment"].max() if len(sub) else float("nan"),
        })
    group_coherence = pd.DataFrame(group_rows)
    coherence_test = fisher_exact([
        [int(intra["significant"].sum()),
         len(intra) - int(intra["significant"].sum())],
        [int(inter["significant"].sum()),
         len(inter) - int(inter["significant"].sum())],
    ])

    # -- group completeness per taxon --------------------------------------
    complete_rows = []
    for rank in RANKS:
        values = taxon_of[rank]
        for taxon in sorted(set(values) - {"unassigned"}):
            mask = values == taxon
            n = int(mask.sum())
            if n == 0:
                continue
            for gi, (_, members, _r) in enumerate(modules):
                member_idx = [genes.index(m) for m in members if m in genes]
                if not member_idx:
                    continue
                block = present[:, member_idx]
                all_present = mask & block.all(axis=1)
                any_present = mask & block.any(axis=1)
                complete_rows.append({
                    "rank": rank, "group": module_names[gi],
                    "n_genes": len(member_idx), "taxon": taxon,
                    "n_organisms": n,
                    "n_all_present": int(all_present.sum()),
                    "n_any_present": int(any_present.sum()),
                    "pct_all_present": 100.0 * all_present.sum() / n,
                    "pct_any_present": 100.0 * any_present.sum() / n,
                })
    completeness = pd.DataFrame(complete_rows)

    # ------------------------------------------------------------------
    # Figures
    # ------------------------------------------------------------------
    # Kingdom of every phylum, used to colour the dendrogram labels.  A
    # phylum gathering genomes from two kingdoms is a taxonomy or mapping
    # warning sign, so it is reported instead of being painted arbitrarily.
    kingdom_by_phylum = taxon_kingdom_map("phylum", taxon_of)
    mixed = sorted(t for t, rec in kingdom_by_phylum.items()
                   if rec["mixed"] and rec["n_genomes"] >= MIN_TAXON_SIZE)
    if mixed:
        warn("[clusters] phyla with genomes from more than one kingdom: %s"
             % "; ".join("%s [%s]" % (t, ", ".join(
                 "%s n=%d" % (k, n) for k, n in
                 sorted(kingdom_by_phylum[t]["counts"].items())))
                 for t in mixed))
    info("[figures] rendering")
    figures = [
        ("fig01_gene_breadth.png", "Gene breadth across phyla and organisms",
         fig_breadth(breadth, genes, module_colors, module_names, gene_module,
                     figdir)),
        ("fig02_phylum_prevalence.png",
         "Gene prevalence per phylum (ordered by the Bray-Curtis tree; the left "
         "strip marks the group of each row)",
         fig_heatmap(presence_matrices, "phylum", clusters, genes, module_names,
                     gene_module, gene_color, figdir)),
        ("fig03_phylum_dendrogram.png",
         "Bray-Curtis clustering of the phyla (colour = kingdom)",
         fig_dendrogram(clusters, "phylum", presence_matrices, figdir,
                        kingdom_by_phylum)),
        ("fig05_cooccurrence_scatter.png",
         "Co-occurrence: association strength and strongest pairs",
         fig_cooccurrence_summary(cooc, figdir)),
        ("fig06_group_completeness.png",
         "Completeness of the groups per phylum",
         fig_completeness(completeness, module_names, figdir)),
        ("fig08_tree_signal.png",
         "Phylogenetic signal: composition of the best supported clade",
         fig_tree_signal(tree_res, taxon_of, figdir)),
        ("fig12_group_prevalence.png",
         "Group prevalence per phylum (colour = % of the genomes of the "
         "phylum with the group complete)",
         fig_group_prevalence(group_phylum, group_order, figdir,
                              GROUP_PHYLUM_MIN)),
        ("fig13_group_cooccurrence.png",
         "Group co-occurrence: global fold enrichment and the median fold "
         "computed within each phylum",
         fig_group_cooccurrence(group_cooc, group_order, figdir)),
        ("fig14_genomic_linkage.png",
         "Genomic linkage with %s (distance in coding sequences)" % focus,
         fig_genomic_linkage(linkage_table, focus, LINKAGE_MAX_CDS,
                                figdir)),
        ("fig15_profile_specificity.png",
         "Profile specificity: copies detected per genome",
         fig_profile_specificity(specificity, figdir)),
    ]
    if not operon_summary.empty:
        for rank in args.operon_ranks:
            figures.append((
                "fig19_operon_length_by_%s.png" % rank,
                "Operon length by %s (same-strand panel genes around the GOI)"
                % rank,
                fig_operon_length_box(operon_summary, rank,
                                      args.operon_color_by,
                                      args.operon_min_org, figdir)))
            figures.append((
                "fig20_operon_length_violin_by_%s.png" % rank,
                "Distribution of operon length by %s" % rank,
                fig_operon_length_violin(operon_summary, rank,
                                         args.operon_color_by,
                                         args.operon_min_org, figdir)))
    if not module_defs.empty:
        figures.append((
            "fig16_module_status.png",
            "Module status per phylum and domain",
            fig_module_status(module_summary_df, module_score_labels, figdir)))
    if len(module_score_labels) >= 2:
        figures.append((
            "fig17_module_relationship.png",
            "Relationship between the first two module scores",
            fig_module_relationship(module_scores_df, taxon_of,
                                    module_score_labels, figdir)))
    for rank in ("domain", "kingdom", "class", "order"):
        figures.append((
            "fig%02d_%s_prevalence.png" % (FIG_NUMBER[rank], rank),
            "Gene prevalence per %s (the left strip marks the group of each row)"
            % rank,
            fig_heatmap(presence_matrices, rank, clusters, genes, module_names,
                        gene_module, gene_color, figdir)))

    # ------------------------------------------------------------------
    # Tables
    # ------------------------------------------------------------------
    info("[tables] writing")
    breadth.to_csv(out_tsv("gene_breadth.tsv"), sep="\t", index=False)

    pm_rows = []
    for rank in RANKS:
        pmf = presence_matrices[rank]
        for gi, gene in enumerate(genes):
            for ti, taxon in enumerate(pmf["taxa"]):
                pm_rows.append({
                    "rank": rank, "gene": gene,
                    "group": module_names[gene_module[gene]], "taxon": taxon,
                    "n_organisms_in_taxon": pmf["sizes"][taxon],
                    "n_with_gene": int(pmf["counts"][gi, ti]),
                    "pct_with_gene": 100.0 * pmf["prevalence"][gi, ti],
                    "small_taxon": pmf["sizes"][taxon] < MIN_TAXON_SIZE,
                })
    presence_matrix = pd.DataFrame(pm_rows)
    presence_matrix.to_csv(out_tsv("gene_presence_matrix.tsv"), sep="\t", index=False)

    cooc_out = cooc[["gene_a", "gene_b", "group_a", "group_b", "same_group",
                     "n_organisms_a", "n_organisms_b", "n_both", "n_only_a",
                     "n_only_b", "n_neither", "n_expected", "fold_enrichment",
                     "jaccard", "phi", "p_fisher", "p_bonferroni", "significant",
                     "pair_informative", "exclusive"]]
    cooc_out.to_csv(out_tsv("cooccurrence_genome.tsv"), sep="\t", index=False,
                    float_format="%.6g")
    tax_cooc.to_csv(out_tsv("cooccurrence_taxa.tsv"), sep="\t", index=False,
                    float_format="%.6g")
    tree_df.to_csv(out_tsv("tree_signal.tsv"), sep="\t", index=False,
                   float_format="%.6g")

    order_rows = []
    for rank, cl in clusters.items():
        sizes = presence_matrices[rank]["sizes"]
        for position, taxon in enumerate(cl["order"], start=1):
            order_rows.append({
                "rank": rank, "taxon": taxon, "position": position,
                "n_organisms": sizes[taxon],
                "small_taxon": sizes[taxon] < MIN_TAXON_SIZE,
            })
    pd.DataFrame(order_rows).to_csv(out_tsv("taxon_order.tsv"), sep="\t",
                                    index=False)
    group_coherence.to_csv(out_tsv("group_coherence.tsv"), sep="\t", index=False,
                            float_format="%.6g")
    completeness.to_csv(out_tsv("group_completeness.tsv"), sep="\t", index=False,
                        float_format="%.6g")
    if not group_definitions.empty:
        group_definitions.to_csv(out_tsv("group_definitions.tsv"), sep="\t",
                                 index=False)
    if not group_phylum.empty:
        group_phylum.to_csv(out_tsv("group_prevalence.tsv"), sep="\t",
                            index=False, float_format="%.6g")
    if not group_cooc.empty:
        group_cooc.to_csv(out_tsv("group_cooccurrence.tsv"), sep="\t",
                          index=False, float_format="%.6g")
    if not linkage_table.empty:
        linkage_table.to_csv(out_tsv("genomic_linkage.tsv"), sep="\t",
                             index=False, float_format="%.6g")
    if not operon_long.empty:
        operon_long.to_csv(out_tsv("operon_distances_long.tsv"), sep="\t",
                           index=False, float_format="%.6g")
    if not operon_wide.empty:
        operon_wide.to_csv(out_tsv("operon_distances_wide.tsv"), sep="\t",
                           index=False, float_format="%.6g")
    if not operon_summary.empty:
        operon_summary.to_csv(out_tsv("operon_summary.tsv"), sep="\t",
                              index=False, float_format="%.6g")
    if not operon_by_rank.empty:
        operon_by_rank.to_csv(out_tsv("operon_summary_by_rank.tsv"),
                              sep="\t", index=False, float_format="%.6g")
    if not specificity.empty:
        specificity.to_csv(out_tsv("profile_specificity.tsv"), sep="\t",
                           index=False, float_format="%.6g")
    if not module_defs.empty:
        module_defs.to_csv(out_tsv("module_definitions.tsv"), sep="\t",
                           index=False, float_format="%.6g")
        module_org.to_csv(out_tsv("module_presence.tsv"), sep="\t",
                          index=False, float_format="%.6g")
        module_summary_df.to_csv(out_tsv("module_summary.tsv"), sep="\t",
                                 index=False, float_format="%.6g")
        if not module_relationship_df.empty:
            module_relationship_df.to_csv(
                out_tsv("module_relationship.tsv"), sep="\t", index=False,
                float_format="%.6g")

    # ------------------------------------------------------------------
    # Report
    # ------------------------------------------------------------------
    info("[report] building")
    context = {
        "prefix": prefix,
        "inputs": {"results": workdir, "profiling": profiling_path,
                   "taxonomy": taxid_map_path,
                   "run_command": run_command_path, "tree": tree_path},
        "n_org": n_org, "n_genes": n_genes, "genes": genes, "modules": modules,
        "module_names": module_names, "module_colors": module_colors,
        "gene_module": gene_module, "breadth": breadth, "cooc": cooc,
        "tax_cooc": tax_cooc, "presence_matrices": presence_matrices,
        "clusters": clusters, "tree_df": tree_df, "tree_res": tree_res,
        "group_coherence": group_coherence, "completeness": completeness,
        "coherence_test": coherence_test, "figures": figures,
        "exclusive": exclusive,
        "n_taxa_total": n_taxa_total, "unassigned": unassigned,
        "unclustered_ranks": unclustered_ranks,
        "n_tests": n_tests, "alpha": ALPHA, "min_clade_size": MIN_CLADE_SIZE,
        "group_definitions": group_definitions,
        "skipped_groups": skipped_groups,
        "group_domain": group_domain, "group_phylum": group_phylum,
        "group_cooc": group_cooc,
        "group_min_fraction": GROUP_MIN_FRACTION,
        "group_phylum_min": GROUP_PHYLUM_MIN,
        "module_defs": module_defs, "module_path": modules_path,
        "module_presence": module_df, "module_fraction": module_fraction,
        "module_scores": module_scores_df,
        "module_score_labels": module_score_labels,
        "module_score_groups": module_score_groups,
        "module_summary": module_summary_df,
        "module_relationship": module_relationship_df,
        "linkage": linkage_table, "specificity": specificity,
        "linkage_focus": focus, "linkage_max_cds": LINKAGE_MAX_CDS,
        "linkage_reason": linkage_reason,
        "operon_summary": operon_summary, "operon_long": operon_long,
        "operon_wide": operon_wide, "operon_by_rank": operon_by_rank,
        "operon_goi": operon["goi"], "operon_missing_goi":
        operon["missing_goi"], "operon_reason": operon_reason,
        "operon_synteny_path": operon["synteny_path"],
        "operon_max_gap": args.max_gap,
        "operon_ranks": args.operon_ranks,
        "operon_color_by": args.operon_color_by,
        "operon_min_org": args.operon_min_org,
        "dataframe_path": dataframe_path,
        "source_of": source_of,
    }
    if os.path.isfile(operon["synteny_path"]):
        context["inputs"]["synteny"] = operon["synteny_path"]
    html_path = out("report.html")
    with open(html_path, "w") as fh:
        fh.write(build_html(context))
    with open(out("report.txt"), "w") as fh:
        fh.write(build_text_report(context))

    info("[done]")
    info("  report : %s" % html_path)
    info("  summary: %s" % out("report.txt"))
    info("  figures: %s" % figdir)
    info("  tables : %s" % tsvdir)


if __name__ == "__main__":
    main()
