#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Operon-aware intergenic distance analysis.

Starting from a gene of interest (GOI) this script walks the genomic context
in both directions *independently* and keeps only genes that are transcribed
in the same direction as the GOI (-> ->).  An opposite-strand gene (-> <-)
terminates the walk on that side only; the other side keeps going.

Two consecutive genes are considered part of the same operon when:

  * they share the same strand as the GOI, and
  * the intergenic gap between them is <= --max-gap bp.

The walk is done over *all* annotated genes of the context (not only the
genes of the panel), so an opposite-strand gene that is not in the panel still
acts as an operon boundary.

Input
-----
synteny.log produced by bin/syntenyTaxOrg.py.  Each gene entry has the layout

    start|end|color|color|name|font_color|scale|?|head_left|head_right

The arrow head width encodes the strand:
    head_left  > 0  ->  strand -1
    head_right > 0  ->  strand +1

The panel (which genes are recorded) is never hardcoded.  It is resolved from,
in order: --panel-file/--cogs, --panel-tsv, itol_profiling.txt or
itol_binary.txt next to the log (FIELD_LABELS), or dataframe.tsv (unique
'gene' column).  This includes COGs and custom HMM profile names alike.

The GOI is mandatory (--goi) and must be one of the panel labels.

Outputs
-------
operon_distances_long.tsv    one row per retained gene
operon_distances_wide.tsv    radial wide table (same layout as
                             distribution_length_proximity.tsv) + taxonomy
operon_summary.tsv           per-organism operon summary
operon_length_by_<rank>.<fmt>          boxplot of operon length per group
operon_length_violin_by_<rank>.<fmt>   violin + box + median per group
                             Ranks are set with --ranks (default: phylum), the
                             color grouping with --color-by (default: kingdom),
                             and the output formats with --formats
                             (default: svg,png). Requires Rscript +
                             plot_operon_distance.R

Validation
----------
Run with --no-strand-filter (and --max-gap 0) against the same synteny.log to
reproduce the distances of the original proximity script.
"""

from __future__ import annotations

import argparse
import ast
import os
import shutil
import subprocess
import sys
from collections import Counter
from typing import Dict, List, Optional, Tuple

import pandas as pd

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

# iTOL files written by the pipeline next to synteny.log.  FIELD_LABELS holds
# the exact panel used in the run: COGs plus custom HMM profile names.
PANEL_FILENAMES = ("itol_profiling.txt", "itol_binary.txt")

# Taxonomic ranks accepted by the plotting step.
ALLOWED_RANKS = ("domain", "kingdom", "phylum", "class", "order")

# Figure formats accepted by the plotting step.
ALLOWED_FORMATS = ("pdf", "svg", "png")
DEFAULT_FORMATS = ("svg", "png")

# A gene is a tuple: (start, end, strand, name)
Gene = Tuple[int, int, int, str]


# ---------------------------------------------------------------------------
# Parsing
# ---------------------------------------------------------------------------

def _split_gene_entries(raw: str) -> List[str]:
    """Split the python-list-like gene line into individual gene strings."""
    raw = raw.strip()
    try:
        parsed = ast.literal_eval(raw)
        if isinstance(parsed, list):
            return [str(x) for x in parsed]
    except (ValueError, SyntaxError):
        pass

    # Fallback for malformed lines: entries are wrapped in single quotes and
    # separated by "', '".
    raw = raw.strip("[]")
    return [chunk.strip().strip("'") for chunk in raw.split("', '") if chunk.strip()]


def parse_gene(raw_gene: str) -> Optional[Gene]:
    """Parse one 'start|end|...|head_left|head_right' entry."""
    fields = raw_gene.split("|")
    if len(fields) < 10:
        return None

    try:
        start = int(fields[0])
        end = int(fields[1])
        head_left = int(fields[8])
        head_right = int(fields[9])
    except (ValueError, IndexError):
        return None

    name = fields[4]
    strand = -1 if head_left > head_right else 1
    return (min(start, end), max(start, end), strand, name)


def parse_context_file(filepath: str) -> Dict[str, List[Gene]]:
    """
    Parse synteny.log.

    Returns
    -------
    contexts : {organism_header: [Gene, ...]}
    """
    contexts: Dict[str, List[Gene]] = {}
    current: Optional[str] = None
    n_malformed = 0

    with open(filepath, "r") as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue

            if line.startswith("Context"):
                parts = line.split()
                if len(parts) < 5:
                    current = None
                    continue
                current = parts[4]
                contexts[current] = []

            elif line.startswith("[") and current is not None:
                for entry in _split_gene_entries(line):
                    gene = parse_gene(entry)
                    if gene is None:
                        n_malformed += 1
                        continue
                    contexts[current].append(gene)

    for organism in contexts:
        contexts[organism].sort(key=lambda g: (g[0], g[1]))

    if n_malformed:
        print(f"WARNING: {n_malformed} malformed gene entries skipped")

    return contexts


# ---------------------------------------------------------------------------
# GOI resolution
# ---------------------------------------------------------------------------

def resolve_goi_index(
    genes: List[Gene],
    goi: str,
    reference_start: Optional[int] = None,
    legacy: bool = False,
) -> Optional[int]:
    """
    Locate the GOI inside a context.

    Because the upstream pipeline reflects the context so that the selected GOI
    starts at a fixed reference coordinate (the --window value), that coordinate
    is the most reliable way to tell the selected locus apart from paralogs of
    the same COG.  ``reference_start`` is inferred globally in main().

    ``legacy=True`` reproduces the old proximity script, which kept the last
    occurrence of the gene name (i.e. the most downstream paralog).
    """
    candidates = [i for i, g in enumerate(genes) if g[3] == goi]
    if not candidates:
        return None

    if legacy:
        return candidates[-1]

    if reference_start is not None:
        exact = [i for i in candidates if genes[i][0] == reference_start]
        if exact:
            return exact[0]
        # Fall back to the candidate closest to the reference coordinate.
        return min(candidates, key=lambda i: abs(genes[i][0] - reference_start))

    return candidates[0]


def infer_reference_start(
    contexts: Dict[str, List[Gene]],
    goi: str,
    min_fraction: float = 0.5,
) -> Optional[int]:
    """
    Infer the reference coordinate (the pipeline --window) of the GOI.

    Only the pipeline's query profile starts at that fixed coordinate in every
    context.  For any other gene used as GOI the starts are scattered, so a
    consistent mode is required before trusting it; otherwise return None and
    fall back to the first occurrence per context.
    """
    starts = Counter()
    for genes in contexts.values():
        for start, _end, _strand, name in genes:
            if name == goi:
                starts[start] += 1
    if not starts:
        return None

    total = sum(starts.values())
    start, count = starts.most_common(1)[0]
    if total < 3 or count / total < min_fraction:
        return None
    return start


# ---------------------------------------------------------------------------
# Distances
# ---------------------------------------------------------------------------

def genomic_distance(goi_start: int, goi_end: int, gene_start: int, gene_end: int) -> int:
    """Edge-to-edge distance between two intervals (0 when they overlap)."""
    if gene_end < goi_start:
        return goi_start - gene_end
    if gene_start > goi_end:
        return gene_start - goi_end
    return 0


def walk_side(
    genes: List[Gene],
    goi_index: int,
    goi: str,
    panel: set,
    side: str,
    max_gap: Optional[int],
    strand_filter: bool,
) -> Tuple[List[dict], dict]:
    """
    Walk away from the GOI in one direction.

    Parameters
    ----------
    side : "right" (increasing coordinates) or "left" (decreasing coordinates).
    max_gap : maximum intergenic gap allowed between consecutive genes. None or
              <= 0 disables the gap criterion.
    strand_filter : if False, ignore the strand criterion (validation mode).

    Returns
    -------
    hits : list of retained panel genes (with their distance to the GOI)
    block : description of why the walk stopped
    """
    step = 1 if side == "right" else -1
    goi_start, goi_end, goi_strand, _ = genes[goi_index]

    hits: List[dict] = []
    position = 0
    prev_edge = goi_end if side == "right" else goi_start

    block = {
        "block_side": side,
        "block_reason": "window_edge",
        "block_gene": None,
        "block_gap_bp": None,
    }

    j = goi_index + step
    while 0 <= j < len(genes):
        start, end, strand, name = genes[j]

        # 1. Strand boundary (primary criterion)
        if strand_filter and strand != goi_strand:
            block.update(
                block_reason="opposite_strand",
                block_gene=name,
                block_gap_bp=max(0, start - prev_edge)
                if side == "right"
                else max(0, prev_edge - end),
            )
            break

        # 2. Intergenic gap boundary (only between genes inside the operon)
        if max_gap is not None and max_gap > 0:
            gap = (start - prev_edge) if side == "right" else (prev_edge - end)
            gap = max(0, gap)
            if gap > max_gap:
                block.update(
                    block_reason="gap",
                    block_gene=name,
                    block_gap_bp=gap,
                )
                break
        else:
            gap = None

        # Same-strand, within the gap threshold: record if it belongs to the panel
        if name in panel and name != goi:
            position += 1
            hits.append({
                "gene": name,
                "side": side,
                "position": position,
                "distance_to_goi_bp": genomic_distance(goi_start, goi_end, start, end),
                "gap_to_neighbor_bp": gap,
                "gene_start": start,
                "gene_end": end,
                "gene_strand": strand,
            })

        prev_edge = end if side == "right" else start
        j += step

    return hits, block


# ---------------------------------------------------------------------------
# Output builders
# ---------------------------------------------------------------------------

def build_long_table(contexts, goi, panel, reference_start, max_gap, strand_filter,
                     legacy_goi=False):
    rows = []
    summaries = []
    missing_goi = 0

    for organism, genes in contexts.items():
        goi_index = resolve_goi_index(genes, goi, reference_start, legacy=legacy_goi)
        if goi_index is None:
            missing_goi += 1
            continue

        goi_start, goi_end, goi_strand, _ = genes[goi_index]

        right_hits, right_block = walk_side(
            genes, goi_index, goi, panel, "right", max_gap, strand_filter
        )
        left_hits, left_block = walk_side(
            genes, goi_index, goi, panel, "left", max_gap, strand_filter
        )

        for hit in left_hits + right_hits:
            rows.append({
                "organism": organism,
                "taxid": organism.split("|")[0],
                "goi": goi,
                "goi_start": goi_start,
                "goi_end": goi_end,
                "goi_strand": goi_strand,
                **hit,
            })

        retained = left_hits + right_hits
        if retained:
            span_start = min([goi_start] + [h["gene_start"] for h in retained])
            span_end = max([goi_end] + [h["gene_end"] for h in retained])
            span = span_end - span_start
        else:
            span = goi_end - goi_start

        summaries.append({
            "organism": organism,
            "taxid": organism.split("|")[0],
            "goi": goi,
            "goi_start": goi_start,
            "goi_end": goi_end,
            "goi_strand": goi_strand,
            "n_left": len(left_hits),
            "n_right": len(right_hits),
            "n_total": len(retained),
            "left_block": left_block["block_reason"],
            "left_block_gene": left_block["block_gene"],
            "left_block_gap_bp": left_block["block_gap_bp"],
            "right_block": right_block["block_reason"],
            "right_block_gene": right_block["block_gene"],
            "right_block_gap_bp": right_block["block_gap_bp"],
            "operon_span_bp": span,
        })

    return pd.DataFrame(rows), pd.DataFrame(summaries), missing_goi


def build_wide_table(long_df, summaries):
    """Radial wide table: organism | 1 | 2 | ... (sorted distances)."""
    if long_df.empty:
        return pd.DataFrame(columns=["organism"])

    profiles = {}
    for organism, group in long_df.groupby("organism", sort=False):
        profiles[organism] = sorted(group["distance_to_goi_bp"].tolist())

    max_genes = max((len(v) for v in profiles.values()), default=0)
    order = summaries["organism"].tolist()

    rows = []
    for organism in order:
        row = {"organism": organism}
        for i, distance in enumerate(profiles.get(organism, []), start=1):
            row[str(i)] = distance
        rows.append(row)

    df = pd.DataFrame(rows)
    columns = ["organism"] + [str(i) for i in range(1, max_genes + 1)]
    return df.reindex(columns=columns)


# ---------------------------------------------------------------------------
# Taxonomy (optional, mirrors the original proximity script)
# ---------------------------------------------------------------------------

def add_taxonomy(df: pd.DataFrame) -> pd.DataFrame:
    try:
        from ete3 import NCBITaxa
    except ImportError:
        print("WARNING: ete3 not available, taxonomy columns will be empty")
        for column in ("domain", "kingdom", "phylum", "class", "order"):
            df[column] = None
        return df

    try:
        ncbi = NCBITaxa()
        # Force an early failure if the taxdump is missing.
        ncbi.get_lineage(2)
    except Exception as exc:  # pragma: no cover - depends on local DB
        print(f"WARNING: NCBI taxonomy unavailable ({exc}); columns will be empty")
        for column in ("domain", "kingdom", "phylum", "class", "order"):
            df[column] = None
        return df

    def get_domain(taxid: str):
        try:
            lineage = ncbi.get_lineage(int(taxid))
            if 2 in lineage:
                return "Bacteria"
            if 2157 in lineage:
                return "Archaea"
            return "Other"
        except Exception:
            return None

    def get_taxonomy_info(taxid: str):
        try:
            lineage = ncbi.get_lineage(int(taxid))
            ranks = ncbi.get_rank(lineage)
            names = ncbi.get_taxid_translator(lineage)
        except Exception:
            return pd.Series([None, None, None, None])

        info = {"kingdom": None, "phylum": None, "class": None, "order": None}
        for lineage_taxid in lineage:
            rank = ranks.get(lineage_taxid)
            if rank in info:
                info[rank] = names[lineage_taxid]
        return pd.Series([info["kingdom"], info["phylum"], info["class"], info["order"]])

    df["domain"] = df["organism"].apply(lambda x: get_domain(x.split("|")[0]))
    df[["kingdom", "phylum", "class", "order"]] = (
        df["organism"]
        .apply(lambda x: get_taxonomy_info(x.split("|")[0]))
        .apply(pd.Series)
    )
    return df


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def parse_panel(args) -> Tuple[Optional[List[str]], Optional[str]]:
    """
    Resolve the gene panel.

    Priority:
      1. --panel-file and/or --cogs (explicit override)
      2. --panel-tsv
      3. itol_profiling.txt / itol_binary.txt next to the log (FIELD_LABELS)
      4. dataframe.tsv next to the log (unique 'gene' column)

    Returns (labels, source).  labels is None when nothing was found.
    """
    explicit: List[str] = []

    if args.panel_file:
        with open(args.panel_file) as handle:
            for line in handle:
                name = line.strip()
                if name and not name.startswith("#"):
                    explicit.append(name)

    if args.cogs:
        explicit.extend(c.strip() for c in args.cogs.split(",") if c.strip())

    if explicit:
        seen = set()
        labels = [x for x in explicit if not (x in seen or seen.add(x))]
        return labels, "explicit panel (--panel-file / --cogs)"

    return discover_panel(args.synteny_log, args.panel_tsv)


def read_field_labels(path: str) -> List[str]:
    """Read the FIELD_LABELS line of an iTOL dataset file."""
    try:
        with open(path, errors="replace") as handle:
            for line in handle:
                if line.startswith("FIELD_LABELS,"):
                    return [x.strip() for x in line.rstrip("\n").split(",")[1:]
                            if x.strip()]
    except OSError:
        return []
    return []


def read_dataframe_genes(path: str) -> List[str]:
    """Read the unique gene labels of a pipeline dataframe.tsv."""
    try:
        df = pd.read_csv(path, sep="\t", usecols=["gene"], dtype=str)
    except (OSError, ValueError, pd.errors.ParserError):
        return []
    return [x for x in df["gene"].dropna().astype(str).unique().tolist() if x]


def discover_panel(synteny_log: str, panel_tsv: Optional[str]) -> Tuple[Optional[List[str]], Optional[str]]:
    """Look for the panel next to the synteny log."""
    if panel_tsv:
        labels = read_field_labels(panel_tsv)
        if labels:
            return labels, panel_tsv
        print(f"WARNING: no FIELD_LABELS found in {panel_tsv}", file=sys.stderr)

    log_dir = os.path.dirname(os.path.abspath(synteny_log))

    for filename in PANEL_FILENAMES:
        path = os.path.join(log_dir, filename)
        if os.path.exists(path):
            labels = read_field_labels(path)
            if labels:
                return labels, path

    dataframe_path = os.path.join(log_dir, "dataframe.tsv")
    if os.path.exists(dataframe_path):
        labels = read_dataframe_genes(dataframe_path)
        if labels:
            return labels, dataframe_path

    return None, None


def generate_plots(out_dir: str, ranks: List[str], min_org: int,
                   color_by: str, formats: List[str], dpi: int) -> bool:
    """
    Run plot_operon_distance.R on the summary table just written.

    Figures are written into ``out_dir`` (by default the synteny.log directory)
    using the requested formats (pdf, svg, png).
    """
    rscript = shutil.which("Rscript") or shutil.which("rscript")
    if not rscript:
        print(
            "ERROR: Rscript not found in PATH. The tables were written, but the "
            "figures could not be generated.\n"
            "Install R or run manually: Rscript plot_operon_distance.R --dir "
            f"{out_dir} --ranks {','.join(ranks)} --color-by {color_by} "
            f"--formats {','.join(formats)} --dpi {dpi}",
            file=sys.stderr,
        )
        return False

    script_dir = os.path.dirname(os.path.abspath(__file__))
    plot_script = os.path.join(script_dir, "plot_operon_distance.R")
    if not os.path.exists(plot_script):
        print(
            f"ERROR: plot script not found: {plot_script}\n"
            "The tables were written, but the figures could not be generated.",
            file=sys.stderr,
        )
        return False

    print("Generating figures...")
    result = subprocess.run(
        [
            rscript, "--vanilla", plot_script,
            "--dir", out_dir,
            "--ranks", ",".join(ranks),
            "--min-org", str(min_org),
            "--color-by", color_by,
            "--formats", ",".join(formats),
            "--dpi", str(dpi),
        ],
        capture_output=True,
        text=True,
    )

    if result.returncode != 0:
        print("ERROR: plot generation failed.", file=sys.stderr)
        if result.stdout:
            print(result.stdout, file=sys.stderr)
        if result.stderr:
            print(result.stderr, file=sys.stderr)
        print(
            f"Tables are available in {out_dir}. Reproduce the figures with:\n"
            f"  Rscript {plot_script} --dir {out_dir} "
            f"--ranks {','.join(ranks)} --min-org {min_org} "
            f"--color-by {color_by} --formats {','.join(formats)} --dpi {dpi}",
            file=sys.stderr,
        )
        return False

    if result.stdout.strip():
        print(result.stdout.strip())
    if result.stderr.strip():
        print(result.stderr.strip(), file=sys.stderr)
    return True




def main() -> int:
    parser = argparse.ArgumentParser(
        description="Operon-aware intergenic distance from a GOI (same strand only)."
    )
    parser.add_argument("--synteny-log", required=True,
                        help="Path to the synteny.log produced by the pipeline")
    parser.add_argument("--goi", required=True,
                        help="Gene of interest (must be one of the panel labels)")
    parser.add_argument("--cogs", default=None,
                        help="Comma-separated panel of genes (overrides auto-detection)")
    parser.add_argument("--panel-file", default=None,
                        help="File with one panel gene per line (overrides auto-detection)")
    parser.add_argument("--panel-tsv", default=None,
                        help="iTOL dataset file to read FIELD_LABELS from")
    parser.add_argument("--ranks", default="phylum",
                        help="Comma-separated taxonomic ranks for the operon-length "
                             "plots (default: phylum). Allowed: "
                             + ",".join(ALLOWED_RANKS))
    parser.add_argument("--min-org", type=int, default=10,
                        help="Minimum organisms per group to be plotted (default: 10)")
    parser.add_argument("--color-by", default="kingdom",
                        help="Taxonomic rank used to color the figures "
                             "(default: kingdom). Uses the requested rank only when it "
                             "is coarser than the plotted rank, otherwise falls back to "
                             "the parent rank. Allowed: "
                             + ",".join(ALLOWED_RANKS) + ",none")
    parser.add_argument("--formats", default="svg,png",
                        help="Comma-separated figure formats: pdf, svg, png, or "
                             "'all' (default: svg,png)")
    parser.add_argument("--dpi", type=int, default=300,
                        help="Resolution for PNG figures (default: 300)")
    parser.add_argument("--max-gap", type=int, default=300,
                        help="Max intergenic gap (bp) inside an operon; 0 disables it")
    parser.add_argument("--out-dir", default=None,
                        help="Output directory (default: directory of the synteny log)")
    parser.add_argument("--no-strand-filter", action="store_true",
                        help="Validation mode: ignore strand and gap, keep every panel gene")
    parser.add_argument("--no-taxonomy", action="store_true",
                        help="Skip ete3 / NCBI taxonomy lookup")
    parser.add_argument("--reference-start", type=int, default=None,
                        help="Coordinate where the selected GOI starts (inferred by default)")
    parser.add_argument("--legacy-goi", action="store_true",
                        help="Pick the last paralog of the GOI, like the old script "
                             "(used only to validate against distribution_length_proximity.tsv)")
    args = parser.parse_args()

    if not os.path.exists(args.synteny_log):
        print(f"ERROR: synteny log not found: {args.synteny_log}", file=sys.stderr)
        return 1

    ranks = [r.strip() for r in args.ranks.split(",") if r.strip()]
    if not ranks:
        ranks = ["phylum"]
    invalid_ranks = [r for r in ranks if r not in ALLOWED_RANKS]
    if invalid_ranks:
        print(
            f"ERROR: invalid --ranks value(s): {', '.join(invalid_ranks)}.\n"
            f"Allowed ranks: {', '.join(ALLOWED_RANKS)}",
            file=sys.stderr,
        )
        return 1
    if args.min_org < 0:
        print("ERROR: --min-org must be >= 0", file=sys.stderr)
        return 1

    color_by = args.color_by.strip().lower()
    if color_by not in (*ALLOWED_RANKS, "none"):
        print(
            f"ERROR: invalid --color-by value: {args.color_by}.\n"
            f"Allowed: {', '.join(ALLOWED_RANKS)}, none",
            file=sys.stderr,
        )
        return 1

    requested_formats = [f.strip().lower()
                         for f in args.formats.split(",") if f.strip()]
    if "all" in requested_formats:
        formats = list(ALLOWED_FORMATS)
    else:
        formats = []
        invalid_formats = []
        for fmt in requested_formats:
            if fmt not in ALLOWED_FORMATS:
                invalid_formats.append(fmt)
            elif fmt not in formats:
                formats.append(fmt)
        if invalid_formats:
            print(
                f"ERROR: invalid --formats value(s): {', '.join(invalid_formats)}.\n"
                f"Allowed: {', '.join(ALLOWED_FORMATS)} (or 'all')",
                file=sys.stderr,
            )
            return 1
        if not formats:
            formats = list(DEFAULT_FORMATS)
    if args.dpi <= 0:
        print("ERROR: --dpi must be > 0", file=sys.stderr)
        return 1

    out_dir = args.out_dir or os.path.dirname(os.path.abspath(args.synteny_log))
    os.makedirs(out_dir, exist_ok=True)

    panel, panel_source = parse_panel(args)
    if not panel:
        print(
            "ERROR: could not determine the gene panel.\n"
            "Looked for itol_profiling.txt, itol_binary.txt and dataframe.tsv next to:\n"
            f"  {args.synteny_log}\n"
            "Provide one of: --cogs, --panel-file, --panel-tsv <iTOL dataset>.",
            file=sys.stderr,
        )
        return 1

    if args.goi not in panel:
        print(
            f"ERROR: GOI '{args.goi}' is not in the panel.\n"
            f"Panel source: {panel_source}\n"
            f"Available labels: {', '.join(panel)}",
            file=sys.stderr,
        )
        return 1

    functional_genes = set(panel) - {args.goi}

    print(f"reading synteny log: {args.synteny_log}")
    print(f"panel: {len(panel)} labels from {panel_source}")
    print(f"GOI: {args.goi}")

    contexts = parse_context_file(args.synteny_log)
    print(f"Organisms in log: {len(contexts)}")

    reference_start = args.reference_start
    if reference_start is None:
        reference_start = infer_reference_start(contexts, args.goi)
        if reference_start is not None:
            print(f"Inferred GOI reference start: {reference_start}")
        else:
            print(
                "GOI reference start not reliable (the GOI is probably not the "
                "pipeline query profile); using the first occurrence per context."
            )

    max_gap = None if (args.no_strand_filter or args.max_gap <= 0) else args.max_gap
    strand_filter = not args.no_strand_filter

    long_df, summary_df, missing_goi = build_long_table(
        contexts,
        args.goi,
        functional_genes,
        reference_start,
        max_gap,
        strand_filter,
        legacy_goi=args.legacy_goi,
    )

    wide_df = build_wide_table(long_df, summary_df)

    if not args.no_taxonomy:
        print("Adding taxonomy (ete3 / NCBI taxdump)...")
        wide_df = add_taxonomy(wide_df)
        summary_df = add_taxonomy(summary_df)

    long_path = os.path.join(out_dir, "operon_distances_long.tsv")
    wide_path = os.path.join(out_dir, "operon_distances_wide.tsv")
    summary_path = os.path.join(out_dir, "operon_summary.tsv")

    long_df.to_csv(long_path, sep="\t", index=False)
    wide_df.to_csv(wide_path, sep="\t", index=False, na_rep="NaN")
    summary_df.to_csv(summary_path, sep="\t", index=False, na_rep="NaN")

    max_genes = 0
    if not long_df.empty:
        max_genes = int(long_df.groupby("organism").size().max())

    print("\nValidation summary")
    print("------------------")
    print(f"Organisms processed : {len(summary_df)}")
    print(f"GOIs not found      : {missing_goi}")
    print(f"Max retained genes  : {max_genes}")
    if not summary_df.empty:
        print(f"Mean retained genes : {summary_df['n_total'].mean():.2f}")
        print("Block reasons (left):",
              summary_df["left_block"].value_counts().to_dict())
        print("Block reasons (right):",
              summary_df["right_block"].value_counts().to_dict())

    print(f"\nLong table    : {long_path}")
    print(f"Wide table    : {wide_path}")
    print(f"Summary table : {summary_path}")
    print(f"Figures dir   : {out_dir} (ranks: {','.join(ranks)}, min-org: {args.min_org}, color-by: {color_by}, formats: {','.join(formats)}, dpi: {args.dpi})")

    if not generate_plots(out_dir, ranks, args.min_org, color_by, formats,
                          args.dpi):
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
