#!/usr/bin/env python3
"""Validate sperm-genomics gene sets against gnomAD constraint.

This script performs a final orthogonal validation step by testing whether one
or more pre-defined gene sets are enriched for genes that satisfy a chosen
pLoF-constraint definition from a gnomAD gene-level constraint table.

Inputs
------
1. A gnomAD gene-level constraint table, for example:
   gnomad.v4.1.1.constraint_metrics.tsv.bgz
2. A workbook containing one gene list per column.
3. An explicit manuscript background universe gene list.

Outputs
-------
- gnomAD_validation_overlap_summary.tsv
- gnomAD_validation_fisher_results.tsv
- Optional per-set overlap TSV files
- Optional simple supplementary figure
- A short manuscript-ready Results paragraph as plain text

Notes
-----
- The manuscript-safe analysis uses the supplied background universe intersected
  with genes represented in gnomAD and carrying a usable LOEUF value.
- A temporary union-background mode is available, but it should not be used for
  the final manuscript unless that union is identical to the agreed integrated
  background universe.
"""

from __future__ import annotations

import argparse
import math
import re
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Set, Tuple

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact


DEFAULT_GENE_SETS = [
    "Strict_final_GOI_insperm",
    "druggable_targets",
    "Testis_high_confidence_final",
    "Sperm_RNAseq_present",
    "Proteomics_any_source_present",
]

GENE_COLUMN_CANDIDATES = [
    "gene",
    "gene_symbol",
    "symbol",
    "approved_symbol",
    "hgnc_symbol",
]

LOEUF_COLUMN_CANDIDATES = [
    "loeuf",
    "LOEUF",
    "lof.oe_ci.upper",
]

PERCENTILE_COLUMN_CANDIDATES = [
    "loeuf_percentile",
    "LOEUF_percentile",
    "lof.oe_ci.upper_bin_percentile",
    "percentile",
    "pct",
    "quantile",
]


def parse_args() -> argparse.Namespace:
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(
        description="Test enrichment of manuscript gene sets in a gnomAD "
        "constraint-defined reference set."
    )
    parser.add_argument(
        "--gnomad_constraint",
        required=True,
        help="Path to the gnomAD constraint table, for example a .tsv or .tsv.bgz file.",
    )
    parser.add_argument(
        "--gene_list_workbook",
        required=True,
        help="Workbook containing one gene list per column.",
    )
    parser.add_argument(
        "--gene_list_sheet",
        default="Gene_Lists",
        help="Sheet name containing gene-list columns.",
    )
    parser.add_argument(
        "--gene_sets",
        nargs="+",
        default=DEFAULT_GENE_SETS,
        help="Gene-list column names to analyse.",
    )
    parser.add_argument(
        "--background_file",
        default=None,
        help="Optional plain-text/TSV/XLSX file containing the explicit manuscript background universe.",
    )
    parser.add_argument(
        "--background_sheet",
        default=None,
        help="Optional sheet name when --background_file is an XLSX workbook.",
    )
    parser.add_argument(
        "--background_column",
        default=None,
        help="Optional column name containing background genes.",
    )
    parser.add_argument(
        "--allow_union_background",
        action="store_true",
        help="Use the union of analysed workbook columns as a temporary background if no explicit background file is supplied.",
    )
    parser.add_argument(
        "--gnomad_gene_column",
        default=None,
        help="Override the detected gene-symbol column in the gnomAD table.",
    )
    parser.add_argument(
        "--gnomad_loeuf_column",
        default=None,
        help="Override the detected LOEUF column in the gnomAD table.",
    )
    parser.add_argument(
        "--constraint_mode",
        choices=["loeuf_cutoff", "lowest_percentile"],
        default="loeuf_cutoff",
        help="How to define the gnomAD-derived validation set.",
    )
    parser.add_argument(
        "--loeuf_max",
        type=float,
        default=0.45,
        help="Maximum LOEUF for the primary validation set when --constraint_mode loeuf_cutoff is used.",
    )
    parser.add_argument(
        "--percentile_max",
        type=float,
        default=10.0,
        help="Maximum percentile threshold when --constraint_mode lowest_percentile is used.",
    )
    parser.add_argument(
        "--percentile_file",
        default=None,
        help="Optional threshold lookup file, if you want to record the percentile table used alongside the run.",
    )
    parser.add_argument(
        "--write_per_set_overlap_files",
        action="store_true",
        help="Write one overlap TSV per analysed gene set.",
    )
    parser.add_argument(
        "--make_figure",
        action="store_true",
        help="Create a simple supplementary bar plot of fold enrichment.",
    )
    parser.add_argument(
        "--out_dir",
        required=True,
        help="Output directory.",
    )
    return parser.parse_args()


def normalise_gene_symbol(value: object) -> Optional[str]:
    """Normalise a gene symbol to a consistent uppercase representation."""
    if value is None:
        return None
    text = str(value).strip()
    if not text or text.lower() in {"nan", "none", "na", "null"}:
        return None
    return text.upper()


def detect_column(columns: Sequence[str], candidates: Sequence[str]) -> Optional[str]:
    """Return the first matching column from a list of candidates."""
    lower_map = {str(col).lower(): col for col in columns}
    for candidate in candidates:
        if candidate.lower() in lower_map:
            return lower_map[candidate.lower()]
    return None


def load_gnomad_constraint_table(
    file_path: str,
    gene_column: Optional[str] = None,
    loeuf_column: Optional[str] = None,
) -> pd.DataFrame:
    """Load a gnomAD constraint table and retain the core columns needed.

    Parameters
    ----------
    file_path:
        Path to the gnomAD constraint table.
    gene_column:
        Optional explicit gene-symbol column name.
    loeuf_column:
        Optional explicit LOEUF column name.

    Returns
    -------
    pandas.DataFrame
        DataFrame with at least `gene_symbol` and `loeuf` columns, plus the
        original columns retained where available.
    """
    compression = "gzip" if str(file_path).endswith((".gz", ".bgz")) else None
    gnomad_df = pd.read_csv(
        file_path,
        sep="\t",
        compression=compression,
        low_memory=False,
    )

    resolved_gene_column = gene_column or detect_column(
        gnomad_df.columns, GENE_COLUMN_CANDIDATES
    )
    resolved_loeuf_column = loeuf_column or detect_column(
        gnomad_df.columns, LOEUF_COLUMN_CANDIDATES
    )

    if resolved_gene_column is None:
        raise ValueError(
            "Could not detect a gene-symbol column in the gnomAD table. "
            "Use --gnomad_gene_column to specify it explicitly."
        )
    if resolved_loeuf_column is None:
        raise ValueError(
            "Could not detect a LOEUF column in the gnomAD table. "
            "Use --gnomad_loeuf_column to specify it explicitly."
        )

    gnomad_df = gnomad_df.copy()
    gnomad_df["gene_symbol"] = gnomad_df[resolved_gene_column].map(normalise_gene_symbol)
    gnomad_df["loeuf"] = pd.to_numeric(gnomad_df[resolved_loeuf_column], errors="coerce")
    gnomad_df = gnomad_df.loc[gnomad_df["gene_symbol"].notna()].copy()
    gnomad_df = gnomad_df.drop_duplicates(subset=["gene_symbol"], keep="first")
    return gnomad_df


def load_gene_lists_from_workbook(
    workbook_path: str,
    sheet_name: str,
    gene_sets: Sequence[str],
) -> Dict[str, Set[str]]:
    """Load one gene set per column from an Excel workbook."""
    df = pd.read_excel(workbook_path, sheet_name=sheet_name)
    missing = [name for name in gene_sets if name not in df.columns]
    if missing:
        raise ValueError(
            "The following requested gene-set columns were not found in the workbook: "
            f"{', '.join(missing)}"
        )

    gene_sets_dict: Dict[str, Set[str]] = {}
    for gene_set in gene_sets:
        genes = {
            gene
            for gene in df[gene_set].map(normalise_gene_symbol).dropna().tolist()
            if gene is not None
        }
        gene_sets_dict[gene_set] = genes
    return gene_sets_dict


def load_background_genes(
    background_file: Optional[str],
    background_sheet: Optional[str],
    background_column: Optional[str],
    gene_sets_dict: Dict[str, Set[str]],
    allow_union_background: bool,
) -> Tuple[Set[str], str]:
    """Load the manuscript background universe or build a temporary union set."""
    if background_file is None:
        if not allow_union_background:
            raise ValueError(
                "No explicit background file was supplied. Provide --background_file "
                "for the manuscript-safe analysis, or set --allow_union_background "
                "for a temporary non-manuscript run."
            )
        background_genes = set().union(*gene_sets_dict.values())
        return background_genes, "union_of_selected_gene_sets"

    path = Path(background_file)
    suffix = path.suffix.lower()

    if suffix in {".xlsx", ".xls"}:
        if background_sheet is None:
            raise ValueError(
                "When --background_file is an Excel workbook, --background_sheet is required."
            )
        bg_df = pd.read_excel(background_file, sheet_name=background_sheet)
        if background_column is None:
            if bg_df.shape[1] != 1:
                raise ValueError(
                    "The background workbook has multiple columns. Please provide "
                    "--background_column."
                )
            resolved_column = bg_df.columns[0]
        else:
            resolved_column = background_column
            if resolved_column not in bg_df.columns:
                raise ValueError(
                    f"Background column '{resolved_column}' was not found in the workbook."
                )
        background_genes = {
            gene
            for gene in bg_df[resolved_column].map(normalise_gene_symbol).dropna().tolist()
            if gene is not None
        }
        return background_genes, f"{background_file}:{background_sheet}:{resolved_column}"

    bg_df = pd.read_csv(background_file, sep=None, engine="python", header=None)
    if bg_df.shape[1] == 1:
        series = bg_df.iloc[:, 0]
    elif background_column is not None:
        header_df = pd.read_csv(background_file, sep=None, engine="python")
        if background_column not in header_df.columns:
            raise ValueError(
                f"Background column '{background_column}' was not found in the file."
            )
        series = header_df[background_column]
    else:
        raise ValueError(
            "The background text file has multiple columns. Provide --background_column "
            "or simplify the file to a single gene column."
        )

    background_genes = {
        gene for gene in series.map(normalise_gene_symbol).dropna().tolist() if gene is not None
    }
    return background_genes, str(background_file)


def benjamini_hochberg(p_values: Sequence[float]) -> np.ndarray:
    """Apply Benjamini-Hochberg correction."""
    p_values_array = np.asarray(p_values, dtype=float)
    n_tests = len(p_values_array)
    order = np.argsort(p_values_array)
    ranked = p_values_array[order]
    adjusted = np.empty(n_tests, dtype=float)
    running_min = 1.0

    for i in range(n_tests - 1, -1, -1):
        rank = i + 1
        candidate = ranked[i] * n_tests / rank
        running_min = min(running_min, candidate)
        adjusted[i] = running_min

    restored = np.empty(n_tests, dtype=float)
    restored[order] = np.clip(adjusted, 0.0, 1.0)
    return restored


def safe_fold_enrichment(
    overlap: int,
    set_size: int,
    reference_size: int,
    background_size: int,
) -> float:
    """Calculate fold enrichment safely."""
    if set_size == 0 or background_size == 0 or reference_size == 0:
        return float("nan")
    set_rate = overlap / set_size
    background_rate = reference_size / background_size
    if background_rate == 0:
        return float("nan")
    return set_rate / background_rate


def odds_ratio_confidence_interval(
    a: int,
    b: int,
    c: int,
    d: int,
) -> Tuple[float, float]:
    """Approximate a 95% confidence interval for the odds ratio.

    The Haldane-Anscombe correction is used when a cell is zero.
    """
    a_adj, b_adj, c_adj, d_adj = map(float, (a, b, c, d))
    if min(a_adj, b_adj, c_adj, d_adj) == 0.0:
        a_adj += 0.5
        b_adj += 0.5
        c_adj += 0.5
        d_adj += 0.5

    odds_ratio = (a_adj * d_adj) / (b_adj * c_adj)
    se = math.sqrt((1 / a_adj) + (1 / b_adj) + (1 / c_adj) + (1 / d_adj))
    lower = math.exp(math.log(odds_ratio) - 1.96 * se)
    upper = math.exp(math.log(odds_ratio) + 1.96 * se)
    return lower, upper


def build_validation_reference_set(
    gnomad_df: pd.DataFrame,
    analysis_background: Set[str],
    constraint_mode: str,
    loeuf_max: float,
    percentile_max: float,
) -> Tuple[Set[str], pd.DataFrame, str]:
    """Create the gnomAD-derived validation reference set."""
    eligible_df = gnomad_df.loc[
        gnomad_df["gene_symbol"].isin(analysis_background) & gnomad_df["loeuf"].notna()
    ].copy()

    if constraint_mode == "loeuf_cutoff":
        reference_df = eligible_df.loc[eligible_df["loeuf"] <= loeuf_max].copy()
        description = f"LOEUF <= {loeuf_max}"
        return set(reference_df["gene_symbol"]), reference_df, description

    percentile_series = eligible_df["loeuf"].rank(method="average", pct=True) * 100.0
    eligible_df["derived_loeuf_percentile"] = percentile_series
    reference_df = eligible_df.loc[
        eligible_df["derived_loeuf_percentile"] <= percentile_max
    ].copy()
    description = f"Lowest {percentile_max}% of LOEUF values within the analysis background"
    return set(reference_df["gene_symbol"]), reference_df, description


def analyse_gene_sets(
    gene_sets_dict: Dict[str, Set[str]],
    analysis_background: Set[str],
    reference_genes: Set[str],
    gnomad_df: pd.DataFrame,
) -> Tuple[pd.DataFrame, pd.DataFrame, Dict[str, pd.DataFrame]]:
    """Run overlap and Fisher enrichment analysis for each gene set."""
    overlap_rows = []
    fisher_rows = []
    overlap_tables: Dict[str, pd.DataFrame] = {}

    gnomad_indexed = gnomad_df.set_index("gene_symbol", drop=False)
    background_size = len(analysis_background)
    reference_size = len(reference_genes)

    for gene_set_name, raw_genes in gene_sets_dict.items():
        genes_in_background = raw_genes & analysis_background
        overlap_genes = genes_in_background & reference_genes

        a = len(overlap_genes)
        b = len(genes_in_background) - a
        c = reference_size - a
        d = background_size - a - b - c

        if min(a, b, c, d) < 0:
            raise ValueError(
                f"Negative cell count encountered for gene set {gene_set_name}. "
                "Please check the background universe and gene-set inputs."
            )

        odds_ratio, p_value = fisher_exact([[a, b], [c, d]], alternative="greater")
        fold_enrichment = safe_fold_enrichment(a, len(genes_in_background), reference_size, background_size)
        ci_low, ci_high = odds_ratio_confidence_interval(a, b, c, d)

        overlap_rows.append(
            {
                "gene_set": gene_set_name,
                "raw_gene_set_size": len(raw_genes),
                "gene_set_size_in_analysis_background": len(genes_in_background),
                "gnomad_reference_overlap": a,
                "gnomad_reference_size": reference_size,
                "analysis_background_size": background_size,
                "genes_dropped_not_in_background_or_without_usable_gnomad": len(raw_genes) - len(genes_in_background),
            }
        )

        fisher_rows.append(
            {
                "gene_set": gene_set_name,
                "gene_set_size_in_analysis_background": len(genes_in_background),
                "gnomad_reference_overlap": a,
                "gnomad_reference_size": reference_size,
                "analysis_background_size": background_size,
                "odds_ratio": odds_ratio,
                "odds_ratio_ci95_low": ci_low,
                "odds_ratio_ci95_high": ci_high,
                "fold_enrichment": fold_enrichment,
                "p_value_fisher_greater": p_value,
                "a_overlap": a,
                "b_set_not_reference": b,
                "c_reference_not_set": c,
                "d_neither": d,
            }
        )

        if overlap_genes:
            overlap_df = gnomad_indexed.loc[sorted(overlap_genes)].copy()
        else:
            overlap_df = pd.DataFrame(columns=gnomad_df.columns)
        overlap_df.insert(0, "gene_set", gene_set_name)
        overlap_tables[gene_set_name] = overlap_df.reset_index(drop=True)

    overlap_summary_df = pd.DataFrame(overlap_rows)
    fisher_df = pd.DataFrame(fisher_rows)
    fisher_df["fdr_bh"] = benjamini_hochberg(fisher_df["p_value_fisher_greater"].tolist())
    fisher_df = fisher_df.sort_values(["fdr_bh", "p_value_fisher_greater", "gene_set"]).reset_index(drop=True)
    overlap_summary_df = overlap_summary_df.merge(
        fisher_df[["gene_set", "fold_enrichment", "p_value_fisher_greater", "fdr_bh"]],
        on="gene_set",
        how="left",
    )
    return overlap_summary_df, fisher_df, overlap_tables


def sanitise_filename(text: str) -> str:
    """Create a filesystem-safe filename fragment."""
    text = re.sub(r"[^A-Za-z0-9._-]+", "_", text)
    return text.strip("_")


def write_results_paragraph(
    fisher_df: pd.DataFrame,
    constraint_description: str,
    background_label: str,
    output_path: Path,
) -> None:
    """Write a short manuscript-ready Results paragraph."""
    if fisher_df.empty:
        text = (
            "No gene sets were analysed successfully, so no Results paragraph could "
            "be generated."
        )
        output_path.write_text(text)
        return

    ranked = fisher_df.sort_values(["fdr_bh", "fold_enrichment"], ascending=[True, False])
    summary_parts = []
    for _, row in ranked.iterrows():
        gene_set = row["gene_set"]
        overlap = int(row["gnomad_reference_overlap"])
        set_size = int(row["gene_set_size_in_analysis_background"])
        fold = row["fold_enrichment"]
        p_value = row["p_value_fisher_greater"]
        fdr = row["fdr_bh"]
        summary_parts.append(
            f"{gene_set} ({overlap}/{set_size} genes; fold-enrichment {fold:.2f}; "
            f"Fisher one-sided P = {p_value:.3e}; FDR = {fdr:.3e})"
        )

    paragraph = (
        "As a final orthogonal validation step, we tested whether prioritised gene "
        f"sets were enriched for gnomAD constraint-defined genes ({constraint_description}) "
        f"within the agreed manuscript background universe intersected with genes represented in gnomAD "
        f"({background_label}). "
        + " ; ".join(summary_parts)
        + ". These results were used only as an external validation layer and were not part of the identification or prioritisation framework."
    )
    output_path.write_text(paragraph)


def make_figure(fisher_df: pd.DataFrame, output_path: Path) -> None:
    """Create a simple supplementary bar plot of fold enrichment."""
    if fisher_df.empty:
        return

    plot_df = fisher_df.sort_values("fold_enrichment", ascending=True).copy()
    y_positions = np.arange(plot_df.shape[0])

    fig, ax = plt.subplots(figsize=(8, max(3, 0.6 * plot_df.shape[0])))
    ax.barh(y_positions, plot_df["fold_enrichment"])
    ax.set_yticks(y_positions)
    ax.set_yticklabels(plot_df["gene_set"])
    ax.set_xlabel("Fold enrichment")
    ax.set_ylabel("Gene set")
    ax.set_title("gnomAD constraint enrichment across analysed gene sets")

    for idx, (_, row) in enumerate(plot_df.iterrows()):
        label = f"P={row['p_value_fisher_greater']:.2e}; FDR={row['fdr_bh']:.2e}"
        ax.text(row["fold_enrichment"], idx, f"  {label}", va="center")

    fig.tight_layout()
    fig.savefig(output_path, dpi=300)
    plt.close(fig)


def write_run_metadata(
    output_path: Path,
    args: argparse.Namespace,
    background_label: str,
    constraint_description: str,
    analysis_background_size: int,
    reference_size: int,
) -> None:
    """Write a small metadata file describing the run."""
    lines = [
        f"gnomad_constraint\t{args.gnomad_constraint}",
        f"gene_list_workbook\t{args.gene_list_workbook}",
        f"gene_list_sheet\t{args.gene_list_sheet}",
        f"gene_sets\t{';'.join(args.gene_sets)}",
        f"background_source\t{background_label}",
        f"constraint_mode\t{args.constraint_mode}",
        f"constraint_definition\t{constraint_description}",
        f"analysis_background_size\t{analysis_background_size}",
        f"gnomad_reference_size\t{reference_size}",
    ]
    if args.percentile_file:
        lines.append(f"percentile_file\t{args.percentile_file}")
    output_path.write_text("\n".join(lines) + "\n")


def main() -> None:
    """Run the validation workflow."""
    args = parse_args()
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    gnomad_df = load_gnomad_constraint_table(
        file_path=args.gnomad_constraint,
        gene_column=args.gnomad_gene_column,
        loeuf_column=args.gnomad_loeuf_column,
    )

    gene_sets_dict = load_gene_lists_from_workbook(
        workbook_path=args.gene_list_workbook,
        sheet_name=args.gene_list_sheet,
        gene_sets=args.gene_sets,
    )

    background_genes, background_label = load_background_genes(
        background_file=args.background_file,
        background_sheet=args.background_sheet,
        background_column=args.background_column,
        gene_sets_dict=gene_sets_dict,
        allow_union_background=args.allow_union_background,
    )

    eligible_gnomad_genes = set(
        gnomad_df.loc[gnomad_df["loeuf"].notna(), "gene_symbol"].tolist()
    )
    analysis_background = background_genes & eligible_gnomad_genes
    if not analysis_background:
        raise ValueError(
            "The final analysis background is empty after intersecting the supplied "
            "background universe with gnomAD genes carrying a usable LOEUF value."
        )

    reference_genes, reference_df, constraint_description = build_validation_reference_set(
        gnomad_df=gnomad_df,
        analysis_background=analysis_background,
        constraint_mode=args.constraint_mode,
        loeuf_max=args.loeuf_max,
        percentile_max=args.percentile_max,
    )

    overlap_summary_df, fisher_df, overlap_tables = analyse_gene_sets(
        gene_sets_dict=gene_sets_dict,
        analysis_background=analysis_background,
        reference_genes=reference_genes,
        gnomad_df=gnomad_df,
    )

    overlap_summary_df.to_csv(
        out_dir / "gnomAD_validation_overlap_summary.tsv",
        sep="\t",
        index=False,
    )
    fisher_df.to_csv(
        out_dir / "gnomAD_validation_fisher_results.tsv",
        sep="\t",
        index=False,
    )
    reference_df.sort_values(["loeuf", "gene_symbol"]).to_csv(
        out_dir / "gnomAD_validation_reference_gene_set.tsv",
        sep="\t",
        index=False,
    )

    if args.write_per_set_overlap_files:
        overlap_dir = out_dir / "per_set_overlap_files"
        overlap_dir.mkdir(exist_ok=True)
        for gene_set_name, overlap_df in overlap_tables.items():
            overlap_df.to_csv(
                overlap_dir / f"{sanitise_filename(gene_set_name)}_gnomAD_overlap.tsv",
                sep="\t",
                index=False,
            )

    write_results_paragraph(
        fisher_df=fisher_df,
        constraint_description=constraint_description,
        background_label=background_label,
        output_path=out_dir / "gnomAD_validation_results_paragraph.txt",
    )

    if args.make_figure:
        make_figure(
            fisher_df=fisher_df,
            output_path=out_dir / "gnomAD_constraint_enrichment_barplot.png",
        )

    write_run_metadata(
        output_path=out_dir / "gnomAD_validation_run_metadata.tsv",
        args=args,
        background_label=background_label,
        constraint_description=constraint_description,
        analysis_background_size=len(analysis_background),
        reference_size=len(reference_genes),
    )

    print("Run completed successfully.")
    print(f"Analysis background size: {len(analysis_background)}")
    print(f"gnomAD reference size: {len(reference_genes)}")
    print(f"Constraint definition: {constraint_description}")
    print(f"Output directory: {out_dir}")


if __name__ == "__main__":
    main()
