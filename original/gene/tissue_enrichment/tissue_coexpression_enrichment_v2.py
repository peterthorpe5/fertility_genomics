#!/usr/bin/env python3
"""
Test non-testicular tissue co-expression enrichment for sperm-associated gene sets.

This script is intended to help answer questions such as whether sperm-associated
or testis-prioritised gene sets show more residual expression in brain or other
non-testicular tissues than expected from an agreed background universe.

The script expects a wide gene-by-tissue expression matrix, typically a GTEx
median TPM table, with one row per gene and one column per tissue. It then:

1. Loads one or more gene sets from a workbook column or TSV file.
2. Intersects the selected gene sets with the supplied background universe and
   the expression matrix.
3. Converts tissue expression into a binary presence/absence call using a user-
   defined TPM threshold.
4. Tests enrichment of expression in each non-excluded tissue using both a
   one-sided Fisher exact test and an empirical permutation test.
5. Optionally evaluates a collapsed "Brain_any" meta-category if GTEx brain
   subregion columns are present.
6. Writes clean TSV outputs and optional PDF figures.

All outputs are tab-separated. No comma-separated outputs are written.
"""

from __future__ import annotations

import argparse
import math
import re
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
from matplotlib import pyplot as plt
from openpyxl import load_workbook
from scipy.stats import fisher_exact


DEFAULT_GENE_METADATA_COLUMNS: Tuple[str, ...] = (
    "gene",
    "gene_name",
    "gene_symbol",
    "symbol",
    "hgnc_symbol",
    "hgnc_symbol_norm",
    "gene_id",
    "ensembl_gene_id",
)


DEFAULT_EXCLUDE_SYMBOL_REGEX = ""


def parse_args() -> argparse.Namespace:
    """
    Parse command-line arguments.

    Returns:
        Parsed argument namespace.
    """
    parser = argparse.ArgumentParser(
        description=(
            "Assess whether sperm-associated gene sets show enrichment of "
            "residual expression in specific non-testicular tissues."
        )
    )
    parser.add_argument(
        "--tissue_matrix_tsv",
        required=True,
        help=(
            "Wide gene-by-tissue matrix in TSV format. One row per gene and "
            "one column per tissue. GTEx tissue medians are a good input."
        ),
    )
    parser.add_argument(
        "--matrix_gene_column",
        default="gene_name",
        help="Gene symbol column in the tissue matrix.",
    )
    parser.add_argument(
        "--gene_list_workbook",
        default="",
        help="Optional workbook containing gene-set columns.",
    )
    parser.add_argument(
        "--gene_list_sheet",
        default="Gene_Lists",
        help="Worksheet name if using --gene_list_workbook.",
    )
    parser.add_argument(
        "--gene_sets",
        nargs="*",
        default=[],
        help="Gene-set column names to analyse from the workbook.",
    )
    parser.add_argument(
        "--gene_list_tsv",
        default="",
        help=(
            "Optional TSV containing a single gene list. Use this instead of "
            "--gene_list_workbook for a one-off analysis."
        ),
    )
    parser.add_argument(
        "--gene_list_tsv_column",
        default="gene",
        help="Gene symbol column name in --gene_list_tsv.",
    )
    parser.add_argument(
        "--single_gene_set_name",
        default="input_gene_set",
        help="Name used if --gene_list_tsv is supplied.",
    )
    parser.add_argument(
        "--background_file",
        default="",
        help=(
            "Optional background universe TSV. If omitted, the full tissue "
            "matrix gene universe is used."
        ),
    )
    parser.add_argument(
        "--background_column",
        default="gene_name",
        help="Gene symbol column in the background universe file.",
    )
    parser.add_argument(
        "--background_filter_column",
        default="",
        help=(
            "Optional column in the background TSV used to keep only a subset "
            "of rows, for example a biotype column."
        ),
    )
    parser.add_argument(
        "--background_filter_values",
        nargs="*",
        default=[],
        help=(
            "Values to retain in --background_filter_column. Useful if the "
            "background file contains both protein-coding and non-coding genes."
        ),
    )
    parser.add_argument(
        "--exclude_gene_symbol_regex",
        default=DEFAULT_EXCLUDE_SYMBOL_REGEX,
        help=(
            "Optional regular expression used to exclude gene symbols from the "
            "matrix, background, and gene sets after normalisation. This is "
            "useful for removing likely non-coding or placeholder symbols."
        ),
    )
    parser.add_argument(
        "--gene_metadata_columns",
        nargs="*",
        default=list(DEFAULT_GENE_METADATA_COLUMNS),
        help=(
            "Columns in the tissue matrix that are metadata rather than "
            "tissue-expression columns."
        ),
    )
    parser.add_argument(
        "--tissue_columns",
        nargs="*",
        default=[],
        help=(
            "Optional explicit list of tissue columns. If omitted, all columns "
            "other than the gene metadata columns are treated as tissues."
        ),
    )
    parser.add_argument(
        "--exclude_tissues",
        nargs="*",
        default=["Testis"],
        help="Tissues to exclude from the non-testicular enrichment analysis.",
    )
    parser.add_argument(
        "--expression_threshold",
        type=float,
        default=1.0,
        help=(
            "TPM threshold used to call a gene as expressed in a tissue. "
            "Defaults to 1.0."
        ),
    )
    parser.add_argument(
        "--permutations",
        type=int,
        default=5000,
        help="Number of permutations for empirical enrichment testing.",
    )
    parser.add_argument(
        "--random_seed",
        type=int,
        default=42,
        help="Random seed for permutation sampling.",
    )
    parser.add_argument(
        "--make_figures",
        action="store_true",
        help="If set, write one PDF bar plot per gene set.",
    )
    parser.add_argument(
        "--top_n_tissues_in_plot",
        type=int,
        default=15,
        help="Number of top enriched tissues to show in each PDF figure.",
    )
    parser.add_argument(
        "--out_dir",
        required=True,
        help="Output directory for TSV summaries and optional figures.",
    )
    return parser.parse_args()


def normalise_gene_symbol(value: object) -> str:
    """
    Normalise a gene symbol for stable matching.

    Args:
        value: Raw input value.

    Returns:
        Upper-cased, stripped symbol, or an empty string.
    """
    if pd.isna(value):
        return ""
    return str(value).strip().upper()


def compile_optional_regex(pattern: str) -> Optional[re.Pattern[str]]:
    """
    Compile an optional regular expression.

    Args:
        pattern: Pattern string, or an empty string.

    Returns:
        Compiled regular expression, or ``None`` if no pattern was supplied.
    """
    if pattern.strip() == "":
        return None
    return re.compile(pattern, flags=re.IGNORECASE)


def keep_symbol(symbol: str, exclude_regex: Optional[re.Pattern[str]]) -> bool:
    """
    Decide whether a normalised gene symbol should be retained.

    Args:
        symbol: Normalised gene symbol.
        exclude_regex: Optional exclusion pattern.

    Returns:
        ``True`` if the symbol should be retained.
    """
    if symbol == "":
        return False
    if exclude_regex is None:
        return True
    return exclude_regex.search(symbol) is None


def deduplicate_symbol_list(
    symbols: Iterable[str],
    exclude_regex: Optional[re.Pattern[str]],
) -> List[str]:
    """
    Deduplicate and optionally filter a gene-symbol iterable.

    Args:
        symbols: Input symbols.
        exclude_regex: Optional exclusion pattern.

    Returns:
        Sorted list of unique retained symbols.
    """
    return sorted({symbol for symbol in symbols if keep_symbol(symbol, exclude_regex)})


def benjamini_hochberg(p_values: Sequence[float]) -> np.ndarray:
    """
    Apply Benjamini-Hochberg false-discovery-rate correction.

    Args:
        p_values: Iterable of p-values.

    Returns:
        NumPy array of adjusted q-values in the original order.
    """
    p_array = np.asarray(p_values, dtype=float)
    n_tests = p_array.size
    if n_tests == 0:
        return np.asarray([], dtype=float)

    order = np.argsort(p_array)
    ranks = np.arange(1, n_tests + 1, dtype=float)
    ranked_p = p_array[order]
    ranked_q = ranked_p * n_tests / ranks
    ranked_q = np.minimum.accumulate(ranked_q[::-1])[::-1]
    ranked_q = np.clip(ranked_q, a_min=0.0, a_max=1.0)

    q_array = np.empty_like(ranked_q)
    q_array[order] = ranked_q
    return q_array


def load_gene_set_workbook(
    workbook_path: Path,
    sheet_name: str,
    gene_sets: Sequence[str],
    exclude_regex: Optional[re.Pattern[str]],
) -> Dict[str, List[str]]:
    """
    Load one or more gene-set columns from a workbook.

    Args:
        workbook_path: Path to the workbook.
        sheet_name: Worksheet name.
        gene_sets: Column names to extract.

    Returns:
        Dictionary mapping gene-set names to gene lists.
    """
    workbook = load_workbook(filename=str(workbook_path), read_only=True, data_only=True)
    if sheet_name not in workbook.sheetnames:
        raise ValueError(
            f"Worksheet '{sheet_name}' was not found in {workbook_path}. "
            f"Available sheets: {workbook.sheetnames}"
        )

    worksheet = workbook[sheet_name]
    rows = worksheet.iter_rows(values_only=True)
    header = next(rows)
    if header is None:
        raise ValueError(f"Worksheet '{sheet_name}' is empty.")

    header_map = {str(value).strip(): idx for idx, value in enumerate(header) if value is not None}

    missing = [name for name in gene_sets if name not in header_map]
    if missing:
        raise ValueError(
            f"The following gene-set columns were not found in '{sheet_name}': {missing}"
        )

    gene_set_dict: Dict[str, List[str]] = {name: [] for name in gene_sets}
    for row in rows:
        for gene_set_name in gene_sets:
            idx = header_map[gene_set_name]
            if idx >= len(row):
                continue
            symbol = normalise_gene_symbol(row[idx])
            if symbol:
                gene_set_dict[gene_set_name].append(symbol)

    return {
        gene_set_name: deduplicate_symbol_list(symbols, exclude_regex)
        for gene_set_name, symbols in gene_set_dict.items()
    }


def load_single_gene_list(
    gene_list_tsv: Path,
    column_name: str,
    exclude_regex: Optional[re.Pattern[str]],
) -> List[str]:
    """
    Load a single gene list from a TSV file.

    Args:
        gene_list_tsv: TSV path.
        column_name: Gene-symbol column.

    Returns:
        List of normalised gene symbols.
    """
    frame = pd.read_csv(gene_list_tsv, sep="\t", dtype=str)
    if column_name not in frame.columns:
        raise ValueError(
            f"Column '{column_name}' was not found in {gene_list_tsv}. "
            f"Available columns: {list(frame.columns)}"
        )
    symbols = frame[column_name].map(normalise_gene_symbol)
    return deduplicate_symbol_list(symbols, exclude_regex)


def load_background_genes(
    background_file: Optional[Path],
    background_column: str,
    default_genes: Iterable[str],
    exclude_regex: Optional[re.Pattern[str]],
    filter_column: str,
    filter_values: Sequence[str],
) -> List[str]:
    """
    Load a background universe.

    Args:
        background_file: Optional TSV with background genes.
        background_column: Gene symbol column in the background file.
        default_genes: Fallback gene iterable if no file is supplied.

    Returns:
        List of normalised background genes.
    """
    if background_file is None:
        return sorted({normalise_gene_symbol(gene) for gene in default_genes if normalise_gene_symbol(gene)})

    frame = pd.read_csv(background_file, sep="\t", dtype=str)
    if background_column not in frame.columns:
        raise ValueError(
            f"Background column '{background_column}' was not found in {background_file}. "
            f"Available columns: {list(frame.columns)}"
        )

    symbols = frame[background_column].map(normalise_gene_symbol)
    return sorted({symbol for symbol in symbols if symbol})


def load_tissue_matrix(
    matrix_path: Path,
    gene_column: str,
    gene_metadata_columns: Sequence[str],
    tissue_columns: Sequence[str],
    exclude_regex: Optional[re.Pattern[str]],
) -> Tuple[pd.DataFrame, List[str]]:
    """
    Load and tidy the wide tissue-expression matrix.

    Args:
        matrix_path: Matrix path.
        gene_column: Gene symbol column.
        gene_metadata_columns: Metadata columns to exclude.
        tissue_columns: Optional explicit list of tissue columns.

    Returns:
        Tuple of cleaned matrix and the list of tissue columns used.
    """
    frame = pd.read_csv(matrix_path, sep="\t", dtype=str)
    if gene_column not in frame.columns:
        raise ValueError(
            f"Matrix gene column '{gene_column}' was not found in {matrix_path}. "
            f"Available columns: {list(frame.columns)}"
        )

    frame = frame.copy()
    frame[gene_column] = frame[gene_column].map(normalise_gene_symbol)
    frame = frame.loc[frame[gene_column].map(lambda symbol: keep_symbol(symbol, exclude_regex))].copy()

    if tissue_columns:
        missing = [column for column in tissue_columns if column not in frame.columns]
        if missing:
            raise ValueError(
                f"The following tissue columns were not found in {matrix_path}: {missing}"
            )
        selected_tissue_columns = list(tissue_columns)
    else:
        metadata_set = set(gene_metadata_columns)
        metadata_set.add(gene_column)
        selected_tissue_columns = [
            column for column in frame.columns if column not in metadata_set
        ]

    if not selected_tissue_columns:
        raise ValueError("No tissue columns were identified in the matrix.")

    for column in selected_tissue_columns:
        frame[column] = pd.to_numeric(frame[column], errors="coerce")

    frame = frame[[gene_column] + selected_tissue_columns].copy()
    frame = frame.dropna(how="all", subset=selected_tissue_columns)
    frame = frame.groupby(gene_column, as_index=False)[selected_tissue_columns].max()

    return frame, selected_tissue_columns


def identify_brain_columns(tissue_columns: Sequence[str]) -> List[str]:
    """
    Identify GTEx-style brain-region columns.

    Args:
        tissue_columns: Tissue column names.

    Returns:
        List of columns interpreted as brain regions.
    """
    brain_columns = [column for column in tissue_columns if column.startswith("Brain")]
    return brain_columns


def run_permutation_counts(
    background_matrix: np.ndarray,
    set_size: int,
    permutations: int,
    rng: np.random.Generator,
) -> np.ndarray:
    """
    Generate permutation counts for tissue-expression enrichment.

    Args:
        background_matrix: Boolean matrix with rows as background genes and
            columns as tissues.
        set_size: Size of the gene set being tested.
        permutations: Number of permutations.
        rng: NumPy random generator.

    Returns:
        Integer array of shape (permutations, n_tissues).
    """
    n_background = background_matrix.shape[0]
    n_tissues = background_matrix.shape[1]
    permuted_counts = np.zeros((permutations, n_tissues), dtype=int)

    for idx in range(permutations):
        sample_idx = rng.choice(n_background, size=set_size, replace=False)
        permuted_counts[idx, :] = background_matrix[sample_idx, :].sum(axis=0)

    return permuted_counts


def summarise_tissue_enrichment(
    gene_set_name: str,
    gene_set_genes: Sequence[str],
    background_genes: Sequence[str],
    matrix_frame: pd.DataFrame,
    gene_column: str,
    tissue_columns: Sequence[str],
    expression_threshold: float,
    permutations: int,
    random_seed: int,
) -> pd.DataFrame:
    """
    Calculate tissue-expression enrichment statistics for one gene set.

    Args:
        gene_set_name: Name of the gene set.
        gene_set_genes: Genes in the set.
        background_genes: Background universe.
        matrix_frame: Cleaned tissue matrix.
        gene_column: Gene symbol column.
        tissue_columns: Tissues to evaluate.
        expression_threshold: TPM threshold for a binary expression call.
        permutations: Number of permutations.
        random_seed: Random seed.

    Returns:
        Per-tissue results table.
    """
    background_gene_set = set(background_genes)
    frame = matrix_frame.loc[matrix_frame[gene_column].isin(background_gene_set)].copy()

    matrix_genes = frame[gene_column].tolist()
    matrix_gene_to_index = {gene: idx for idx, gene in enumerate(matrix_genes)}

    set_genes_intersected = [
        gene for gene in sorted(set(gene_set_genes)) if gene in matrix_gene_to_index
    ]
    if not set_genes_intersected:
        raise ValueError(
            f"After intersection with the matrix and background, gene set "
            f"'{gene_set_name}' has zero genes."
        )

    set_indices = np.asarray([matrix_gene_to_index[gene] for gene in set_genes_intersected], dtype=int)
    background_bool = (frame[list(tissue_columns)].to_numpy(dtype=float) >= expression_threshold)

    observed_counts = background_bool[set_indices, :].sum(axis=0)
    background_counts = background_bool.sum(axis=0)
    n_set = len(set_genes_intersected)
    n_background = background_bool.shape[0]

    rng = np.random.default_rng(random_seed)
    permuted_counts = run_permutation_counts(
        background_matrix=background_bool,
        set_size=n_set,
        permutations=permutations,
        rng=rng,
    )
    perm_mean = permuted_counts.mean(axis=0)
    perm_sd = permuted_counts.std(axis=0, ddof=1)

    fisher_p_values: List[float] = []
    empirical_p_values: List[float] = []
    result_rows: List[Dict[str, object]] = []

    for idx, tissue in enumerate(tissue_columns):
        observed_k = int(observed_counts[idx])
        background_k = int(background_counts[idx])
        observed_not = n_set - observed_k
        background_not = n_background - background_k

        contingency = np.asarray(
            [
                [observed_k, observed_not],
                [background_k - observed_k, background_not - observed_not],
            ],
            dtype=int,
        )

        if np.any(contingency < 0):
            raise ValueError(
                f"Negative contingency cell encountered for tissue '{tissue}' in set '{gene_set_name}'."
            )

        odds_ratio, fisher_p = fisher_exact(contingency, alternative="greater")
        fisher_p_values.append(float(fisher_p))

        empirical_p = (1.0 + float(np.sum(permuted_counts[:, idx] >= observed_k))) / (1.0 + permutations)
        empirical_p_values.append(empirical_p)

        observed_prop = observed_k / n_set if n_set > 0 else math.nan
        background_prop = background_k / n_background if n_background > 0 else math.nan
        if background_prop > 0:
            fold_enrichment = observed_prop / background_prop
        else:
            fold_enrichment = math.nan

        if perm_sd[idx] > 0:
            z_score = (observed_k - perm_mean[idx]) / perm_sd[idx]
        else:
            z_score = math.nan

        result_rows.append(
            {
                "gene_set": gene_set_name,
                "tissue": tissue,
                "set_size": n_set,
                "background_size": n_background,
                "observed_expressed": observed_k,
                "background_expressed": background_k,
                "observed_prop": observed_prop,
                "background_prop": background_prop,
                "fold_enrichment": fold_enrichment,
                "odds_ratio": odds_ratio,
                "fisher_p": fisher_p,
                "empirical_p": empirical_p,
                "perm_mean": float(perm_mean[idx]),
                "perm_sd": float(perm_sd[idx]),
                "perm_z_score": z_score,
            }
        )

    result_frame = pd.DataFrame(result_rows)
    result_frame["fisher_fdr"] = benjamini_hochberg(result_frame["fisher_p"].to_numpy())
    result_frame["empirical_fdr"] = benjamini_hochberg(result_frame["empirical_p"].to_numpy())
    result_frame = result_frame.sort_values(
        by=["empirical_fdr", "fisher_fdr", "fold_enrichment", "observed_expressed"],
        ascending=[True, True, False, False],
    ).reset_index(drop=True)
    return result_frame


def summarise_brain_meta_category(
    results_frame: pd.DataFrame,
    brain_columns: Sequence[str],
    gene_set_name: str,
    gene_set_genes: Sequence[str],
    background_genes: Sequence[str],
    matrix_frame: pd.DataFrame,
    gene_column: str,
    expression_threshold: float,
    permutations: int,
    random_seed: int,
) -> Optional[pd.DataFrame]:
    """
    Summarise an aggregated Brain_any meta-category.

    Args:
        results_frame: Per-tissue results frame.
        brain_columns: Brain-region columns.
        gene_set_name: Name of the gene set.
        gene_set_genes: Genes in the set.
        background_genes: Background genes.
        matrix_frame: Cleaned tissue matrix.
        gene_column: Gene symbol column.
        expression_threshold: TPM threshold.
        permutations: Number of permutations.
        random_seed: Random seed.

    Returns:
        One-row DataFrame for Brain_any, or None if no brain columns exist.
    """
    if not brain_columns:
        return None

    frame = matrix_frame.loc[matrix_frame[gene_column].isin(set(background_genes))].copy()
    matrix_genes = frame[gene_column].tolist()
    matrix_gene_to_index = {gene: idx for idx, gene in enumerate(matrix_genes)}
    set_genes_intersected = [
        gene for gene in sorted(set(gene_set_genes)) if gene in matrix_gene_to_index
    ]
    if not set_genes_intersected:
        return None

    set_indices = np.asarray([matrix_gene_to_index[gene] for gene in set_genes_intersected], dtype=int)
    brain_bool = (
        frame[list(brain_columns)].to_numpy(dtype=float) >= expression_threshold
    ).any(axis=1)

    observed_k = int(brain_bool[set_indices].sum())
    background_k = int(brain_bool.sum())
    n_set = len(set_genes_intersected)
    n_background = brain_bool.shape[0]

    contingency = np.asarray(
        [
            [observed_k, n_set - observed_k],
            [background_k - observed_k, (n_background - background_k) - (n_set - observed_k)],
        ],
        dtype=int,
    )
    odds_ratio, fisher_p = fisher_exact(contingency, alternative="greater")

    rng = np.random.default_rng(random_seed)
    perm_counts = np.zeros(permutations, dtype=int)
    for idx in range(permutations):
        sample_idx = rng.choice(n_background, size=n_set, replace=False)
        perm_counts[idx] = int(brain_bool[sample_idx].sum())

    empirical_p = (1.0 + float(np.sum(perm_counts >= observed_k))) / (1.0 + permutations)
    perm_mean = float(perm_counts.mean())
    perm_sd = float(perm_counts.std(ddof=1))
    if perm_sd > 0:
        z_score = (observed_k - perm_mean) / perm_sd
    else:
        z_score = math.nan

    observed_prop = observed_k / n_set if n_set > 0 else math.nan
    background_prop = background_k / n_background if n_background > 0 else math.nan
    if background_prop > 0:
        fold_enrichment = observed_prop / background_prop
    else:
        fold_enrichment = math.nan

    return pd.DataFrame(
        [
            {
                "gene_set": gene_set_name,
                "tissue": "Brain_any",
                "set_size": n_set,
                "background_size": n_background,
                "observed_expressed": observed_k,
                "background_expressed": background_k,
                "observed_prop": observed_prop,
                "background_prop": background_prop,
                "fold_enrichment": fold_enrichment,
                "odds_ratio": odds_ratio,
                "fisher_p": fisher_p,
                "empirical_p": empirical_p,
                "perm_mean": perm_mean,
                "perm_sd": perm_sd,
                "perm_z_score": z_score,
                "brain_regions_collapsed": ";".join(brain_columns),
            }
        ]
    )


def make_plot(results_frame: pd.DataFrame, output_pdf: Path, top_n: int) -> None:
    """
    Make a simple PDF bar plot of top enriched tissues.

    Args:
        results_frame: Results for one gene set.
        output_pdf: PDF output path.
        top_n: Number of top tissues to display.
    """
    plot_frame = results_frame.copy()
    plot_frame = plot_frame.replace([np.inf, -np.inf], np.nan)
    plot_frame = plot_frame.dropna(subset=["fold_enrichment"])
    plot_frame = plot_frame.sort_values(
        by=["empirical_fdr", "fold_enrichment", "observed_expressed"],
        ascending=[True, False, False],
    ).head(top_n)
    if plot_frame.empty:
        return

    fig_height = max(4.0, 0.35 * len(plot_frame) + 1.5)
    fig, ax = plt.subplots(figsize=(8.5, fig_height))
    ax.barh(plot_frame["tissue"], plot_frame["fold_enrichment"])
    ax.invert_yaxis()
    ax.set_xlabel("Fold enrichment")
    ax.set_ylabel("Non-testicular tissue")
    gene_set_name = str(plot_frame["gene_set"].iloc[0])
    ax.set_title(f"Residual tissue-expression enrichment: {gene_set_name}")
    fig.tight_layout()
    output_pdf.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_pdf)
    plt.close(fig)


def write_run_metadata(
    output_path: Path,
    args: argparse.Namespace,
    tissue_columns: Sequence[str],
    brain_columns: Sequence[str],
    background_size: int,
    n_matrix_rows: int,
    n_matrix_unique_rows: int,
) -> None:
    """
    Write a compact run-metadata TSV.

    Args:
        output_path: Metadata TSV path.
        args: Parsed arguments.
        tissue_columns: Tissue columns used.
        brain_columns: Brain columns detected.
        background_size: Number of genes in the final background universe.
    """
    metadata = pd.DataFrame(
        [
            {
                "tissue_matrix_tsv": args.tissue_matrix_tsv,
                "matrix_gene_column": args.matrix_gene_column,
                "background_file": args.background_file if args.background_file else "<matrix_universe>",
                "background_column": args.background_column,
                "expression_threshold": args.expression_threshold,
                "permutations": args.permutations,
                "random_seed": args.random_seed,
                "background_size": background_size,
                "n_matrix_rows_after_filters": n_matrix_rows,
                "n_matrix_unique_genes_after_filters": n_matrix_unique_rows,
                "n_tissues_tested": len(tissue_columns),
                "brain_columns_detected": ";".join(brain_columns),
                "exclude_gene_symbol_regex": args.exclude_gene_symbol_regex,
                "background_filter_column": args.background_filter_column,
                "background_filter_values": ";".join(args.background_filter_values),
            }
        ]
    )
    metadata.to_csv(output_path, sep="\t", index=False)


def main() -> None:
    """
    Run the tissue co-expression enrichment workflow.
    """
    args = parse_args()
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    if bool(args.gene_list_workbook) == bool(args.gene_list_tsv):
        raise ValueError(
            "Use exactly one of --gene_list_workbook or --gene_list_tsv."
        )

    exclude_regex = compile_optional_regex(args.exclude_gene_symbol_regex)

    matrix_frame, tissue_columns = load_tissue_matrix(
        matrix_path=Path(args.tissue_matrix_tsv),
        gene_column=args.matrix_gene_column,
        gene_metadata_columns=args.gene_metadata_columns,
        tissue_columns=args.tissue_columns,
        exclude_regex=exclude_regex,
    )

    exclude_set = set(args.exclude_tissues)
    tissue_columns = [column for column in tissue_columns if column not in exclude_set]
    if not tissue_columns:
        raise ValueError("No tissues remain after applying --exclude_tissues.")

    matrix_genes = matrix_frame[args.matrix_gene_column].tolist()
    background_genes = load_background_genes(
        background_file=Path(args.background_file) if args.background_file else None,
        background_column=args.background_column,
        default_genes=matrix_genes,
        exclude_regex=exclude_regex,
        filter_column=args.background_filter_column,
        filter_values=args.background_filter_values,
    )
    background_gene_set = set(background_genes)
    matrix_frame = matrix_frame.loc[
        matrix_frame[args.matrix_gene_column].isin(background_gene_set)
    ].copy()
    matrix_frame = matrix_frame.groupby(args.matrix_gene_column, as_index=False)[tissue_columns].max()

    if args.gene_list_workbook:
        if not args.gene_sets:
            raise ValueError(
                "When using --gene_list_workbook you must also provide --gene_sets."
            )
        gene_set_dict = load_gene_set_workbook(
            workbook_path=Path(args.gene_list_workbook),
            sheet_name=args.gene_list_sheet,
            gene_sets=args.gene_sets,
            exclude_regex=exclude_regex,
        )
    else:
        gene_set_dict = {
            args.single_gene_set_name: load_single_gene_list(
                gene_list_tsv=Path(args.gene_list_tsv),
                column_name=args.gene_list_tsv_column,
                exclude_regex=exclude_regex,
            )
        }

    combined_results: List[pd.DataFrame] = []
    combined_brain_meta: List[pd.DataFrame] = []
    brain_columns = identify_brain_columns(tissue_columns=tissue_columns)

    for offset, (gene_set_name, genes) in enumerate(gene_set_dict.items()):
        result_frame = summarise_tissue_enrichment(
            gene_set_name=gene_set_name,
            gene_set_genes=genes,
            background_genes=background_genes,
            matrix_frame=matrix_frame,
            gene_column=args.matrix_gene_column,
            tissue_columns=tissue_columns,
            expression_threshold=args.expression_threshold,
            permutations=args.permutations,
            random_seed=args.random_seed + offset,
        )
        combined_results.append(result_frame)

        per_set_path = out_dir / f"{gene_set_name}_tissue_expression_enrichment.tsv"
        result_frame.to_csv(per_set_path, sep="\t", index=False)

        brain_meta_frame = summarise_brain_meta_category(
            results_frame=result_frame,
            brain_columns=brain_columns,
            gene_set_name=gene_set_name,
            gene_set_genes=genes,
            background_genes=background_genes,
            matrix_frame=matrix_frame,
            gene_column=args.matrix_gene_column,
            expression_threshold=args.expression_threshold,
            permutations=args.permutations,
            random_seed=args.random_seed + offset,
        )
        if brain_meta_frame is not None:
            brain_meta_path = out_dir / f"{gene_set_name}_brain_any_enrichment.tsv"
            brain_meta_frame.to_csv(brain_meta_path, sep="\t", index=False)
            combined_brain_meta.append(brain_meta_frame)

        if args.make_figures:
            plot_path = out_dir / f"{gene_set_name}_tissue_expression_enrichment.pdf"
            make_plot(
                results_frame=result_frame,
                output_pdf=plot_path,
                top_n=args.top_n_tissues_in_plot,
            )

    combined_frame = pd.concat(combined_results, ignore_index=True)
    combined_frame.to_csv(
        out_dir / "combined_tissue_expression_enrichment.tsv",
        sep="\t",
        index=False,
    )

    if combined_brain_meta:
        brain_meta_combined = pd.concat(combined_brain_meta, ignore_index=True)
        brain_meta_combined["fisher_fdr"] = benjamini_hochberg(
            brain_meta_combined["fisher_p"].to_numpy()
        )
        brain_meta_combined["empirical_fdr"] = benjamini_hochberg(
            brain_meta_combined["empirical_p"].to_numpy()
        )
        brain_meta_combined.to_csv(
            out_dir / "combined_brain_any_enrichment.tsv",
            sep="\t",
            index=False,
        )

    write_run_metadata(
        output_path=out_dir / "tissue_coexpression_enrichment_run_metadata.tsv",
        args=args,
        tissue_columns=tissue_columns,
        brain_columns=brain_columns,
        background_size=matrix_frame.shape[0],
        n_matrix_rows=matrix_frame.shape[0],
        n_matrix_unique_rows=matrix_frame[args.matrix_gene_column].nunique(),
    )


if __name__ == "__main__":
    main()
