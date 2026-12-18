#!/usr/bin/env python3
"""
Collapse a wide GTEx-like tissue matrix to unique gene symbols.

This script is designed for matrices where the first column is a gene symbol
(or another chosen gene identifier) and the remaining columns are numeric tissue
expression values.

Typical use case:
- a GTEx tissue-median matrix has been converted from Ensembl IDs to gene symbols
- multiple rows now share the same symbol
- downstream enrichment analyses expect one row per unique symbol

The script collapses duplicate symbols using a chosen aggregation function
(default: maximum across duplicate rows for each tissue), writes a cleaned TSV,
and writes a summary report describing how many rows/symbols were collapsed.

Outputs are tab-separated.
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path
from typing import List

import numpy as np
import pandas as pd


def parse_args() -> argparse.Namespace:
    """
    Parse command-line arguments.

    Returns:
        Parsed arguments namespace.
    """
    parser = argparse.ArgumentParser(
        description="Collapse a wide tissue matrix to unique gene symbols."
    )
    parser.add_argument(
        "--input_tsv",
        required=True,
        help="Input wide TSV containing one gene identifier column and tissue columns.",
    )
    parser.add_argument(
        "--gene_column",
        required=True,
        help="Column containing gene symbols or IDs to collapse by.",
    )
    parser.add_argument(
        "--output_tsv",
        required=True,
        help="Output TSV with one row per unique gene symbol.",
    )
    parser.add_argument(
        "--summary_tsv",
        required=True,
        help="Output TSV summarising collapse statistics.",
    )
    parser.add_argument(
        "--duplicates_tsv",
        default="",
        help=(
            "Optional TSV to write duplicate-symbol details before collapsing."
        ),
    )
    parser.add_argument(
        "--aggregation",
        default="max",
        choices=["max", "mean", "median"],
        help=(
            "How to combine duplicate rows for each tissue column. "
            "Default: max."
        ),
    )
    parser.add_argument(
        "--uppercase_gene_symbols",
        action="store_true",
        help="If set, uppercase the gene column before collapsing.",
    )
    parser.add_argument(
        "--drop_blank_gene_symbols",
        action="store_true",
        help="If set, drop rows with blank gene symbols before collapsing.",
    )
    parser.add_argument(
        "--exclude_gene_symbol_regex",
        default="",
        help=(
            "Optional regular expression used to exclude matching gene symbols "
            "before collapsing."
        ),
    )
    return parser.parse_args()


def choose_aggregator(aggregation: str) -> str:
    """
    Map user-facing aggregation names to pandas groupby reducers.

    Args:
        aggregation: Aggregation option supplied by the user.

    Returns:
        Pandas-compatible aggregation string.
    """
    mapping = {
        "max": "max",
        "mean": "mean",
        "median": "median",
    }
    return mapping[aggregation]


def main() -> None:
    """
    Collapse the matrix to unique gene symbols and write outputs.
    """
    args = parse_args()

    input_path = Path(args.input_tsv)
    output_path = Path(args.output_tsv)
    summary_path = Path(args.summary_tsv)
    duplicates_path = Path(args.duplicates_tsv) if args.duplicates_tsv else None

    if not input_path.exists():
        raise FileNotFoundError(f"Input file not found: {input_path}")

    df = pd.read_csv(input_path, sep="\t", dtype=str, low_memory=False)
    df.columns = [str(col).strip() for col in df.columns]

    if args.gene_column not in df.columns:
        raise ValueError(
            f"Gene column '{args.gene_column}' was not found in {input_path}. "
            f"Available columns: {list(df.columns)}"
        )

    gene_col = args.gene_column
    df[gene_col] = df[gene_col].fillna("").astype(str).str.strip()

    if args.uppercase_gene_symbols:
        df[gene_col] = df[gene_col].str.upper()

    rows_before = int(df.shape[0])

    if args.drop_blank_gene_symbols:
        df = df.loc[df[gene_col] != ""].copy()

    if args.exclude_gene_symbol_regex.strip() != "":
        pattern = args.exclude_gene_symbol_regex
        df = df.loc[~df[gene_col].str.contains(pattern, regex=True, na=False)].copy()

    rows_after_filters = int(df.shape[0])

    numeric_cols: List[str] = [col for col in df.columns if col != gene_col]

    if len(numeric_cols) == 0:
        raise ValueError("No tissue columns were found after excluding the gene column.")

    for col in numeric_cols:
        df[col] = pd.to_numeric(df[col], errors="coerce")

    duplicate_counts = df[gene_col].value_counts(dropna=False)
    duplicate_symbol_count = int((duplicate_counts > 1).sum())
    duplicated_row_count = int(df.loc[df[gene_col].duplicated(keep=False)].shape[0])

    if duplicates_path is not None:
        dup_df = df.loc[df[gene_col].duplicated(keep=False)].copy()
        if dup_df.shape[0] > 0:
            dup_df.insert(1, "n_rows_for_symbol", dup_df[gene_col].map(duplicate_counts))
        duplicates_path.parent.mkdir(parents=True, exist_ok=True)
        dup_df.to_csv(duplicates_path, sep="\t", index=False)

    aggregator = choose_aggregator(args.aggregation)

    collapsed = (
        df.groupby(gene_col, as_index=False)[numeric_cols]
        .agg(aggregator)
        .copy()
    )

    rows_after_collapse = int(collapsed.shape[0])

    output_path.parent.mkdir(parents=True, exist_ok=True)
    collapsed.to_csv(output_path, sep="\t", index=False)

    summary_rows = [
        ["input_rows", rows_before],
        ["rows_after_blank_and_regex_filters", rows_after_filters],
        ["unique_symbols_after_filters", int(df[gene_col].nunique(dropna=True))],
        ["duplicate_symbols_before_collapse", duplicate_symbol_count],
        ["rows_belonging_to_duplicate_symbols", duplicated_row_count],
        ["rows_after_collapse", rows_after_collapse],
        ["aggregation", args.aggregation],
        ["gene_column", gene_col],
    ]

    summary_path.parent.mkdir(parents=True, exist_ok=True)
    with summary_path.open(mode="w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["metric", "value"])
        for row in summary_rows:
            writer.writerow(row)


if __name__ == "__main__":
    main()
