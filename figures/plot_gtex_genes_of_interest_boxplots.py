#!/usr/bin/env python3
"""
Plot GTEx sample-level TPM boxplots with overlaid points for genes of interest.

This script is designed to run directly inside a GTEx working directory such as:
    /home/pthorpe001/data/2026_sperm_Gates/GTEx

It follows the same core conventions as the uploaded GTEx scripts:
- parse the GCT with header=2
- use SampleAttributesDS.txt for sample-to-condition mapping
- use SMTSD as the default condition column

Outputs are TSV and PDF only.
"""

from __future__ import annotations

import argparse
import logging
import sys
from pathlib import Path
from typing import Optional

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.backends.backend_pdf import PdfPages


def setup_logging(*, log_level: str) -> logging.Logger:
    """Configure and return a logger."""
    logger = logging.getLogger("gtex_boxplots")
    logger.setLevel(getattr(logging, log_level.upper(), logging.INFO))
    logger.handlers = []
    logger.propagate = False

    handler = logging.StreamHandler(stream=sys.stdout)
    handler.setFormatter(
        logging.Formatter(
            fmt="%(asctime)s | %(levelname)s | %(message)s",
            datefmt="%Y-%m-%d %H:%M:%S",
        )
    )
    logger.addHandler(handler)
    return logger


def parse_args() -> argparse.Namespace:
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(
        description="Plot GTEx sample-level TPM boxplots with points for genes of interest."
    )
    parser.add_argument(
        "--gct_path",
        default=None,
        help="Path to GTEx gene TPM GCT or GCT.GZ. If omitted, auto-detect in the current directory.",
    )
    parser.add_argument(
        "--sample_attributes_path",
        default="GTEx_Analysis_v11_Annotations_SampleAttributesDS.txt",
        help="Path to GTEx SampleAttributesDS.txt.",
    )
    parser.add_argument(
        "--genes_tsv",
        default="genes_of_interest_template.tsv",
        help="TSV with gene_label and ensembl_gene_id columns.",
    )
    parser.add_argument(
        "--sample_id_col",
        default="SAMPID",
        help="Sample ID column in SampleAttributesDS.txt.",
    )
    parser.add_argument(
        "--tissue_col",
        default="SMTSD",
        help="Condition / tissue column in SampleAttributesDS.txt.",
    )
    parser.add_argument(
        "--min_tpm",
        type=float,
        default=0.0,
        help="Optional minimum TPM filter for plotted points. Default: 0.0",
    )
    parser.add_argument(
        "--max_conditions",
        type=int,
        default=None,
        help="Optionally restrict each plot to the top N conditions by median TPM.",
    )
    parser.add_argument(
        "--out_prefix",
        default="genes_of_interest",
        help="Prefix used for output file names.",
    )
    parser.add_argument(
        "--log_level",
        default="INFO",
        help="Logging level. Default: INFO.",
    )
    return parser.parse_args()


def strip_ensembl_version(*, ensembl_id: object) -> str:
    """Strip the version suffix from an Ensembl gene ID."""
    return str(ensembl_id).strip().split(".")[0]


def auto_detect_gct(*, current_dir: Path) -> Path:
    """Auto-detect a GTEx GCT or GCT.GZ file in the current directory."""
    gz_candidates = sorted(current_dir.glob("GTEx_Analysis*_gene_tpm.gct.gz"))
    if gz_candidates:
        return gz_candidates[0]

    gct_candidates = sorted(current_dir.glob("GTEx_Analysis*_gene_tpm.gct"))
    if gct_candidates:
        return gct_candidates[0]

    raise FileNotFoundError(
        "Could not auto-detect a GTEx gene TPM GCT file in the current directory."
    )


def load_gct(*, gct_path: Path, logger: logging.Logger) -> pd.DataFrame:
    """Load the GTEx GCT matrix using header=2."""
    logger.info("Loading GCT: %s", gct_path)
    dataframe = pd.read_csv(
        filepath_or_buffer=gct_path,
        sep="\t",
        header=2,
        dtype={"Name": str},
        low_memory=False,
    )

    if "Name" not in dataframe.columns:
        raise ValueError("Expected a 'Name' column after reading the GCT with header=2.")

    dataframe = dataframe.set_index("Name", drop=True)

    if "Description" in dataframe.columns:
        dataframe = dataframe.drop(columns=["Description"])

    dataframe.index = dataframe.index.map(
        lambda value: strip_ensembl_version(ensembl_id=value)
    )
    dataframe = dataframe.apply(pd.to_numeric, errors="coerce")

    logger.info(
        "Loaded expression matrix: %d genes x %d samples",
        dataframe.shape[0],
        dataframe.shape[1],
    )
    return dataframe


def load_sample_attributes(
    *,
    sample_attributes_path: Path,
    sample_id_col: str,
    tissue_col: str,
    logger: logging.Logger,
) -> pd.DataFrame:
    """Load GTEx SampleAttributesDS.txt."""
    logger.info("Loading sample attributes: %s", sample_attributes_path)
    dataframe = pd.read_csv(
        filepath_or_buffer=sample_attributes_path,
        sep="\t",
        low_memory=False,
    )

    missing = [
        column for column in [sample_id_col, tissue_col]
        if column not in dataframe.columns
    ]
    if missing:
        raise ValueError(f"Missing required sample attribute column(s): {missing}")

    dataframe = dataframe.loc[:, [sample_id_col, tissue_col]].copy()
    dataframe[sample_id_col] = dataframe[sample_id_col].astype(str)
    dataframe[tissue_col] = dataframe[tissue_col].astype(str)

    logger.info(
        "Loaded sample attributes: %d rows, %d unique conditions",
        dataframe.shape[0],
        dataframe[tissue_col].nunique(dropna=False),
    )
    return dataframe


def load_genes_of_interest(*, genes_tsv: Path, logger: logging.Logger) -> pd.DataFrame:
    """Load the genes-of-interest TSV."""
    logger.info("Loading genes of interest: %s", genes_tsv)
    dataframe = pd.read_csv(filepath_or_buffer=genes_tsv, sep="\t")

    required = {"gene_label", "ensembl_gene_id"}
    missing = required.difference(dataframe.columns)
    if missing:
        raise ValueError(f"genes_tsv is missing required columns: {sorted(missing)}")

    dataframe = dataframe.copy()
    dataframe["ensembl_gene_id"] = dataframe["ensembl_gene_id"].map(
        lambda value: strip_ensembl_version(ensembl_id=value)
    )

    logger.info("Loaded %d genes of interest", dataframe.shape[0])
    return dataframe


def build_long_table(
    *,
    expression_df: pd.DataFrame,
    sample_attributes_df: pd.DataFrame,
    genes_df: pd.DataFrame,
    sample_id_col: str,
    tissue_col: str,
    min_tpm: float,
    logger: logging.Logger,
) -> pd.DataFrame:
    """Build a long-form sample-level table."""
    common_samples = expression_df.columns.intersection(
        sample_attributes_df[sample_id_col]
    )
    if common_samples.empty:
        raise ValueError(
            "No overlapping sample IDs were found between the GCT matrix and SampleAttributesDS."
        )

    logger.info("Common samples retained: %d", len(common_samples))

    sample_meta = sample_attributes_df.loc[
        sample_attributes_df[sample_id_col].isin(common_samples),
        [sample_id_col, tissue_col],
    ].copy()

    sample_meta = sample_meta.drop_duplicates(subset=[sample_id_col])

    records = []
    missing_genes = []

    for row in genes_df.itertuples(index=False):
        gene_label = str(row.gene_label)
        ensembl_gene_id = str(row.ensembl_gene_id)

        if ensembl_gene_id not in expression_df.index:
            missing_genes.append((gene_label, ensembl_gene_id))
            continue

        gene_values = expression_df.loc[ensembl_gene_id, common_samples]

        gene_df = pd.DataFrame(
            {
                "sample_id": gene_values.index.astype(str),
                "tpm": pd.to_numeric(gene_values.values, errors="coerce"),
            }
        )
        gene_df["gene_label"] = gene_label
        gene_df["ensembl_gene_id"] = ensembl_gene_id

        gene_df = gene_df.merge(
            right=sample_meta,
            how="left",
            left_on="sample_id",
            right_on=sample_id_col,
        ).drop(columns=[sample_id_col])

        gene_df = gene_df.rename(columns={tissue_col: "condition"})

        if min_tpm > 0:
            gene_df = gene_df.loc[gene_df["tpm"] >= min_tpm, :]

        records.append(gene_df)

    if missing_genes:
        logger.warning(
            "Genes not found after version stripping: %s",
            "; ".join(f"{label}={ensembl}" for label, ensembl in missing_genes),
        )

    if not records:
        raise ValueError("No requested genes were found in the expression matrix.")

    long_df = pd.concat(records, ignore_index=True)
    long_df["condition"] = long_df["condition"].fillna("Unknown")

    logger.info(
        "Built long-form table: %d rows across %d genes",
        long_df.shape[0],
        long_df["gene_label"].nunique(),
    )
    return long_df


def summarise_long_table(*, long_df: pd.DataFrame) -> pd.DataFrame:
    """Summarise the long-form table by gene and condition."""
    summary_df = (
        long_df.groupby(["gene_label", "ensembl_gene_id", "condition"], dropna=False)["tpm"]
        .agg(["count", "median", "mean", "min", "max"])
        .reset_index()
        .rename(
            columns={
                "count": "n_samples",
                "median": "median_tpm",
                "mean": "mean_tpm",
                "min": "min_tpm",
                "max": "max_tpm",
            }
        )
    )
    return summary_df


def make_gene_figure(
    *,
    gene_df: pd.DataFrame,
    gene_label: str,
    ensembl_gene_id: str,
    max_conditions: Optional[int],
) -> plt.Figure:
    """Create one horizontal boxplot-plus-points figure for a gene."""
    medians = (
        gene_df.groupby("condition", dropna=False)["tpm"]
        .median()
        .sort_values(ascending=False)
    )

    if max_conditions is not None:
        keep_conditions = medians.head(max_conditions).index.tolist()
        gene_df = gene_df.loc[gene_df["condition"].isin(keep_conditions), :].copy()
        medians = medians.head(max_conditions)

    ordered_conditions = medians.index.tolist()

    box_data = [
        gene_df.loc[gene_df["condition"] == condition, "tpm"].dropna().to_numpy()
        for condition in ordered_conditions
    ]

    figure_height = max(8.0, 0.28 * len(ordered_conditions) + 1.8)
    figure = plt.figure(figsize=(11, figure_height))
    axis = figure.add_subplot(1, 1, 1)

    positions = np.arange(1, len(ordered_conditions) + 1)

    axis.boxplot(
        x=box_data,
        vert=False,
        positions=positions,
        widths=0.6,
        showfliers=False,
        patch_artist=False,
    )

    rng = np.random.default_rng(seed=42)

    for ypos, condition in zip(positions, ordered_conditions):
        values = gene_df.loc[gene_df["condition"] == condition, "tpm"].dropna().to_numpy()
        jitter = rng.uniform(low=-0.18, high=0.18, size=len(values))
        axis.scatter(
            values,
            np.full(shape=len(values), fill_value=ypos) + jitter,
            alpha=0.5,
            s=10,
        )

    axis.set_yticks(positions)
    axis.set_yticklabels(ordered_conditions)
    axis.invert_yaxis()
    axis.set_xlabel("TPM")
    axis.set_ylabel("Condition")
    axis.set_title(f"{gene_label} ({ensembl_gene_id}) GTEx sample-level TPM by condition")
    axis.grid(True, axis="x", alpha=0.3)

    figure.tight_layout()
    return figure


def main() -> None:
    """Run the plotting workflow."""
    args = parse_args()
    logger = setup_logging(log_level=args.log_level)

    current_dir = Path.cwd()

    gct_path = Path(args.gct_path) if args.gct_path else auto_detect_gct(
        current_dir=current_dir
    )
    sample_attributes_path = Path(args.sample_attributes_path)
    genes_tsv = Path(args.genes_tsv)

    expression_df = load_gct(gct_path=gct_path, logger=logger)
    sample_attributes_df = load_sample_attributes(
        sample_attributes_path=sample_attributes_path,
        sample_id_col=args.sample_id_col,
        tissue_col=args.tissue_col,
        logger=logger,
    )
    genes_df = load_genes_of_interest(genes_tsv=genes_tsv, logger=logger)

    long_df = build_long_table(
        expression_df=expression_df,
        sample_attributes_df=sample_attributes_df,
        genes_df=genes_df,
        sample_id_col=args.sample_id_col,
        tissue_col=args.tissue_col,
        min_tpm=args.min_tpm,
        logger=logger,
    )
    summary_df = summarise_long_table(long_df=long_df)

    long_out = Path(f"{args.out_prefix}_sample_level_long.tsv")
    summary_out = Path(f"{args.out_prefix}_tissue_summary.tsv")
    pdf_out = Path(f"{args.out_prefix}_boxplots_with_points.pdf")
    per_gene_dir = Path("per_gene_pdfs")
    per_gene_dir.mkdir(parents=True, exist_ok=True)

    long_df.to_csv(path_or_buf=long_out, sep="\t", index=False)
    summary_df.to_csv(path_or_buf=summary_out, sep="\t", index=False)

    logger.info("Wrote long sample-level table: %s", long_out)
    logger.info("Wrote summary table: %s", summary_out)

    with PdfPages(pdf_out) as pdf_handle:
        for row in genes_df.itertuples(index=False):
            gene_label = str(row.gene_label)
            ensembl_gene_id = str(row.ensembl_gene_id)

            plot_df = long_df.loc[long_df["gene_label"] == gene_label, :].copy()
            if plot_df.empty:
                logger.warning(
                    "Skipping %s because no sample-level rows were retained.",
                    gene_label,
                )
                continue

            figure = make_gene_figure(
                gene_df=plot_df,
                gene_label=gene_label,
                ensembl_gene_id=ensembl_gene_id,
                max_conditions=args.max_conditions,
            )

            per_gene_pdf = per_gene_dir / f"{gene_label}.boxplot_with_points.pdf"
            figure.savefig(per_gene_pdf, format="pdf")
            pdf_handle.savefig(figure)
            plt.close(figure)

    logger.info("Wrote multi-page PDF: %s", pdf_out)
    logger.info("Finished successfully.")


if __name__ == "__main__":
    main()
