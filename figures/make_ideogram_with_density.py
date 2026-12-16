#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Create publication-quality chromosome ideograms with a gene-density line.

This script plots:
- chromosome backbones
- target-gene tick marks
- optional BH-significant chromosome highlighting
- a smoothed gene-density line for target genes along each chromosome

Input modes
-----------
Provide either:
1) --features_tsv
   A TSV with at least:
   - gene_key or gene_name
   - Chromosome
   - Start
   - End

or

2) --gtf_gz
   A gencode-style GTF or GTF.GZ from which gene coordinates can be parsed.

You must also provide:
- --target_gene_list_tsv
  A TSV containing the target genes, usually via a gene_key column.

Outputs
-------
- <out_prefix>.ideogram_density.png
- <out_prefix>.ideogram_density.pdf
- <out_prefix>.ideogram_density.svg
"""

from __future__ import annotations

import argparse
import gzip
import re
from pathlib import Path
from typing import Optional, Sequence, Set, Tuple

import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch


def read_tsv(*, path: str) -> pd.DataFrame:
    """Read a TSV file into a DataFrame."""
    return pd.read_csv(path, sep="\t", low_memory=False)


def normalise_gene_key(*, values: pd.Series) -> pd.Series:
    """Normalise gene identifiers for matching."""
    return values.astype(str).str.strip().str.upper()


def chromosome_sort_key(*, chrom: str) -> Tuple[int, str]:
    """Return a natural sort key for chromosomes."""
    c = str(chrom).replace("chr", "").replace("CHR", "").strip()
    if c.isdigit():
        return (0, f"{int(c):02d}")
    if c == "X":
        return (1, "X")
    if c == "Y":
        return (2, "Y")
    if c in {"MT", "M", "MITO"}:
        return (3, "MT")
    return (4, c)


def blend(
    *,
    colour_a: str | Tuple[float, float, float],
    colour_b: str | Tuple[float, float, float],
    alpha: float,
) -> Tuple[float, float, float]:
    """Blend two colours by linear interpolation."""
    rgb_a = np.array(mcolors.to_rgb(colour_a))
    rgb_b = np.array(mcolors.to_rgb(colour_b))
    return tuple(((1.0 - alpha) * rgb_a + alpha * rgb_b).tolist())


def parse_gtf_genes(*, path: str) -> pd.DataFrame:
    """Parse gene coordinates from a GTF or GTF.GZ file."""
    opener = gzip.open if str(path).endswith(".gz") else open
    rows = []
    gene_id_re = re.compile(r'gene_id "([^"]+)"')
    gene_name_re = re.compile(r'gene_name "([^"]+)"')

    with opener(path, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            chrom, _, feature_type, start, end, _, strand, _, attrs = parts
            if feature_type != "gene":
                continue

            gene_id_match = gene_id_re.search(attrs)
            gene_name_match = gene_name_re.search(attrs)
            gene_id = gene_id_match.group(1) if gene_id_match else ""
            gene_name = gene_name_match.group(1) if gene_name_match else ""

            rows.append(
                {
                    "gene_key": gene_name if gene_name else gene_id,
                    "gene_id": gene_id,
                    "gene_name": gene_name,
                    "Chromosome": chrom,
                    "Start": int(start),
                    "End": int(end),
                    "Strand": strand,
                }
            )

    if not rows:
        raise ValueError("No gene rows were parsed from the GTF file.")
    return pd.DataFrame(rows)


def read_features(*, features_tsv: str, gtf_gz: str) -> pd.DataFrame:
    """Read features either from a TSV or a GTF."""
    if features_tsv:
        return read_tsv(path=features_tsv)
    if gtf_gz:
        return parse_gtf_genes(path=gtf_gz)
    raise ValueError("Provide either --features_tsv or --gtf_gz.")


def read_target_keys(*, path: str, gene_key_column: str) -> Set[str]:
    """Read target keys from a gene-list TSV."""
    df = read_tsv(path=path).fillna("")
    if gene_key_column not in df.columns:
        raise ValueError(f"Target gene TSV must contain '{gene_key_column}'.")
    keys = normalise_gene_key(values=df[gene_key_column])
    keys = keys[keys != ""].drop_duplicates()
    return set(keys.tolist())


def add_target_flag(*, features: pd.DataFrame, target_keys: Set[str]) -> pd.DataFrame:
    """Add target-gene flags to the features table."""
    df = features.copy()
    if "gene_key" in df.columns:
        key_series = normalise_gene_key(values=df["gene_key"])
    elif "gene_name" in df.columns:
        key_series = normalise_gene_key(values=df["gene_name"])
    else:
        raise ValueError("Features table must contain 'gene_key' or 'gene_name'.")
    df["gene_key_norm"] = key_series
    df["is_target"] = key_series.isin(target_keys)
    return df


def read_enriched_chromosomes(*, path: str, q_threshold: float) -> Set[str]:
    """Read BH-significant chromosomes from a TSV."""
    if not path:
        return set()

    df = read_tsv(path=path)
    cols = {c.lower(): c for c in df.columns}

    chrom_col = None
    for candidate in ["chromosome", "chr", "chrom"]:
        if candidate in cols:
            chrom_col = cols[candidate]
            break
    if chrom_col is None:
        chrom_col = df.columns[0]

    q_col = None
    for candidate in ["bh_q_value", "q_value", "qvalue", "padj", "fdr", "bh", "q"]:
        if candidate in cols:
            q_col = cols[candidate]
            break
    if q_col is None:
        return set()

    qvals = pd.to_numeric(df[q_col], errors="coerce")
    enriched = df.loc[qvals <= float(q_threshold), chrom_col].astype(str).tolist()
    return set(enriched)


def gene_midpoint_bp(*, start: pd.Series, end: pd.Series) -> pd.Series:
    """Compute gene midpoint positions."""
    s = pd.to_numeric(start, errors="coerce")
    e = pd.to_numeric(end, errors="coerce")
    return ((s + e) / 2.0).round().astype("Int64")


def format_bp_axis_label(*, value: float) -> str:
    """Format genomic coordinates for axis labels."""
    if value >= 1_000_000:
        return f"{value / 1_000_000:.0f} Mb"
    if value >= 1_000:
        return f"{value / 1_000:.0f} kb"
    return f"{int(value)} bp"


def build_segments(*, x_values: np.ndarray, y_value: float, tick_height: float):
    """Create short vertical line segments for tick marks."""
    half = tick_height / 2.0
    return [[(float(x), y_value - half), (float(x), y_value + half)] for x in x_values]


def gaussian_smooth(*, values: np.ndarray, sigma_bins: float) -> np.ndarray:
    """Apply a simple Gaussian smoothing kernel to a 1D vector."""
    if sigma_bins <= 0:
        return values.copy()

    radius = max(1, int(round(sigma_bins * 3)))
    xs = np.arange(-radius, radius + 1, dtype=float)
    kernel = np.exp(-0.5 * (xs / sigma_bins) ** 2)
    kernel /= kernel.sum()
    return np.convolve(values, kernel, mode="same")


def density_curve(
    *,
    x_values: np.ndarray,
    chrom_length: float,
    n_bins: int,
    sigma_bins: float,
) -> Tuple[np.ndarray, np.ndarray]:
    """Compute a smoothed target-gene density curve."""
    hist, edges = np.histogram(x_values, bins=n_bins, range=(0.0, chrom_length))
    smooth = gaussian_smooth(values=hist.astype(float), sigma_bins=sigma_bins)
    centres = (edges[:-1] + edges[1:]) / 2.0
    return centres, smooth


def plot_ideogram_density(
    *,
    df: pd.DataFrame,
    enriched_chromosomes: Set[str],
    out_prefix: str,
    title: str,
    subtitle: str,
    tick_height: float,
    tick_linewidth: float,
    density_bins: int,
    density_sigma_bins: float,
    density_offset: float,
    density_height: float,
    dpi: int,
) -> None:
    """Plot a chromosome ideogram with target-gene density lines."""
    required = ["Chromosome", "Start", "End", "is_target"]
    for column in required:
        if column not in df.columns:
            raise ValueError(f"Features table is missing '{column}'.")

    work = df.copy()
    work["mid_bp"] = gene_midpoint_bp(start=work["Start"], end=work["End"])
    work = work.dropna(subset=["mid_bp"]).copy()

    chrom_lengths = (
        work.groupby("Chromosome")["End"]
        .apply(lambda values: pd.to_numeric(values, errors="coerce").max())
        .dropna()
        .to_dict()
    )
    chromosomes = sorted(chrom_lengths.keys(), key=lambda chrom: chromosome_sort_key(chrom=str(chrom)))
    y_map = {chrom: idx for idx, chrom in enumerate(chromosomes)}
    max_bp = max(float(chrom_lengths[c]) for c in chromosomes)

    base_chr_colour = "#DCE6EF"
    base_chr_edge = "#A9BCCF"
    enriched_chr_colour = "#6E8EAD"
    enriched_chr_edge = "#2F5D7E"
    enriched_chr_glow = "#D5E3F0"
    tick_colour = "#6B1F5B"
    density_colour = "#1F4E79"
    label_colour = "#102A43"
    subtle_text = "#486581"

    fig_h = max(7.8, len(chromosomes) * 0.45)
    fig, ax = plt.subplots(figsize=(15, fig_h), dpi=dpi)
    fig.patch.set_facecolor("white")
    ax.set_facecolor("white")

    # Chromosome backbones
    for chrom in chromosomes:
        y = y_map[chrom]
        x_end = float(chrom_lengths[chrom])
        is_enriched = str(chrom) in enriched_chromosomes

        if is_enriched:
            ax.plot([0.0, x_end], [y, y], color=enriched_chr_glow, linewidth=10.5, solid_capstyle="round", zorder=0)
            ax.plot([0.0, x_end], [y, y], color=enriched_chr_colour, linewidth=7.0, solid_capstyle="round", zorder=1)
            ax.plot([0.0, x_end], [y, y], color=blend(colour_a=enriched_chr_edge, colour_b="#FFFFFF", alpha=0.28), linewidth=1.1, solid_capstyle="round", zorder=2)
        else:
            ax.plot([0.0, x_end], [y, y], color=base_chr_colour, linewidth=3.0, solid_capstyle="round", zorder=1)
            ax.plot([0.0, x_end], [y, y], color=blend(colour_a=base_chr_edge, colour_b="#FFFFFF", alpha=0.45), linewidth=0.8, solid_capstyle="round", zorder=2)

    # Target ticks
    targets = work.loc[work["is_target"]].copy()
    for chrom, sub in targets.groupby("Chromosome"):
        if chrom not in y_map:
            continue
        y = y_map[chrom]
        x_values = sub["mid_bp"].astype(float).to_numpy()
        segments = build_segments(x_values=x_values, y_value=float(y), tick_height=tick_height)
        collection = LineCollection(
            segments,
            colors=[tick_colour],
            linewidths=tick_linewidth,
            alpha=0.98,
            zorder=4,
            capstyle="round",
        )
        ax.add_collection(collection)

    # Density lines
    for chrom, sub in targets.groupby("Chromosome"):
        if chrom not in y_map:
            continue
        y = y_map[chrom]
        x_values = sub["mid_bp"].astype(float).to_numpy()
        chrom_length = float(chrom_lengths[chrom])
        centres, smooth = density_curve(
            x_values=x_values,
            chrom_length=chrom_length,
            n_bins=density_bins,
            sigma_bins=density_sigma_bins,
        )
        if np.nanmax(smooth) <= 0:
            continue
        scaled = (smooth / np.nanmax(smooth)) * density_height
        ax.plot(
            centres,
            y - density_offset - scaled,
            color=density_colour,
            linewidth=1.35,
            alpha=0.92,
            zorder=5,
        )

    ax.set_yticks(list(y_map.values()))
    ax.set_yticklabels([str(chrom) for chrom in chromosomes], fontsize=10, color=label_colour)
    ax.invert_yaxis()

    ax.set_xlim(-max_bp * 0.02, max_bp * 1.02)
    xticks = np.linspace(0, max_bp, 6)
    ax.set_xticks(xticks)
    ax.set_xticklabels([format_bp_axis_label(value=float(x)) for x in xticks], fontsize=9.5, color=subtle_text)
    ax.set_xlabel("Genomic position", fontsize=11, color=label_colour, labelpad=10)

    for spine in ["top", "right", "left"]:
        ax.spines[spine].set_visible(False)
    ax.spines["bottom"].set_color(blend(colour_a="#243B53", colour_b="#FFFFFF", alpha=0.6))
    ax.tick_params(axis="y", length=0)
    ax.tick_params(axis="x", colors=subtle_text)
    ax.grid(axis="x", color=blend(colour_a="#9FB3C8", colour_b="#FFFFFF", alpha=0.55), linewidth=0.7)

    final_title = title.strip() if title.strip() else "Chromosomal distribution of target genes"
    ax.set_title(final_title, fontsize=17, fontweight="bold", color=label_colour, loc="left", pad=14)

    if subtitle.strip():
        ax.text(
            0.0,
            1.018,
            subtitle.strip(),
            transform=ax.transAxes,
            ha="left",
            va="bottom",
            fontsize=9.8,
            color=subtle_text,
        )

    n_targets = int(targets.shape[0])
    badge = FancyBboxPatch(
        (0.845, 1.002),
        0.125,
        0.058,
        transform=ax.transAxes,
        boxstyle="round,pad=0.02,rounding_size=0.03",
        facecolor=blend(colour_a="#254E70", colour_b="#FFFFFF", alpha=0.93),
        edgecolor=blend(colour_a="#254E70", colour_b="#FFFFFF", alpha=0.55),
        linewidth=0.8,
        clip_on=False,
    )
    ax.add_patch(badge)
    ax.text(
        0.907,
        1.031,
        f"n = {n_targets}",
        transform=ax.transAxes,
        ha="center",
        va="center",
        fontsize=9.1,
        color=label_colour,
        fontweight="bold",
    )

    handles = [
        Line2D([0], [0], color=base_chr_colour, linewidth=4.2, solid_capstyle="round", label="Chromosome"),
        Line2D([0], [0], color=enriched_chr_colour, linewidth=6.2, solid_capstyle="round", label="BH-significant chromosome"),
        Line2D([0], [0], color=tick_colour, linewidth=2.4, label="Target gene position"),
        Line2D([0], [0], color=density_colour, linewidth=1.8, label="Target-gene density"),
    ]
    ax.legend(
        handles=handles,
        frameon=False,
        loc="upper left",
        bbox_to_anchor=(0.0, -0.08),
        ncol=4,
        fontsize=9.1,
        handlelength=2.4,
        columnspacing=1.6,
    )

    fig.tight_layout()
    prefix = Path(out_prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(f"{out_prefix}.ideogram_density.png", dpi=dpi, bbox_inches="tight", facecolor=fig.get_facecolor())
    fig.savefig(f"{out_prefix}.ideogram_density.pdf", bbox_inches="tight", facecolor=fig.get_facecolor())
    fig.savefig(f"{out_prefix}.ideogram_density.svg", bbox_inches="tight", facecolor=fig.get_facecolor())
    plt.close(fig)


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(
        description="Create chromosome ideograms with target-gene density lines."
    )
    parser.add_argument("--features_tsv", default="")
    parser.add_argument("--gtf_gz", default="")
    parser.add_argument("--target_gene_list_tsv", required=True)
    parser.add_argument("--gene_key_column", default="gene_key")
    parser.add_argument("--chromosome_enrichment_bh_tsv", default="")
    parser.add_argument("--out_prefix", required=True)
    parser.add_argument("--title", default="")
    parser.add_argument("--subtitle", default="")
    parser.add_argument("--highlight_q_threshold", type=float, default=0.05)
    parser.add_argument("--tick_height", type=float, default=0.32)
    parser.add_argument("--tick_linewidth", type=float, default=2.0)
    parser.add_argument("--density_bins", type=int, default=120)
    parser.add_argument("--density_sigma_bins", type=float, default=2.0)
    parser.add_argument("--density_offset", type=float, default=0.17)
    parser.add_argument("--density_height", type=float, default=0.28)
    parser.add_argument("--dpi", type=int, default=300)
    return parser.parse_args(argv)


def main(argv: Optional[Sequence[str]] = None) -> int:
    """Run the plotting workflow."""
    args = parse_args(argv)

    features = read_features(features_tsv=args.features_tsv, gtf_gz=args.gtf_gz)
    target_keys = read_target_keys(path=args.target_gene_list_tsv, gene_key_column=args.gene_key_column)
    features = add_target_flag(features=features, target_keys=target_keys)
    enriched_chromosomes = read_enriched_chromosomes(
        path=args.chromosome_enrichment_bh_tsv,
        q_threshold=args.highlight_q_threshold,
    )

    if int(features["is_target"].sum()) == 0:
        raise ValueError("No target genes matched the supplied features table.")

    plot_ideogram_density(
        df=features,
        enriched_chromosomes=enriched_chromosomes,
        out_prefix=args.out_prefix,
        title=args.title,
        subtitle=args.subtitle,
        tick_height=args.tick_height,
        tick_linewidth=args.tick_linewidth,
        density_bins=args.density_bins,
        density_sigma_bins=args.density_sigma_bins,
        density_offset=args.density_offset,
        density_height=args.density_height,
        dpi=args.dpi,
    )
    print(f"Finished. Outputs written with prefix: {args.out_prefix}.ideogram_density")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
