
#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Create improved publication-quality chromosome ideogram plots.

Version 3 focuses on visual clarity for manuscript figures:
- stronger highlighting of BH-significant chromosomes
- cleaner, more compact title handling
- darker, taller, thicker target-gene marks
- optional de-emphasis for very dense sets
- restrained Nature-style palette

Outputs
-------
- <out_prefix>.publication_ideogram_v3.png
- <out_prefix>.publication_ideogram_v3.pdf
- <out_prefix>.publication_ideogram_v3.svg
"""

from __future__ import annotations

import argparse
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
    """Read a TSV file safely."""
    return pd.read_csv(path, sep="\t", low_memory=False)


def normalise_gene_key(*, values: pd.Series) -> pd.Series:
    """Normalise gene identifiers for matching."""
    return values.astype(str).str.strip().str.upper()


def chromosome_sort_key(*, chrom: str) -> Tuple[int, str]:
    """Return a natural chromosome sorting key."""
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
    """Blend two colours using linear interpolation."""
    rgb_a = np.array(mcolors.to_rgb(colour_a))
    rgb_b = np.array(mcolors.to_rgb(colour_b))
    return tuple(((1.0 - alpha) * rgb_a + alpha * rgb_b).tolist())


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(
        description="Create improved publication-quality chromosome ideogram plots."
    )
    parser.add_argument("--features_tsv", required=True)
    parser.add_argument("--target_gene_list_tsv", required=True)
    parser.add_argument("--gene_key_column", default="gene_key")
    parser.add_argument("--chromosome_enrichment_bh_tsv", default="")
    parser.add_argument("--out_prefix", required=True)
    parser.add_argument("--title", default="")
    parser.add_argument("--subtitle", default="")
    parser.add_argument("--highlight_q_threshold", type=float, default=0.05)

    parser.add_argument("--tick_height", type=float, default=0.34)
    parser.add_argument("--tick_linewidth", type=float, default=2.2)
    parser.add_argument("--point_alpha", type=float, default=0.98)
    parser.add_argument("--chromosome_linewidth", type=float, default=3.2)
    parser.add_argument("--enriched_chromosome_linewidth", type=float, default=7.8)
    parser.add_argument("--glow_linewidth", type=float, default=11.5)
    parser.add_argument("--dpi", type=int, default=300)

    parser.add_argument(
        "--dense_mode",
        action="store_true",
        help="Use slightly shorter/thinner marks for dense sets such as proteome-wide panels.",
    )
    return parser.parse_args(argv)


def read_target_keys(*, path: str, gene_key_column: str) -> Set[str]:
    """Read and normalise target gene keys."""
    df = read_tsv(path=path).fillna("")
    if gene_key_column not in df.columns:
        raise ValueError(f"Target gene TSV must contain the column '{gene_key_column}'.")
    keys = normalise_gene_key(values=df[gene_key_column])
    keys = keys[keys != ""].drop_duplicates()
    return set(keys.tolist())


def add_target_flag(*, features: pd.DataFrame, target_keys: Set[str]) -> pd.DataFrame:
    """Add a boolean target flag to the features table."""
    df = features.copy()
    if "gene_key" in df.columns:
        key_series = normalise_gene_key(values=df["gene_key"])
    elif "gene_name" in df.columns:
        key_series = normalise_gene_key(values=df["gene_name"])
    else:
        raise ValueError("Features TSV must contain either 'gene_key' or 'gene_name'.")
    df["gene_key_norm"] = key_series
    df["is_target"] = key_series.isin(target_keys)
    return df


def gene_midpoint_bp(*, start: pd.Series, end: pd.Series) -> pd.Series:
    """Compute gene midpoint positions."""
    s = pd.to_numeric(start, errors="coerce")
    e = pd.to_numeric(end, errors="coerce")
    return ((s + e) / 2.0).round().astype("Int64")


def read_enriched_chromosomes(*, path: str, q_threshold: float) -> Set[str]:
    """Read significantly enriched chromosomes from a BH-adjusted TSV."""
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


def format_bp_axis_label(*, value: float) -> str:
    """Format genomic positions compactly."""
    if value >= 1_000_000:
        return f"{value / 1_000_000:.0f} Mb"
    if value >= 1_000:
        return f"{value / 1_000:.0f} kb"
    return f"{int(value)} bp"


def build_segments(*, x_values: np.ndarray, y_value: float, tick_height: float):
    """Create short vertical line segments for target-gene positions."""
    half = tick_height / 2.0
    return [[(float(x), y_value - half), (float(x), y_value + half)] for x in x_values]


def plot_publication_ideogram(
    *,
    df: pd.DataFrame,
    enriched_chromosomes: Set[str],
    out_prefix: str,
    title: str,
    subtitle: str,
    tick_height: float,
    tick_linewidth: float,
    point_alpha: float,
    chromosome_linewidth: float,
    enriched_chromosome_linewidth: float,
    glow_linewidth: float,
    dpi: int,
    dense_mode: bool,
) -> None:
    """Plot an improved publication-style chromosome ideogram."""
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

    # Refined Nature-ish palette
    base_chr_colour = "#DCE6EF"
    base_chr_edge = "#A9BCCF"
    enriched_chr_colour = "#6E8EAD"
    enriched_chr_edge = "#2F5D7E"
    enriched_chr_glow = "#D5E3F0"
    tick_colour = "#6B1F5B"   # deep plum
    label_colour = "#102A43"
    subtle_text = "#486581"

    if dense_mode:
        tick_height = min(tick_height, 0.25)
        tick_linewidth = min(tick_linewidth, 1.6)
        point_alpha = min(point_alpha, 0.90)

    fig_h = max(7.6, len(chromosomes) * 0.43)
    fig, ax = plt.subplots(figsize=(14.5, fig_h), dpi=dpi)
    fig.patch.set_facecolor("white")
    ax.set_facecolor("white")

    # Chromosome backbones with clear highlighting
    for chrom in chromosomes:
        y = y_map[chrom]
        x_end = float(chrom_lengths[chrom])
        is_enriched = str(chrom) in enriched_chromosomes

        if is_enriched:
            # Glow/halo underlay
            ax.plot(
                [0.0, x_end],
                [y, y],
                color=enriched_chr_glow,
                linewidth=glow_linewidth,
                solid_capstyle="round",
                zorder=0,
                alpha=1.0,
            )
            ax.plot(
                [0.0, x_end],
                [y, y],
                color=enriched_chr_colour,
                linewidth=enriched_chromosome_linewidth,
                solid_capstyle="round",
                zorder=1,
                alpha=1.0,
            )
            ax.plot(
                [0.0, x_end],
                [y, y],
                color=blend(colour_a=enriched_chr_edge, colour_b="#FFFFFF", alpha=0.25),
                linewidth=max(1.1, enriched_chromosome_linewidth * 0.16),
                solid_capstyle="round",
                zorder=2,
            )
        else:
            ax.plot(
                [0.0, x_end],
                [y, y],
                color=base_chr_colour,
                linewidth=chromosome_linewidth,
                solid_capstyle="round",
                zorder=1,
            )
            ax.plot(
                [0.0, x_end],
                [y, y],
                color=blend(colour_a=base_chr_edge, colour_b="#FFFFFF", alpha=0.45),
                linewidth=max(0.8, chromosome_linewidth * 0.18),
                solid_capstyle="round",
                zorder=2,
            )

    # Target-gene marks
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
            alpha=point_alpha,
            zorder=4,
            capstyle="round",
        )
        ax.add_collection(collection)

    # Axes and labels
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
            0.0, 1.018, subtitle.strip(),
            transform=ax.transAxes,
            ha="left", va="bottom",
            fontsize=9.8, color=subtle_text,
        )

    n_targets = int(targets.shape[0])
    badge = FancyBboxPatch(
        (0.845, 1.002), 0.125, 0.058,
        transform=ax.transAxes,
        boxstyle="round,pad=0.02,rounding_size=0.03",
        facecolor=blend(colour_a="#254E70", colour_b="#FFFFFF", alpha=0.93),
        edgecolor=blend(colour_a="#254E70", colour_b="#FFFFFF", alpha=0.55),
        linewidth=0.8, clip_on=False,
    )
    ax.add_patch(badge)
    ax.text(
        0.907, 1.031, f"n = {n_targets}",
        transform=ax.transAxes, ha="center", va="center",
        fontsize=9.1, color=label_colour, fontweight="bold",
    )

    handles = [
        Line2D([0], [0], color=base_chr_colour, linewidth=4.2, solid_capstyle="round", label="Chromosome"),
        Line2D([0], [0], color=enriched_chr_colour, linewidth=6.2, solid_capstyle="round", label="BH-significant chromosome"),
        Line2D([0], [0], color=tick_colour, linewidth=2.6, label="Target gene position"),
    ]
    ax.legend(
        handles=handles,
        frameon=False,
        loc="upper left",
        bbox_to_anchor=(0.0, -0.075),
        ncol=3,
        fontsize=9.1,
        handlelength=2.4,
        columnspacing=1.8,
    )

    fig.tight_layout()
    prefix = Path(out_prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(f"{out_prefix}.publication_ideogram_v3.png", dpi=dpi, bbox_inches="tight", facecolor=fig.get_facecolor())
    fig.savefig(f"{out_prefix}.publication_ideogram_v3.pdf", bbox_inches="tight", facecolor=fig.get_facecolor())
    fig.savefig(f"{out_prefix}.publication_ideogram_v3.svg", bbox_inches="tight", facecolor=fig.get_facecolor())
    plt.close(fig)


def main(argv: Optional[Sequence[str]] = None) -> int:
    """Run the plotting workflow."""
    args = parse_args(argv)

    features = read_tsv(path=args.features_tsv)
    target_keys = read_target_keys(path=args.target_gene_list_tsv, gene_key_column=args.gene_key_column)
    features = add_target_flag(features=features, target_keys=target_keys)
    enriched_chromosomes = read_enriched_chromosomes(
        path=args.chromosome_enrichment_bh_tsv,
        q_threshold=args.highlight_q_threshold,
    )

    if int(features["is_target"].sum()) == 0:
        raise ValueError("No target genes matched the supplied features table.")

    plot_publication_ideogram(
        df=features,
        enriched_chromosomes=enriched_chromosomes,
        out_prefix=args.out_prefix,
        title=args.title,
        subtitle=args.subtitle,
        tick_height=args.tick_height,
        tick_linewidth=args.tick_linewidth,
        point_alpha=args.point_alpha,
        chromosome_linewidth=args.chromosome_linewidth,
        enriched_chromosome_linewidth=args.enriched_chromosome_linewidth,
        glow_linewidth=args.glow_linewidth,
        dpi=args.dpi,
        dense_mode=args.dense_mode,
    )
    print(f"Finished. Outputs written with prefix: {args.out_prefix}.publication_ideogram_v3")
    return 0


def read_target_keys(*, path: str, gene_key_column: str) -> Set[str]:
    """Read and normalise target gene keys."""
    df = read_tsv(path=path).fillna("")
    if gene_key_column not in df.columns:
        raise ValueError(f"Target gene TSV must contain the column '{gene_key_column}'.")
    keys = normalise_gene_key(values=df[gene_key_column])
    keys = keys[keys != ""].drop_duplicates()
    return set(keys.tolist())


if __name__ == "__main__":
    raise SystemExit(main())
