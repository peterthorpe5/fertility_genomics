#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Create a standalone circos plot with enrichment gradients and density heatmap rings.

This version fixes the target-density handling so each target set uses its own
flagged features table, avoiding KeyError: 'is_target'.

Features
--------
- larger chromosome labels outside the ring
- no text written across the middle rings
- gradient-filled enrichment tracks based on enrichment magnitude
- density heatmap ring for each target set
- optional extra chromosome-level tracks from the features table

Input modes
-----------
Provide either:
1) --features_tsv
2) --gtf_gz

Provide one or more:
--target_set LABEL GENE_LIST_TSV ENRICHMENT_TSV

Optional extra tracks:
--extra_track gc_gene_body_pct:mean
--extra_track recomb_tss_pm_250000_mean:mean
--extra_track segdup_overlap_frac_gene_body:mean
--extra_track dist_to_chr_end_bp:median

Outputs
-------
- <out_prefix>.circos_density_v2.png
- <out_prefix>.circos_density_v2.pdf
- <out_prefix>.circos_density_v2.svg
"""

from __future__ import annotations

import argparse
import gzip
import re
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Set, Tuple

import matplotlib.cm as cm
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def read_tsv(*, path: str) -> pd.DataFrame:
    """Read a TSV file into a DataFrame."""
    return pd.read_csv(path, sep="\t", low_memory=False)


def normalise_gene_key(*, values: pd.Series) -> pd.Series:
    """Normalise gene identifiers for matching."""
    return values.astype(str).str.strip().str.upper()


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


def load_enrichment_table(*, path: str) -> pd.DataFrame:
    """Load a chromosome-enrichment table with flexible column handling."""
    df = read_tsv(path=path)
    cols = {c.lower(): c for c in df.columns}

    chrom_col = None
    for candidate in ["chromosome", "chr", "chrom"]:
        if candidate in cols:
            chrom_col = cols[candidate]
            break
    if chrom_col is None:
        chrom_col = df.columns[0]

    value_col = None
    for candidate in ["odds_ratio", "fold_enrichment", "or", "enrichment", "stat"]:
        if candidate in cols:
            value_col = cols[candidate]
            break
    if value_col is None:
        value_col = df.columns[1]

    q_col = None
    for candidate in ["bh_q_value", "q_value", "qvalue", "padj", "fdr", "bh", "q"]:
        if candidate in cols:
            q_col = cols[candidate]
            break

    out = pd.DataFrame(
        {
            "chromosome": df[chrom_col].astype(str),
            "value": pd.to_numeric(df[value_col], errors="coerce"),
        }
    )
    if q_col is not None:
        out["q"] = pd.to_numeric(df[q_col], errors="coerce")
    else:
        out["q"] = np.nan
    return out.dropna(subset=["value"])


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


def gene_midpoint_bp(*, start: pd.Series, end: pd.Series) -> pd.Series:
    """Compute gene midpoint positions."""
    s = pd.to_numeric(start, errors="coerce")
    e = pd.to_numeric(end, errors="coerce")
    return ((s + e) / 2.0).round().astype("Int64")


def gaussian_smooth(*, values: np.ndarray, sigma_bins: float) -> np.ndarray:
    """Apply a simple Gaussian smoothing kernel to a 1D vector."""
    if sigma_bins <= 0:
        return values.copy()
    radius = max(1, int(round(sigma_bins * 3)))
    xs = np.arange(-radius, radius + 1, dtype=float)
    kernel = np.exp(-0.5 * (xs / sigma_bins) ** 2)
    kernel /= kernel.sum()
    return np.convolve(values, kernel, mode="same")


def density_per_chromosome(
    *,
    df: pd.DataFrame,
    chrom_order: List[str],
    n_bins: int,
    sigma_bins: float,
) -> Dict[str, np.ndarray]:
    """Compute per-chromosome density vectors for target genes."""
    out: Dict[str, np.ndarray] = {}

    if "is_target" not in df.columns:
        raise ValueError("density_per_chromosome requires an 'is_target' column.")

    if "mid_bp" not in df.columns:
        df = df.copy()
        df["mid_bp"] = gene_midpoint_bp(start=df["Start"], end=df["End"])

    chrom_lengths = (
        df.groupby("Chromosome")["End"]
        .apply(lambda values: pd.to_numeric(values, errors="coerce").max())
        .dropna()
        .to_dict()
    )

    target_df = df.loc[df["is_target"]].copy()
    for chrom in chrom_order:
        sub = target_df.loc[target_df["Chromosome"].astype(str) == chrom].copy()
        chrom_len = float(chrom_lengths.get(chrom, np.nan))
        if not np.isfinite(chrom_len) or chrom_len <= 0:
            out[chrom] = np.zeros(n_bins, dtype=float)
            continue

        x_values = sub["mid_bp"].dropna().astype(float).to_numpy()
        hist, _ = np.histogram(x_values, bins=n_bins, range=(0.0, chrom_len))
        smooth = gaussian_smooth(values=hist.astype(float), sigma_bins=sigma_bins)
        out[chrom] = smooth
    return out


def build_optional_feature_track(
    *,
    df: pd.DataFrame,
    chrom_order: List[str],
    column: str,
    statistic: str,
) -> Dict[str, float]:
    """Summarise one optional features-table column per chromosome."""
    if column not in df.columns:
        return {chrom: np.nan for chrom in chrom_order}

    values = pd.to_numeric(df[column], errors="coerce")
    work = df.copy()
    work["_track_val"] = values

    if statistic == "mean":
        summary = work.groupby("Chromosome")["_track_val"].mean().to_dict()
    elif statistic == "median":
        summary = work.groupby("Chromosome")["_track_val"].median().to_dict()
    elif statistic == "max":
        summary = work.groupby("Chromosome")["_track_val"].max().to_dict()
    else:
        raise ValueError(f"Unsupported statistic: {statistic}")

    return {chrom: float(summary.get(chrom, np.nan)) for chrom in chrom_order}


def parse_track_definitions(*, track_items: List[str]) -> List[Tuple[str, str]]:
    """Parse optional extra track definitions of the form column:statistic."""
    parsed: List[Tuple[str, str]] = []
    for item in track_items:
        if ":" in item:
            column, statistic = item.split(":", 1)
        else:
            column, statistic = item, "mean"
        parsed.append((column.strip(), statistic.strip()))
    return parsed


def value_to_colour(*, cmap, frac: float):
    """Map a 0-1 fraction to a colour with a restrained lower bound."""
    frac = max(0.0, min(1.0, float(frac)))
    return cmap(0.12 + 0.78 * frac)


def plot_circos_density(
    *,
    features: pd.DataFrame,
    target_sets: List[Tuple[str, pd.DataFrame, pd.DataFrame]],
    out_prefix: str,
    density_bins: int,
    density_sigma_bins: float,
    extra_tracks: List[Tuple[str, str]],
    dpi: int,
) -> None:
    """Plot a standalone circos figure with enrichment and density heatmap tracks."""
    chrom_lengths = (
        features.groupby("Chromosome")["End"]
        .apply(lambda values: pd.to_numeric(values, errors="coerce").max())
        .dropna()
        .to_dict()
    )
    chrom_order = sorted(chrom_lengths.keys(), key=lambda chrom: chromosome_sort_key(chrom=str(chrom)))
    theta_edges = np.linspace(0, 2 * np.pi, len(chrom_order) + 1)

    fig = plt.figure(figsize=(13.2, 13.2), dpi=dpi)
    ax = plt.subplot(111, polar=True)
    fig.patch.set_facecolor("white")
    ax.set_facecolor("white")
    ax.set_theta_direction(-1)
    ax.set_theta_offset(np.pi / 2.0)
    ax.grid(False)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.spines["polar"].set_visible(False)

    outer_r0 = 4.95
    outer_h = 0.34

    # Outer chromosome ring with larger labels
    for i, chrom in enumerate(chrom_order):
        theta0 = theta_edges[i]
        theta1 = theta_edges[i + 1]
        width = theta1 - theta0
        colour = "#D9E2EC" if i % 2 == 0 else "#BCCCDC"
        ax.bar(
            x=theta0 + width / 2,
            height=outer_h,
            width=width * 0.985,
            bottom=outer_r0,
            color=colour,
            edgecolor="white",
            linewidth=1.0,
            align="center",
            zorder=1,
        )
        theta_mid = theta0 + width / 2
        label = chrom.replace("chr", "")
        ax.text(
            theta_mid,
            outer_r0 + outer_h + 0.24,
            label,
            fontsize=11.2,
            color="#243B53",
            ha="center",
            va="center",
            rotation=np.degrees(-theta_mid + np.pi / 2),
            rotation_mode="anchor",
        )

    current_r = 4.45
    track_gap = 0.08
    enrich_height = 0.23
    density_height = 0.23

    colour_maps = [
        cm.get_cmap("PuRd"),
        cm.get_cmap("YlOrBr"),
        cm.get_cmap("GnBu"),
        cm.get_cmap("BuGn"),
        cm.get_cmap("PuBu"),
        cm.get_cmap("YlGn"),
    ]

    legend_items = []

    for idx, (label, flagged_features, enrich_df) in enumerate(target_sets):
        cmap = colour_maps[idx % len(colour_maps)]

        # Enrichment track
        value_map = {str(c): float(v) for c, v in zip(enrich_df["chromosome"], enrich_df["value"])}
        q_map = {
            str(c): float(v) if np.isfinite(v) else np.nan
            for c, v in zip(enrich_df["chromosome"], enrich_df["q"])
        }
        values = np.array([value_map.get(ch, np.nan) for ch in chrom_order], dtype=float)
        finite = values[np.isfinite(values)]
        vmin = float(np.nanmin(finite)) if finite.size else 0.0
        vmax = float(np.nanmax(finite)) if finite.size else 1.0

        base = current_r
        for i, chrom in enumerate(chrom_order):
            theta0 = theta_edges[i]
            theta1 = theta_edges[i + 1]
            width = theta1 - theta0
            val = values[i]
            qval = q_map.get(chrom, np.nan)

            if np.isfinite(val) and vmax > vmin:
                frac = (val - vmin) / (vmax - vmin)
            else:
                frac = 0.0

            fill = value_to_colour(cmap=cmap, frac=frac)
            linew = 1.25 if (np.isfinite(qval) and qval <= 0.05) else 0.45

            ax.bar(
                x=theta0 + width / 2,
                height=enrich_height,
                width=width * 0.90,
                bottom=base,
                color=fill,
                edgecolor="white",
                linewidth=linew,
                align="center",
                zorder=2,
                alpha=0.98,
            )

        legend_items.append((f"{label} enrichment", value_to_colour(cmap=cmap, frac=0.88)))
        current_r -= enrich_height + track_gap * 0.55

        # Density heatmap track
        density = density_per_chromosome(
            df=flagged_features,
            chrom_order=chrom_order,
            n_bins=density_bins,
            sigma_bins=density_sigma_bins,
        )

        base2 = current_r
        for i, chrom in enumerate(chrom_order):
            theta0 = theta_edges[i]
            theta1 = theta_edges[i + 1]
            dens = density[chrom]
            if np.nanmax(dens) > 0:
                dens_scaled = dens / np.nanmax(dens)
            else:
                dens_scaled = dens

            sub_edges = np.linspace(theta0, theta1, density_bins + 1)
            for j in range(density_bins):
                t0 = sub_edges[j]
                t1 = sub_edges[j + 1]
                frac = float(dens_scaled[j]) if np.isfinite(dens_scaled[j]) else 0.0
                fill = value_to_colour(cmap=cmap, frac=frac)
                ax.bar(
                    x=(t0 + t1) / 2,
                    height=density_height,
                    width=(t1 - t0) * 0.98,
                    bottom=base2,
                    color=fill,
                    edgecolor=fill,
                    linewidth=0.0,
                    align="center",
                    zorder=3,
                    alpha=0.98,
                )

        legend_items.append((f"{label} density", value_to_colour(cmap=cmap, frac=0.58)))
        current_r -= density_height + track_gap

    # Optional extra chromosome-level tracks
    for column, statistic in extra_tracks:
        summary = build_optional_feature_track(
            df=features,
            chrom_order=chrom_order,
            column=column,
            statistic=statistic,
        )
        vals = np.array([summary[ch] for ch in chrom_order], dtype=float)
        finite = vals[np.isfinite(vals)]
        if finite.size == 0:
            continue

        vmin = float(np.nanmin(finite))
        vmax = float(np.nanmax(finite))
        cmap = cm.get_cmap("Greys")
        height = 0.18
        base = current_r

        for i, chrom in enumerate(chrom_order):
            theta0 = theta_edges[i]
            theta1 = theta_edges[i + 1]
            width = theta1 - theta0
            val = vals[i]
            if np.isfinite(val) and vmax > vmin:
                frac = (val - vmin) / (vmax - vmin)
            else:
                frac = 0.0

            fill = value_to_colour(cmap=cmap, frac=frac)
            ax.bar(
                x=theta0 + width / 2,
                height=height,
                width=width * 0.90,
                bottom=base,
                color=fill,
                edgecolor="white",
                linewidth=0.45,
                align="center",
                zorder=2,
                alpha=0.96,
            )

        legend_items.append((f"{column} ({statistic})", value_to_colour(cmap=cmap, frac=0.62)))
        current_r -= height + track_gap

    # Centre text only
    ax.text(
        0,
        0.36,
        "Chromosome\norganisation",
        ha="center",
        va="center",
        fontsize=15.5,
        fontweight="bold",
        color="#102A43",
    )
    ax.text(
        0,
        0.00,
        "Outer ring: chromosomes\nTracks: enrichment and density",
        ha="center",
        va="center",
        fontsize=9.4,
        color="#486581",
    )

    ax.set_ylim(0, 5.48)

    fig.suptitle(
        "Circos-style summary of chromosome enrichment and target-gene density",
        x=0.5,
        y=0.985,
        ha="center",
        fontsize=17,
        fontweight="bold",
        color="#13293D",
    )

    # Compact legend below
    y0 = 0.035
    x0 = 0.06
    max_items = min(len(legend_items), 8)
    for idx, (label, colour) in enumerate(legend_items[:max_items]):
        fig.text(
            x0 + 0.23 * (idx % 4),
            y0 - 0.036 * (idx // 4),
            "■",
            color=colour,
            fontsize=12,
            ha="left",
            va="center",
        )
        fig.text(
            x0 + 0.014 + 0.23 * (idx % 4),
            y0 - 0.036 * (idx // 4),
            label,
            color="#334E68",
            fontsize=8.8,
            ha="left",
            va="center",
        )

    fig.savefig(f"{out_prefix}.circos_density_v2.png", dpi=dpi, bbox_inches="tight", facecolor=fig.get_facecolor())
    fig.savefig(f"{out_prefix}.circos_density_v2.pdf", bbox_inches="tight", facecolor=fig.get_facecolor())
    fig.savefig(f"{out_prefix}.circos_density_v2.svg", bbox_inches="tight", facecolor=fig.get_facecolor())
    plt.close(fig)


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(
        description="Create a standalone circos plot with density heatmap tracks."
    )
    parser.add_argument("--features_tsv", default="")
    parser.add_argument("--gtf_gz", default="")
    parser.add_argument("--gene_key_column", default="gene_key")
    parser.add_argument("--out_prefix", required=True)
    parser.add_argument("--density_bins", type=int, default=28)
    parser.add_argument("--density_sigma_bins", type=float, default=1.5)
    parser.add_argument("--dpi", type=int, default=300)
    parser.add_argument(
        "--target_set",
        nargs=3,
        action="append",
        metavar=("LABEL", "GENE_LIST_TSV", "ENRICHMENT_TSV"),
        help="Add a target set: label, gene-list TSV, chromosome-enrichment TSV. Can be used multiple times.",
    )
    parser.add_argument(
        "--extra_track",
        action="append",
        default=[],
        metavar="COLUMN:STATISTIC",
        help="Optional extra chromosome-level features track, e.g. gc_gene_body_pct:mean",
    )
    return parser.parse_args(argv)


def main(argv: Optional[Sequence[str]] = None) -> int:
    """Run the circos plotting workflow."""
    args = parse_args(argv)
    if not args.target_set:
        raise ValueError("Provide at least one --target_set.")

    features = read_features(features_tsv=args.features_tsv, gtf_gz=args.gtf_gz)
    target_sets = []
    parsed_extra = parse_track_definitions(track_items=args.extra_track)

    for label, gene_list_tsv, enrichment_tsv in args.target_set:
        keys = read_target_keys(path=gene_list_tsv, gene_key_column=args.gene_key_column)
        flagged = add_target_flag(features=features, target_keys=keys)
        enrich_df = load_enrichment_table(path=enrichment_tsv)
        target_sets.append((label, flagged, enrich_df))

    plot_circos_density(
        features=features,
        target_sets=target_sets,
        out_prefix=args.out_prefix,
        density_bins=args.density_bins,
        density_sigma_bins=args.density_sigma_bins,
        extra_tracks=parsed_extra,
        dpi=args.dpi,
    )
    print(f"Finished. Outputs written with prefix: {args.out_prefix}.circos_density_v2")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
