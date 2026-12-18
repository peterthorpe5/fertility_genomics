#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Create a simplified circos plot with shared context and a diverging significance scale.

Design
------
- darker outer chromosome ring
- shared genomic-context track just inside the chromosome ring:
    - blue tiled heatmap of gene density
    - optional GC line overlaid on the same track
- one ring per experimental list
- single diverging scale for chromosome enrichment:
    - blue = under-represented
    - pale = non-significant / near-neutral
    - red = over-represented
- no labels drawn over the data rings
- separate editable colour-bar legend file is also produced

Inputs
------
Provide either:
1) --features_tsv
2) --gtf_gz

Provide one or more:
--target_set LABEL GENE_LIST_TSV ENRICHMENT_TSV

Outputs
-------
Main figure:
- <out_prefix>.png
- <out_prefix>.pdf
- <out_prefix>.svg

Separate legend:
- <out_prefix>.legend.png
- <out_prefix>.legend.pdf
- <out_prefix>.legend.svg
"""

from __future__ import annotations

import argparse
import gzip
import re
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Set, Tuple

import matplotlib as mpl
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def read_tsv(*, path: str) -> pd.DataFrame:
    """Read a TSV file."""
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
        raise ValueError("No gene entries were parsed from the GTF.")
    return pd.DataFrame(rows)


def read_features(*, features_tsv: str, gtf_gz: str) -> pd.DataFrame:
    """Read features from a TSV or a GTF/GTF.GZ."""
    if features_tsv:
        return read_tsv(path=features_tsv)
    if gtf_gz:
        return parse_gtf_genes(path=gtf_gz)
    raise ValueError("Provide either --features_tsv or --gtf_gz.")


def chromosome_sort_key(*, chrom: str) -> Tuple[int, str]:
    """Return a natural chromosome sort key."""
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
    """Compute gene midpoints."""
    s = pd.to_numeric(start, errors="coerce")
    e = pd.to_numeric(end, errors="coerce")
    return ((s + e) / 2.0).round().astype("Int64")


def read_target_keys(*, path: str, gene_key_column: str) -> Set[str]:
    """Read target gene keys."""
    df = read_tsv(path=path).fillna("")
    if gene_key_column not in df.columns:
        raise ValueError(f"Target gene TSV must contain '{gene_key_column}'.")
    keys = normalise_gene_key(values=df[gene_key_column])
    keys = keys[keys != ""].drop_duplicates()
    return set(keys.tolist())


def add_target_flag(*, features: pd.DataFrame, target_keys: Set[str]) -> pd.DataFrame:
    """Add target-gene flags."""
    df = features.copy()
    if "gene_key" in df.columns:
        key_series = normalise_gene_key(values=df["gene_key"])
    elif "gene_name" in df.columns:
        key_series = normalise_gene_key(values=df["gene_name"])
    else:
        raise ValueError("Features table must contain 'gene_key' or 'gene_name'.")
    df["gene_key_norm"] = key_series
    df["is_target"] = key_series.isin(target_keys)
    df["mid_bp"] = gene_midpoint_bp(start=df["Start"], end=df["End"])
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


def gaussian_smooth(*, values: np.ndarray, sigma_bins: float) -> np.ndarray:
    """Apply Gaussian smoothing to a 1D vector."""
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
    chrom_lengths: Dict[str, float],
    n_bins: int,
    sigma_bins: float,
) -> Dict[str, np.ndarray]:
    """Compute gene density per chromosome."""
    out: Dict[str, np.ndarray] = {}
    work = df.copy()
    if "mid_bp" not in work.columns:
        work["mid_bp"] = gene_midpoint_bp(start=work["Start"], end=work["End"])

    for chrom in chrom_order:
        sub = work.loc[work["Chromosome"].astype(str) == chrom].copy()
        chrom_len = float(chrom_lengths.get(chrom, np.nan))
        if not np.isfinite(chrom_len) or chrom_len <= 0:
            out[chrom] = np.zeros(n_bins, dtype=float)
            continue
        x_values = sub["mid_bp"].dropna().astype(float).to_numpy()
        hist, _ = np.histogram(x_values, bins=n_bins, range=(0.0, chrom_len))
        out[chrom] = gaussian_smooth(values=hist.astype(float), sigma_bins=sigma_bins)
    return out


def binned_feature_track(
    *,
    df: pd.DataFrame,
    chrom_order: List[str],
    chrom_lengths: Dict[str, float],
    column: str,
    n_bins: int,
) -> Dict[str, np.ndarray]:
    """Build a tiled binned heatmap track for a numeric feature column using bin means."""
    out: Dict[str, np.ndarray] = {}
    if column not in df.columns:
        return {chrom: np.full(n_bins, np.nan) for chrom in chrom_order}

    work = df.copy()
    work["_track_val"] = pd.to_numeric(work[column], errors="coerce")
    if "mid_bp" not in work.columns:
        work["mid_bp"] = gene_midpoint_bp(start=work["Start"], end=work["End"])

    for chrom in chrom_order:
        chrom_len = float(chrom_lengths.get(chrom, np.nan))
        if not np.isfinite(chrom_len) or chrom_len <= 0:
            out[chrom] = np.full(n_bins, np.nan)
            continue
        sub = work.loc[work["Chromosome"].astype(str) == chrom].copy()
        bins = pd.cut(
            sub["mid_bp"].astype(float),
            bins=np.linspace(0.0, chrom_len, n_bins + 1),
            include_lowest=True,
            labels=False,
        )
        values = np.full(n_bins, np.nan, dtype=float)
        for i in range(n_bins):
            v = sub.loc[bins == i, "_track_val"].dropna()
            if not v.empty:
                values[i] = float(v.mean())
        out[chrom] = values
    return out


def draw_colourbar_legend(
    *,
    out_prefix: str,
    vmin: float,
    vmax: float,
    cmap_name: str = "RdBu_r",
) -> None:
    """Write a separate editable colour-bar legend file."""
    fig, ax = plt.subplots(figsize=(5.8, 1.6), dpi=300)
    fig.patch.set_facecolor("white")
    ax.set_facecolor("white")
    norm = mpl.colors.TwoSlopeNorm(vmin=vmin, vcenter=1.0, vmax=vmax)
    cmap = mpl.colormaps[cmap_name]
    sm = mpl.cm.ScalarMappable(norm=norm, cmap=cmap)
    sm.set_array([])
    cbar = fig.colorbar(sm, cax=ax, orientation="horizontal")
    cbar.set_label("Chromosome enrichment", fontsize=10, color="#243B53")
    cbar.ax.tick_params(labelsize=8.5, colors="#486581")
    fig.tight_layout()
    fig.savefig(f"{out_prefix}.legend.png", dpi=300, bbox_inches="tight", facecolor=fig.get_facecolor())
    fig.savefig(f"{out_prefix}.legend.pdf", bbox_inches="tight", facecolor=fig.get_facecolor())
    fig.savefig(f"{out_prefix}.legend.svg", bbox_inches="tight", facecolor=fig.get_facecolor())
    plt.close(fig)


def plot_final_circos(
    *,
    features: pd.DataFrame,
    target_sets: List[Tuple[str, pd.DataFrame]],
    out_prefix: str,
    density_bins: int,
    density_sigma_bins: float,
    gc_column: str,
    include_gc_line: bool,
    dpi: int,
) -> None:
    """Plot the final simplified circos figure."""
    chrom_lengths = (
        features.groupby("Chromosome")["End"]
        .apply(lambda values: pd.to_numeric(values, errors="coerce").max())
        .dropna()
        .to_dict()
    )
    chrom_order = sorted(chrom_lengths.keys(), key=lambda chrom: chromosome_sort_key(chrom=str(chrom)))
    theta_edges = np.linspace(0, 2 * np.pi, len(chrom_order) + 1)

    fig = plt.figure(figsize=(13.8, 13.8), dpi=dpi)
    ax = plt.subplot(111, polar=True)
    fig.patch.set_facecolor("white")
    ax.set_facecolor("white")
    ax.set_theta_direction(-1)
    ax.set_theta_offset(np.pi / 2.0)
    ax.grid(False)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.spines["polar"].set_visible(False)

    # Darker chromosome ring
    outer_r0 = 5.00
    outer_h = 0.34
    for i, chrom in enumerate(chrom_order):
        theta0 = theta_edges[i]
        theta1 = theta_edges[i + 1]
        width = theta1 - theta0
        colour = "#C0CDDA" if i % 2 == 0 else "#AFC0D1"
        edge = "#F7FAFC"
        ax.bar(
            x=theta0 + width / 2,
            height=outer_h,
            width=width * 0.985,
            bottom=outer_r0,
            color=colour,
            edgecolor=edge,
            linewidth=1.0,
            align="center",
            zorder=1,
        )
        theta_mid = theta0 + width / 2
        ax.text(
            theta_mid,
            outer_r0 + outer_h + 0.24,
            chrom.replace("chr", ""),
            fontsize=11.6,
            fontweight="bold",
            color="#243B53",
            ha="center",
            va="center",
            rotation=np.degrees(-theta_mid + np.pi / 2),
            rotation_mode="anchor",
        )

    # Shared context track
    context_base = 4.62
    context_h = 0.24
    density = density_per_chromosome(
        df=features,
        chrom_order=chrom_order,
        chrom_lengths=chrom_lengths,
        n_bins=density_bins,
        sigma_bins=density_sigma_bins,
    )
    density_cmap = mpl.colormaps["Blues"]

    for i, chrom in enumerate(chrom_order):
        theta0 = theta_edges[i]
        theta1 = theta_edges[i + 1]
        vals = density[chrom]
        if np.nanmax(vals) > 0:
            vals = vals / np.nanmax(vals)
        sub_edges = np.linspace(theta0, theta1, density_bins + 1)
        for j in range(density_bins):
            t0 = sub_edges[j]
            t1 = sub_edges[j + 1]
            frac = float(vals[j]) if np.isfinite(vals[j]) else 0.0
            fill = density_cmap(0.18 + 0.72 * frac)
            ax.bar(
                x=(t0 + t1) / 2,
                height=context_h,
                width=(t1 - t0) * 0.98,
                bottom=context_base,
                color=fill,
                edgecolor=fill,
                linewidth=0.0,
                align="center",
                zorder=2,
                alpha=1.0,
            )

    # GC line within same track
    if include_gc_line and gc_column in features.columns:
        gc_track = binned_feature_track(
            df=features,
            chrom_order=chrom_order,
            chrom_lengths=chrom_lengths,
            column=gc_column,
            n_bins=density_bins,
        )
        arrays = [v[np.isfinite(v)] for v in gc_track.values() if np.any(np.isfinite(v))]
        all_gc = np.concatenate(arrays) if arrays else np.array([])
        if all_gc.size > 0:
            gc_min = float(np.nanmin(all_gc))
            gc_max = float(np.nanmax(all_gc))
            for i, chrom in enumerate(chrom_order):
                theta0 = theta_edges[i]
                theta1 = theta_edges[i + 1]
                vals = gc_track[chrom]
                sub_edges = np.linspace(theta0, theta1, density_bins + 1)
                centres = (sub_edges[:-1] + sub_edges[1:]) / 2.0
                scaled = np.full_like(vals, fill_value=np.nan, dtype=float)
                if gc_max > gc_min:
                    mask = np.isfinite(vals)
                    scaled[mask] = (vals[mask] - gc_min) / (gc_max - gc_min)
                else:
                    scaled[:] = 0.5
                radii = context_base + 0.04 + 0.13 * np.nan_to_num(scaled, nan=0.0)
                ax.plot(
                    centres,
                    radii,
                    color="#0B3C5D",
                    linewidth=1.25,
                    alpha=0.96,
                    zorder=5,
                )

    # Experimental rings with one shared diverging colour scale
    current_r = 4.20
    list_h = 0.27
    gap = 0.10

    # Determine shared scale across all target sets
    all_vals = []
    for _label, enrich_df in target_sets:
        all_vals.extend(pd.to_numeric(enrich_df["value"], errors="coerce").dropna().tolist())
    if all_vals:
        all_vals_arr = np.array(all_vals, dtype=float)
        vmin = float(np.nanmin(all_vals_arr))
        vmax = float(np.nanmax(all_vals_arr))
    else:
        vmin, vmax = 0.5, 2.0

    # Ensure centred around 1.0
    vmin = min(vmin, 1.0)
    vmax = max(vmax, 1.0)
    norm = mpl.colors.TwoSlopeNorm(vmin=vmin, vcenter=1.0, vmax=vmax)
    enrich_cmap = mpl.colormaps["RdBu_r"]

    for label, enrich_df in target_sets:
        value_map = {str(c): float(v) for c, v in zip(enrich_df["chromosome"], enrich_df["value"])}
        q_map = {str(c): float(v) if np.isfinite(v) else np.nan for c, v in zip(enrich_df["chromosome"], enrich_df["q"])}
        base = current_r
        for i, chrom in enumerate(chrom_order):
            theta0 = theta_edges[i]
            theta1 = theta_edges[i + 1]
            width = theta1 - theta0
            val = value_map.get(chrom, np.nan)
            qval = q_map.get(chrom, np.nan)

            if np.isfinite(qval) and qval <= 0.05 and np.isfinite(val):
                fill = enrich_cmap(norm(val))
                edge = "#FFFFFF"
                linew = 1.45
            else:
                fill = "#F4F6F8"
                edge = "#E1E5EA"
                linew = 0.5

            ax.bar(
                x=theta0 + width / 2,
                height=list_h,
                width=width * 0.90,
                bottom=base,
                color=fill,
                edgecolor=edge,
                linewidth=linew,
                align="center",
                zorder=3,
                alpha=1.0,
            )
        # only place list labels in the outer margin at right, not on rings
        ax.text(
            np.pi / 2,
            base + list_h / 2 - 0.02,
            "",
            fontsize=1,
            alpha=0.0,
        )
        current_r -= list_h + gap

    # Centre text only
    ax.text(
        0,
        0.33,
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
        "Outer ring: chromosomes\nShared context: density + GC\nInner rings: list-specific enrichment",
        ha="center",
        va="center",
        fontsize=9.2,
        color="#486581",
    )

    ax.set_ylim(0, 5.56)

    fig.suptitle(
        "Simplified circos summary of chromosome organisation and enrichment",
        x=0.5,
        y=0.985,
        ha="center",
        fontsize=17,
        fontweight="bold",
        color="#13293D",
    )

    # Simple categorical legend only
    legend_items = [
        ("Gene density", density_cmap(0.70)),
        ("GC line", mcolors.to_rgba("#0B3C5D", alpha=1.0)),
        ("Non-significant", mcolors.to_rgba("#F4F6F8", alpha=1.0)),
    ]
    for label, _enrich_df in target_sets:
        legend_items.append((label, "#999999"))

    filtered = []
    seen = set()
    for label, colour in legend_items:
        if label not in seen:
            filtered.append((label, colour))
            seen.add(label)

    y0 = 0.03
    x0 = 0.06
    max_items = min(len(filtered), 8)
    for idx, (label, colour) in enumerate(filtered[:max_items]):
        fig.text(
            x0 + 0.22 * (idx % 4),
            y0 - 0.034 * (idx // 4),
            "■",
            color=colour,
            fontsize=12,
            ha="left",
            va="center",
        )
        fig.text(
            x0 + 0.014 + 0.22 * (idx % 4),
            y0 - 0.034 * (idx // 4),
            label,
            color="#334E68",
            fontsize=8.6,
            ha="left",
            va="center",
        )

    fig.savefig(f"{out_prefix}.png", dpi=dpi, bbox_inches="tight", facecolor=fig.get_facecolor())
    fig.savefig(f"{out_prefix}.pdf", bbox_inches="tight", facecolor=fig.get_facecolor())
    fig.savefig(f"{out_prefix}.svg", bbox_inches="tight", facecolor=fig.get_facecolor())
    plt.close(fig)

    # separate editable colourbar legend
    draw_colourbar_legend(out_prefix=out_prefix, vmin=vmin, vmax=vmax, cmap_name="RdBu_r")


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(description="Create a simplified final circos plot.")
    parser.add_argument("--features_tsv", default="")
    parser.add_argument("--gtf_gz", default="")
    parser.add_argument("--gene_key_column", default="gene_key")
    parser.add_argument("--out_prefix", required=True)
    parser.add_argument("--density_bins", type=int, default=36)
    parser.add_argument("--density_sigma_bins", type=float, default=1.5)
    parser.add_argument("--gc_column", default="gc_gene_body_pct")
    parser.add_argument("--no_gc_line", action="store_true")
    parser.add_argument("--dpi", type=int, default=300)
    parser.add_argument(
        "--target_set",
        nargs=3,
        action="append",
        metavar=("LABEL", "GENE_LIST_TSV", "ENRICHMENT_TSV"),
        help="Add a target set: label, gene-list TSV, chromosome-enrichment TSV. Can be used multiple times.",
    )
    return parser.parse_args(argv)


def main(argv: Optional[Sequence[str]] = None) -> int:
    """Run the plotting workflow."""
    args = parse_args(argv)
    if not args.target_set:
        raise ValueError("Provide at least one --target_set.")

    features = read_features(features_tsv=args.features_tsv, gtf_gz=args.gtf_gz)
    target_sets = []
    for label, gene_list_tsv, enrichment_tsv in args.target_set:
        keys = read_target_keys(path=gene_list_tsv, gene_key_column=args.gene_key_column)
        _flagged = add_target_flag(features=features, target_keys=keys)
        enrich_df = load_enrichment_table(path=enrichment_tsv)
        target_sets.append((label, enrich_df))

    plot_final_circos(
        features=features,
        target_sets=target_sets,
        out_prefix=args.out_prefix,
        density_bins=args.density_bins,
        density_sigma_bins=args.density_sigma_bins,
        gc_column=args.gc_column,
        include_gc_line=not args.no_gc_line,
        dpi=args.dpi,
    )
    print(f"Finished. Outputs written with prefix: {args.out_prefix}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
