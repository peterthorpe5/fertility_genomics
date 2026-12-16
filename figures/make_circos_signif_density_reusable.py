#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Create reusable publication-style circos plots with significance-aware tracks.

This fixed version:
- accepts either --features_tsv or --gtf_gz
- supports both chromosome-summary tracks and binned heatmap tracks
- fixes binmean/binmedian/binmax handling
- avoids deprecated matplotlib.cm.get_cmap usage
- uses pale non-significant enrichment segments and coloured significant ones

Outputs
-------
- <out_prefix>.png
- <out_prefix>.pdf
- <out_prefix>.svg
"""

from __future__ import annotations

import argparse
import gzip
import re
from typing import Dict, List, Optional, Sequence, Set, Tuple

import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
import numpy as np
import pandas as pd


def read_tsv(*, path: str) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t", low_memory=False)


def normalise_gene_key(*, values: pd.Series) -> pd.Series:
    return values.astype(str).str.strip().str.upper()


def parse_gtf_genes(*, path: str) -> pd.DataFrame:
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
            rows.append({
                "gene_key": gene_name if gene_name else gene_id,
                "gene_id": gene_id,
                "gene_name": gene_name,
                "Chromosome": chrom,
                "Start": int(start),
                "End": int(end),
                "Strand": strand,
            })
    if not rows:
        raise ValueError("No gene entries were parsed from the GTF.")
    return pd.DataFrame(rows)


def read_features(*, features_tsv: str, gtf_gz: str) -> pd.DataFrame:
    if features_tsv:
        return read_tsv(path=features_tsv)
    if gtf_gz:
        return parse_gtf_genes(path=gtf_gz)
    raise ValueError("Provide either --features_tsv or --gtf_gz.")


def chromosome_sort_key(*, chrom: str) -> Tuple[int, str]:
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
    s = pd.to_numeric(start, errors="coerce")
    e = pd.to_numeric(end, errors="coerce")
    return ((s + e) / 2.0).round().astype("Int64")


def read_target_keys(*, path: str, gene_key_column: str) -> Set[str]:
    df = read_tsv(path=path).fillna("")
    if gene_key_column not in df.columns:
        raise ValueError(f"Target gene TSV must contain '{gene_key_column}'.")
    keys = normalise_gene_key(values=df[gene_key_column])
    keys = keys[keys != ""].drop_duplicates()
    return set(keys.tolist())


def add_target_flag(*, features: pd.DataFrame, target_keys: Set[str]) -> pd.DataFrame:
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
    df = read_tsv(path=path)
    cols = {c.lower(): c for c in df.columns}
    chrom_col = next((cols[c] for c in ["chromosome", "chr", "chrom"] if c in cols), df.columns[0])
    value_col = next((cols[c] for c in ["odds_ratio", "fold_enrichment", "or", "enrichment", "stat"] if c in cols), df.columns[1])
    q_col = next((cols[c] for c in ["bh_q_value", "q_value", "qvalue", "padj", "fdr", "bh", "q"] if c in cols), None)
    out = pd.DataFrame({
        "chromosome": df[chrom_col].astype(str),
        "value": pd.to_numeric(df[value_col], errors="coerce"),
    })
    out["q"] = pd.to_numeric(df[q_col], errors="coerce") if q_col is not None else np.nan
    return out.dropna(subset=["value"])


def gaussian_smooth(*, values: np.ndarray, sigma_bins: float) -> np.ndarray:
    if sigma_bins <= 0:
        return values.copy()
    radius = max(1, int(round(sigma_bins * 3)))
    xs = np.arange(-radius, radius + 1, dtype=float)
    kernel = np.exp(-0.5 * (xs / sigma_bins) ** 2)
    kernel /= kernel.sum()
    return np.convolve(values, kernel, mode="same")


def density_per_chromosome(*, df: pd.DataFrame, chrom_order: List[str], chrom_lengths: Dict[str, float], n_bins: int, sigma_bins: float) -> Dict[str, np.ndarray]:
    if "is_target" not in df.columns:
        raise ValueError("density_per_chromosome requires an 'is_target' column.")
    out: Dict[str, np.ndarray] = {}
    target_df = df.loc[df["is_target"]].copy()
    for chrom in chrom_order:
        sub = target_df.loc[target_df["Chromosome"].astype(str) == chrom].copy()
        chrom_len = float(chrom_lengths.get(chrom, np.nan))
        if not np.isfinite(chrom_len) or chrom_len <= 0:
            out[chrom] = np.zeros(n_bins, dtype=float)
            continue
        x_values = sub["mid_bp"].dropna().astype(float).to_numpy()
        hist, _ = np.histogram(x_values, bins=n_bins, range=(0.0, chrom_len))
        out[chrom] = gaussian_smooth(values=hist.astype(float), sigma_bins=sigma_bins)
    return out


def parse_track_definitions(*, track_items: List[str]) -> List[Tuple[str, str]]:
    parsed: List[Tuple[str, str]] = []
    for item in track_items:
        if ":" in item:
            column, mode = item.split(":", 1)
        else:
            column, mode = item, "mean"
        parsed.append((column.strip(), mode.strip()))
    return parsed


def chromosome_summary_track(*, df: pd.DataFrame, chrom_order: List[str], column: str, mode: str) -> Dict[str, float]:
    if column not in df.columns:
        return {chrom: np.nan for chrom in chrom_order}
    vals = pd.to_numeric(df[column], errors="coerce")
    work = df.copy()
    work["_track_val"] = vals
    if mode == "mean":
        summary = work.groupby("Chromosome")["_track_val"].mean().to_dict()
    elif mode == "median":
        summary = work.groupby("Chromosome")["_track_val"].median().to_dict()
    elif mode == "max":
        summary = work.groupby("Chromosome")["_track_val"].max().to_dict()
    else:
        raise ValueError(f"Unsupported summary mode: {mode}")
    return {chrom: float(summary.get(chrom, np.nan)) for chrom in chrom_order}


def binned_feature_track(*, df: pd.DataFrame, chrom_order: List[str], chrom_lengths: Dict[str, float], column: str, mode: str, n_bins: int) -> Dict[str, np.ndarray]:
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
        bins = pd.cut(sub["mid_bp"].astype(float), bins=np.linspace(0.0, chrom_len, n_bins + 1), include_lowest=True, labels=False)
        values = np.full(n_bins, np.nan, dtype=float)
        for i in range(n_bins):
            v = sub.loc[bins == i, "_track_val"].dropna()
            if v.empty:
                continue
            if mode == "binmean":
                values[i] = float(v.mean())
            elif mode == "binmedian":
                values[i] = float(v.median())
            elif mode == "binmax":
                values[i] = float(v.max())
            else:
                raise ValueError(f"Unsupported binned mode: {mode}")
        out[chrom] = values
    return out


def non_sig_colour() -> Tuple[float, float, float, float]:
    return mcolors.to_rgba("#F4F6F8", alpha=1.0)


def value_to_colour(*, cmap, frac: float):
    frac = max(0.0, min(1.0, float(frac)))
    return cmap(0.18 + 0.76 * frac)


def draw_ring_label(ax, *, radius: float, text: str) -> None:
    ax.text(np.pi / 2, radius, text, fontsize=9.2, fontweight="bold", color="#334E68", ha="center", va="center", bbox=dict(boxstyle="round,pad=0.14,rounding_size=0.04", facecolor="white", edgecolor="none", alpha=0.92), zorder=20)


def plot_circos(*, features: pd.DataFrame, target_sets: List[Tuple[str, pd.DataFrame, pd.DataFrame]], out_prefix: str, density_bins: int, density_sigma_bins: float, extra_tracks: List[Tuple[str, str]], dpi: int) -> None:
    chrom_lengths = features.groupby("Chromosome")["End"].apply(lambda values: pd.to_numeric(values, errors="coerce").max()).dropna().to_dict()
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

    outer_r0 = 5.08
    outer_h = 0.33
    for i, chrom in enumerate(chrom_order):
        theta0 = theta_edges[i]
        theta1 = theta_edges[i + 1]
        width = theta1 - theta0
        colour = "#D9E2EC" if i % 2 == 0 else "#BCCCDC"
        ax.bar(x=theta0 + width / 2, height=outer_h, width=width * 0.985, bottom=outer_r0, color=colour, edgecolor="white", linewidth=1.0, align="center", zorder=1)
        theta_mid = theta0 + width / 2
        label = chrom.replace("chr", "")
        ax.text(theta_mid, outer_r0 + outer_h + 0.24, label, fontsize=11.4, color="#243B53", ha="center", va="center", rotation=np.degrees(-theta_mid + np.pi / 2), rotation_mode="anchor")

    current_r = 4.52
    gap = 0.07
    enrich_h = 0.21
    dens_h = 0.21
    extra_h = 0.18
    colour_maps = [mpl.colormaps["PuRd"], mpl.colormaps["YlOrBr"], mpl.colormaps["GnBu"], mpl.colormaps["BuGn"], mpl.colormaps["PuBu"], mpl.colormaps["YlGn"]]
    legend_items = []

    for idx, (label, flagged_features, enrich_df) in enumerate(target_sets):
        cmap = colour_maps[idx % len(colour_maps)]
        value_map = {str(c): float(v) for c, v in zip(enrich_df["chromosome"], enrich_df["value"])}
        q_map = {str(c): float(v) if np.isfinite(v) else np.nan for c, v in zip(enrich_df["chromosome"], enrich_df["q"])}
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
            if np.isfinite(qval) and qval <= 0.05 and np.isfinite(val) and vmax > vmin:
                frac = (val - vmin) / (vmax - vmin)
                fill = value_to_colour(cmap=cmap, frac=frac)
                edge = "white"
                linew = 1.25
            elif np.isfinite(qval) and qval <= 0.05:
                fill = value_to_colour(cmap=cmap, frac=0.55)
                edge = "white"
                linew = 1.25
            else:
                fill = non_sig_colour()
                edge = "#E1E5EA"
                linew = 0.45
            ax.bar(x=theta0 + width / 2, height=enrich_h, width=width * 0.90, bottom=base, color=fill, edgecolor=edge, linewidth=linew, align="center", zorder=2, alpha=1.0)
        draw_ring_label(ax, radius=base + enrich_h / 2, text=label)
        legend_items.append((f"{label} enrichment", value_to_colour(cmap=cmap, frac=0.88)))
        current_r -= enrich_h + gap * 0.55

        density = density_per_chromosome(df=flagged_features, chrom_order=chrom_order, chrom_lengths=chrom_lengths, n_bins=density_bins, sigma_bins=density_sigma_bins)
        base2 = current_r
        for i, chrom in enumerate(chrom_order):
            theta0 = theta_edges[i]
            theta1 = theta_edges[i + 1]
            dens = density[chrom]
            dens_scaled = dens / np.nanmax(dens) if np.nanmax(dens) > 0 else dens
            sub_edges = np.linspace(theta0, theta1, density_bins + 1)
            for j in range(density_bins):
                t0 = sub_edges[j]
                t1 = sub_edges[j + 1]
                frac = float(dens_scaled[j]) if np.isfinite(dens_scaled[j]) else 0.0
                fill = value_to_colour(cmap=cmap, frac=frac)
                ax.bar(x=(t0 + t1) / 2, height=dens_h, width=(t1 - t0) * 0.98, bottom=base2, color=fill, edgecolor=fill, linewidth=0.0, align="center", zorder=3, alpha=1.0)
        draw_ring_label(ax, radius=base2 + dens_h / 2, text=f"{label} density")
        legend_items.append((f"{label} density", value_to_colour(cmap=cmap, frac=0.56)))
        current_r -= dens_h + gap

    for column, mode in extra_tracks:
        cmap = mpl.colormaps["Greys"]
        base = current_r
        if mode in {"binmean", "binmedian", "binmax"}:
            track = binned_feature_track(df=features, chrom_order=chrom_order, chrom_lengths=chrom_lengths, column=column, mode=mode, n_bins=density_bins)
            arrays = [v[np.isfinite(v)] for v in track.values() if np.any(np.isfinite(v))]
            finite_vals = np.concatenate(arrays) if arrays else np.array([])
            if finite_vals.size == 0:
                continue
            vmin = float(np.nanmin(finite_vals))
            vmax = float(np.nanmax(finite_vals))
            for i, chrom in enumerate(chrom_order):
                theta0 = theta_edges[i]
                theta1 = theta_edges[i + 1]
                vals = track[chrom]
                sub_edges = np.linspace(theta0, theta1, density_bins + 1)
                for j in range(density_bins):
                    t0 = sub_edges[j]
                    t1 = sub_edges[j + 1]
                    val = vals[j]
                    fill = value_to_colour(cmap=cmap, frac=(val - vmin) / (vmax - vmin)) if np.isfinite(val) and vmax > vmin else non_sig_colour()
                    ax.bar(x=(t0 + t1) / 2, height=extra_h, width=(t1 - t0) * 0.98, bottom=base, color=fill, edgecolor=fill, linewidth=0.0, align="center", zorder=3, alpha=1.0)
        elif mode in {"mean", "median", "max"}:
            summary = chromosome_summary_track(df=features, chrom_order=chrom_order, column=column, mode=mode)
            vals = np.array([summary[ch] for ch in chrom_order], dtype=float)
            finite = vals[np.isfinite(vals)]
            if finite.size == 0:
                continue
            vmin = float(np.nanmin(finite))
            vmax = float(np.nanmax(finite))
            for i, chrom in enumerate(chrom_order):
                theta0 = theta_edges[i]
                theta1 = theta_edges[i + 1]
                width = theta1 - theta0
                val = vals[i]
                fill = value_to_colour(cmap=cmap, frac=(val - vmin) / (vmax - vmin)) if np.isfinite(val) and vmax > vmin else non_sig_colour()
                ax.bar(x=theta0 + width / 2, height=extra_h, width=width * 0.90, bottom=base, color=fill, edgecolor="white", linewidth=0.45, align="center", zorder=2, alpha=1.0)
        else:
            raise ValueError(f"Unsupported extra-track mode: {mode}. Use mean, median, max, binmean, binmedian, or binmax.")
        draw_ring_label(ax, radius=base + extra_h / 2, text=f"{column}:{mode}")
        legend_items.append((f"{column}:{mode}", value_to_colour(cmap=cmap, frac=0.62)))
        current_r -= extra_h + gap

    ax.text(0, 0.34, "Chromosome\norganisation", ha="center", va="center", fontsize=15.5, fontweight="bold", color="#102A43")
    ax.text(0, 0.00, "Outer ring: chromosomes\nTracks: enrichment and density", ha="center", va="center", fontsize=9.4, color="#486581")
    ax.set_ylim(0, 5.6)
    fig.suptitle("Circos-style summary of chromosome enrichment and target-gene density", x=0.5, y=0.985, ha="center", fontsize=17, fontweight="bold", color="#13293D")

    y0 = 0.03
    x0 = 0.05
    filtered = []
    seen = set()
    for label, colour in legend_items + [("Non-significant", non_sig_colour())]:
        if label not in seen:
            filtered.append((label, colour))
            seen.add(label)
    max_items = min(len(filtered), 10)
    for idx, (label, colour) in enumerate(filtered[:max_items]):
        fig.text(x0 + 0.22 * (idx % 4), y0 - 0.034 * (idx // 4), "■", color=colour, fontsize=12, ha="left", va="center")
        fig.text(x0 + 0.014 + 0.22 * (idx % 4), y0 - 0.034 * (idx // 4), label, color="#334E68", fontsize=8.6, ha="left", va="center")

    fig.savefig(f"{out_prefix}.png", dpi=dpi, bbox_inches="tight", facecolor=fig.get_facecolor())
    fig.savefig(f"{out_prefix}.pdf", bbox_inches="tight", facecolor=fig.get_facecolor())
    fig.savefig(f"{out_prefix}.svg", bbox_inches="tight", facecolor=fig.get_facecolor())
    plt.close(fig)


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Create a reusable circos plot with significance-aware tracks.")
    parser.add_argument("--features_tsv", default="")
    parser.add_argument("--gtf_gz", default="")
    parser.add_argument("--gene_key_column", default="gene_key")
    parser.add_argument("--out_prefix", required=True)
    parser.add_argument("--density_bins", type=int, default=28)
    parser.add_argument("--density_sigma_bins", type=float, default=1.5)
    parser.add_argument("--dpi", type=int, default=300)
    parser.add_argument("--target_set", nargs=3, action="append", metavar=("LABEL", "GENE_LIST_TSV", "ENRICHMENT_TSV"))
    parser.add_argument("--extra_track", action="append", default=[], metavar="COLUMN:MODE")
    return parser.parse_args(argv)


def main(argv: Optional[Sequence[str]] = None) -> int:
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
    plot_circos(features=features, target_sets=target_sets, out_prefix=args.out_prefix, density_bins=args.density_bins, density_sigma_bins=args.density_sigma_bins, extra_tracks=parsed_extra, dpi=args.dpi)
    print(f"Finished. Outputs written with prefix: {args.out_prefix}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
