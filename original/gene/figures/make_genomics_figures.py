
"""Create genomics figures for the sperm genomics manuscript.

This script generates:
1. A clean multi-panel ideogram-style figure for the main paper.
2. A supplementary circos-style genomic summary figure.

It uses uploaded ideogram PDFs when available and integrates chromosome-enrichment
summary TSV files when present.
"""

from __future__ import annotations

from pathlib import Path
from typing import Dict, List, Tuple

import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import matplotlib.colors as mcolors
import matplotlib.gridspec as gridspec
import numpy as np
import pandas as pd

try:
    import fitz  # PyMuPDF
except ImportError as exc:
    raise SystemExit("PyMuPDF is required to render the ideogram PDFs.") from exc


DATA_DIR = Path("/mnt/data")
OUT_DIR = Path.cwd()


def blend(colour_a: str, colour_b: str, alpha: float) -> Tuple[float, float, float]:
    """Blend two colours linearly."""
    a = np.array(mcolors.to_rgb(colour_a))
    b = np.array(mcolors.to_rgb(colour_b))
    return tuple(((1 - alpha) * a + alpha * b).tolist())


def render_pdf_first_page(pdf_path: Path, dpi: int = 200) -> np.ndarray:
    """Render the first page of a PDF to an RGB numpy array."""
    doc = fitz.open(pdf_path)
    page = doc.load_page(0)
    zoom = dpi / 72.0
    pix = page.get_pixmap(matrix=fitz.Matrix(zoom, zoom), alpha=False)
    arr = np.frombuffer(pix.samples, dtype=np.uint8).reshape(pix.height, pix.width, pix.n)
    doc.close()
    return arr


def get_significant_chromosomes(tsv_path: Path, top_n: int = 6) -> str:
    """Return a short formatted chromosome-enrichment summary from a TSV if possible."""
    try:
        df = pd.read_csv(tsv_path, sep="\t")
    except Exception:
        return "No chromosome-enrichment summary available."
    if df.empty:
        return "No chromosome-enrichment summary available."

    cols = {c.lower(): c for c in df.columns}
    chrom_col = None
    q_col = None
    odds_col = None
    for candidate in ["chromosome", "chr", "chrom"]:
        if candidate in cols:
            chrom_col = cols[candidate]
            break
    for candidate in ["q_value", "qvalue", "padj", "fdr", "bh_q", "bh", "q"]:
        if candidate in cols:
            q_col = cols[candidate]
            break
    for candidate in ["odds_ratio", "fold_enrichment", "or", "enrichment"]:
        if candidate in cols:
            odds_col = cols[candidate]
            break

    if chrom_col is None:
        chrom_col = df.columns[0]
    if q_col is not None:
        df = df.sort_values(q_col, ascending=True)
    hits = []
    for _, row in df.head(top_n).iterrows():
        chrom = str(row[chrom_col])
        if odds_col is not None:
            try:
                odds = float(row[odds_col])
                hits.append(f"{chrom} ({odds:.2f})")
            except Exception:
                hits.append(chrom)
        else:
            hits.append(chrom)
    return ", ".join(hits)


def add_panel_title(ax: plt.Axes, label: str, title: str, subtitle: str) -> None:
    """Add panel label and title above an axis."""
    ax.text(
        0.0, 1.07, label,
        transform=ax.transAxes,
        fontsize=16,
        fontweight="bold",
        color="#102A43",
        ha="left",
        va="bottom",
    )
    ax.text(
        0.07, 1.07, title,
        transform=ax.transAxes,
        fontsize=13.5,
        fontweight="bold",
        color="#102A43",
        ha="left",
        va="bottom",
    )
    ax.text(
        0.07, 1.015, subtitle,
        transform=ax.transAxes,
        fontsize=9.2,
        color="#486581",
        ha="left",
        va="bottom",
    )


def build_main_multipanel() -> None:
    """Build the main multi-panel genomics figure."""
    strict_pdf = DATA_DIR / "genome_org_Strict_final_GOI_insperm.ideogram.pdf"
    highconf_pdf = DATA_DIR / "genome_org_Testis_high_confidence_final.ideogram.pdf"
    druggable_pdf = DATA_DIR / "genome_org_druggable_targets.ideogram.pdf"
    publicprot_pdf = DATA_DIR / "genome_org_Proteomics_public_present.ideogram.pdf"

    strict_img = render_pdf_first_page(strict_pdf, dpi=220)
    highconf_img = render_pdf_first_page(highconf_pdf, dpi=220)
    druggable_img = render_pdf_first_page(druggable_pdf, dpi=220)
    publicprot_img = render_pdf_first_page(publicprot_pdf, dpi=220)

    # TSV summaries if present
    strict_tsv = DATA_DIR / "genome_org_Strict_final_GOI_insperm.chromosome_enrichment_bh.tsv"
    highconf_tsv = DATA_DIR / "genome_org_Testis_high_confidence_final.chromosome_enrichment_bh.tsv"
    druggable_tsv = DATA_DIR / "genome_org_druggable_targets.chromosome_enrichment_bh.tsv"
    publicprot_tsv = DATA_DIR / "genome_org_Proteomics_public_present.chromosome_enrichment_bh.tsv"

    strict_summary = get_significant_chromosomes(strict_tsv)
    highconf_summary = get_significant_chromosomes(highconf_tsv)
    druggable_summary = get_significant_chromosomes(druggable_tsv)
    publicprot_summary = get_significant_chromosomes(publicprot_tsv)

    fig = plt.figure(figsize=(16, 12), dpi=300)
    fig.patch.set_facecolor("white")
    gs = gridspec.GridSpec(3, 2, height_ratios=[1.0, 1.0, 0.32], hspace=0.26, wspace=0.12)

    panels = [
        ("A", "Ultra-stringent final set", "Chromosomal distribution of the 330-gene strict final set.", strict_img, strict_summary),
        ("B", "Testis high-confidence set", "Broader high-confidence testis-restricted distribution pattern.", highconf_img, highconf_summary),
        ("C", "Candidate druggable targets", "Distribution across the 1,070 candidate druggable sperm-associated targets.", druggable_img, druggable_summary),
        ("D", "Public sperm proteome", "External proteomics reference layer used for orthogonal support.", publicprot_img, publicprot_summary),
    ]

    for idx, (label, title, subtitle, img, summary) in enumerate(panels):
        r = 0 if idx < 2 else 1
        c = idx % 2
        ax = fig.add_subplot(gs[r, c])
        ax.imshow(img)
        ax.axis("off")
        add_panel_title(ax, label, title, subtitle)
        # Add a clean summary band underneath each panel
        ax.text(
            0.01,
            -0.08,
            f"Most enriched chromosomes: {summary}",
            transform=ax.transAxes,
            fontsize=8.6,
            color="#334E68",
            ha="left",
            va="top",
            bbox=dict(
                boxstyle="round,pad=0.28,rounding_size=0.06",
                facecolor=blend("#5B7C99", "#FFFFFF", 0.90),
                edgecolor=blend("#5B7C99", "#FFFFFF", 0.55),
                linewidth=0.8,
            ),
        )

    ax_note = fig.add_subplot(gs[2, :])
    ax_note.axis("off")
    note_box = mpatches.FancyBboxPatch(
        (0.0, 0.10),
        1.0,
        0.78,
        boxstyle="round,pad=0.02,rounding_size=0.04",
        transform=ax_note.transAxes,
        facecolor=blend("#254E70", "#FFFFFF", 0.92),
        edgecolor=blend("#254E70", "#FFFFFF", 0.55),
        linewidth=0.9,
    )
    ax_note.add_patch(note_box)
    ax_note.text(
        0.02,
        0.77,
        "Suggested figure legend summary",
        transform=ax_note.transAxes,
        fontsize=11.2,
        fontweight="bold",
        color="#102A43",
        ha="left",
        va="top",
    )
    ax_note.text(
        0.02,
        0.54,
        "Multi-panel ideogram view of chromosomal distribution across key sperm-associated gene sets. "
        "The ultra-stringent final and testis high-confidence sets show compact, non-random distributions, "
        "while the druggable target and public proteome panels provide broader reference context. "
        "Together with chromosome-enrichment and nearest-neighbour analyses, these views support non-random "
        "genomic organisation of prioritised sperm-associated genes.",
        transform=ax_note.transAxes,
        fontsize=9.2,
        color="#334E68",
        ha="left",
        va="top",
        wrap=True,
    )

    fig.suptitle(
        "Genomic distribution of prioritised sperm-associated gene sets",
        x=0.06,
        y=0.995,
        ha="left",
        fontsize=19,
        fontweight="bold",
        color="#13293D",
    )

    for ext in ["png", "svg", "pdf"]:
        fig.savefig(OUT_DIR / f"genomics_multipanel_main.{ext}", bbox_inches="tight", facecolor=fig.get_facecolor())
    plt.close(fig)


def load_counts(tsv_path: Path) -> pd.DataFrame:
    """Load chromosome enrichment table with flexible column handling."""
    df = pd.read_csv(tsv_path, sep="\t")
    cols = {c.lower(): c for c in df.columns}
    chrom_col = cols.get("chromosome", cols.get("chr", cols.get("chrom", df.columns[0])))
    value_col = None
    for candidate in ["odds_ratio", "fold_enrichment", "or", "enrichment", "stat"]:
        if candidate in cols:
            value_col = cols[candidate]
            break
    q_col = None
    for candidate in ["q_value", "qvalue", "padj", "fdr", "bh_q", "bh", "q"]:
        if candidate in cols:
            q_col = cols[candidate]
            break
    if value_col is None:
        # fallback to second column
        value_col = df.columns[1]
    out = pd.DataFrame({
        "chromosome": df[chrom_col].astype(str),
        "value": pd.to_numeric(df[value_col], errors="coerce"),
    })
    if q_col is not None:
        out["q"] = pd.to_numeric(df[q_col], errors="coerce")
    else:
        out["q"] = np.nan
    out = out.dropna(subset=["value"])
    return out


def build_supplementary_circos() -> None:
    """Build a circos-style supplementary genomic summary figure."""
    # Use chromosome-enrichment values as tracks
    files = {
        "Strict final": DATA_DIR / "genome_org_Strict_final_GOI_insperm.chromosome_enrichment_bh.tsv",
        "Testis high-confidence": DATA_DIR / "genome_org_Testis_high_confidence_final.chromosome_enrichment_bh.tsv",
        "Druggable targets": DATA_DIR / "genome_org_druggable_targets.chromosome_enrichment_bh.tsv",
        "Public proteome": DATA_DIR / "genome_org_Proteomics_public_present.chromosome_enrichment_bh.tsv",
    }
    colours = {
        "Strict final": "#8F3B76",
        "Testis high-confidence": "#4C956C",
        "Druggable targets": "#C57B57",
        "Public proteome": "#3C6E71",
    }

    chrom_order = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
    n_chr = len(chrom_order)
    theta_edges = np.linspace(0, 2 * np.pi, n_chr + 1)

    fig = plt.figure(figsize=(12, 12), dpi=300)
    ax = plt.subplot(111, polar=True)
    fig.patch.set_facecolor("white")
    ax.set_facecolor("white")
    ax.set_theta_direction(-1)
    ax.set_theta_offset(np.pi / 2.0)
    ax.set_ylim(0, 5.2)
    ax.grid(False)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.spines["polar"].set_visible(False)

    # Outer chromosome ring
    outer_r0 = 4.42
    outer_h = 0.36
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
        ax.text(
            theta_mid,
            outer_r0 + outer_h + 0.18,
            chrom.replace("chr", ""),
            fontsize=9,
            color="#243B53",
            ha="center",
            va="center",
            rotation=np.degrees(-theta_mid + np.pi / 2),
            rotation_mode="anchor",
        )

    track_radii = {
        "Strict final": (3.60, 0.45),
        "Testis high-confidence": (2.95, 0.45),
        "Druggable targets": (2.30, 0.45),
        "Public proteome": (1.65, 0.45),
    }

    for label, path in files.items():
        df = load_counts(path)
        value_map = {str(c): float(v) for c, v in zip(df["chromosome"], df["value"])}
        values = np.array([value_map.get(ch, 0.0) for ch in chrom_order], dtype=float)
        # Normalise each track independently for visual readability
        vmax = max(values.max(), 1e-9)
        base, height = track_radii[label]
        for i, chrom in enumerate(chrom_order):
            theta0 = theta_edges[i]
            theta1 = theta_edges[i + 1]
            width = theta1 - theta0
            val = values[i]
            frac = val / vmax if vmax > 0 else 0.0
            fill = height * frac
            ax.bar(
                x=theta0 + width / 2,
                height=fill,
                width=width * 0.88,
                bottom=base,
                color=blend(colours[label], "#FFFFFF", 0.12),
                edgecolor=blend(colours[label], "#FFFFFF", 0.45),
                linewidth=0.5,
                align="center",
                zorder=2,
                alpha=0.95,
            )
        # Track label
        ax.text(
            np.pi / 2,
            base + height / 2,
            label,
            fontsize=10,
            fontweight="bold",
            color=colours[label],
            ha="center",
            va="center",
            bbox=dict(
                boxstyle="round,pad=0.18,rounding_size=0.04",
                facecolor=blend(colours[label], "#FFFFFF", 0.90),
                edgecolor="none",
            ),
        )

    # Inner annotation
    ax.text(
        0,
        0.30,
        "Supplementary\ncircos-style summary",
        ha="center",
        va="center",
        fontsize=15,
        fontweight="bold",
        color="#102A43",
    )
    ax.text(
        0,
        -0.15,
        "Outer ring: chromosomes\nInner tracks: relative chromosome-enrichment signal",
        ha="center",
        va="center",
        fontsize=9.2,
        color="#486581",
    )

    fig.suptitle(
        "Supplementary circos-style view of chromosome enrichment across prioritised gene sets",
        x=0.5,
        y=0.98,
        ha="center",
        fontsize=17,
        fontweight="bold",
        color="#13293D",
    )

    for ext in ["png", "svg", "pdf"]:
        fig.savefig(OUT_DIR / f"genomics_circos_supplementary.{ext}", bbox_inches="tight", facecolor=fig.get_facecolor())
    plt.close(fig)


if __name__ == "__main__":
    build_main_multipanel()
    build_supplementary_circos()
