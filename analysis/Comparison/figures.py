"""Draw the matched comparison and external tissue check from the released TSVs."""

from __future__ import annotations

import argparse
import logging
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import PercentFormatter

from records import EPS, ROOT, flag, manifest, require, table

INK = "#16344b"
TEAL = "#007b70"
OCHRE = "#b24b17"
BLUE = "#356096"
GREY = "#9faebb"
GRID = "#dce4e8"


def plot_data(*, folder: Path) -> tuple:
    """Validate all plotted denominators and identify the eight peptide candidates."""
    manifest(folder=folder, verify=True)
    rows = table(path=folder / "candidates.tsv")
    pairs = [r for r in rows if flag(value=r["dual"])]
    hpa = [r for r in rows if flag(value=r["hpa_matched"])]
    examples = sorted(
        [r for r in rows if int(r["within_gene_peptides"] or 0)], key=lambda row: row["symbol"]
    )
    require(
        valid=(len(pairs), len(hpa), len(examples)) == (79, 367, 8), message="Unexpected cohorts"
    )
    sensitivity = table(path=folder / "sensitivity.tsv")
    return pairs, hpa, examples, sensitivity


def panel(*, ax, label: str, title: str) -> None:
    """Set consistent typography and gridlines for two-column journal figures."""
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["bottom", "left"]].set_color(GREY)
    ax.set_title(title, loc="left", pad=38, fontsize=12.5, fontweight="regular", color=INK)
    ax.text(-0.12, 1.17, label, weight="bold", size=15, transform=ax.transAxes, color=INK)
    ax.grid(axis="y", color=GRID, linewidth=0.65, zorder=0)
    ax.set_axisbelow(True)
    ax.tick_params(length=3, color=GREY, labelsize=9, pad=5)


def matched(*, pairs: list, thresholds: list):
    """Show how gene-level quantification and the sperm RNA rule affect membership."""
    fig, axes = plt.subplots(1, 2, figsize=(11.4, 5.3), gridspec_kw={"width_ratios": [1, 1]})
    fig.subplots_adjust(left=0.087, right=0.98, bottom=0.19, top=0.79, wspace=0.32)
    a, b = axes
    panel(ax=a, label="A", title="Whole-gene expression in 79 candidates")
    panel(ax=b, label="B", title="Sperm RNA threshold")
    for key, colour, symbol in [
        ("both_elsewhere", TEAL, "o"),
        ("both_testis", BLUE, "s"),
        ("gene_only_testis", OCHRE, "^"),
        ("sum_only_testis", OCHRE, "^"),
    ]:
        case = [r for r in pairs if r["comparison"] == key]
        x = [math.log2(float(r["gtex_ratio"])) for r in case]
        y = [
            math.log2((float(r["sum_testis"]) + EPS) / (float(r["sum_other"]) + EPS))
            for r in case
        ]
        a.scatter(
            x, y, c=colour, edgecolors="white", linewidths=0.55, s=38, marker=symbol, zorder=3
        )
    a.axhline(0, color=INK, lw=0.9)
    a.axvline(0, color=INK, lw=0.9)
    a.set(
        xlim=(-4.8, 1.9),
        ylim=(-3.8, 1.42),
        xlabel="Gene TPM matrix, log₂(testis / highest other)",
        ylabel="Summed transcript TPM, log₂(testis / highest other)",
    )
    for x, y, n, c in [
        (-4.55, 1.04, 16, OCHRE),
        (0.88, 1.04, 11, BLUE),
        (-4.55, -3.51, 49, TEAL),
        (1.17, -3.51, 3, OCHRE),
    ]:
        a.text(x, y, str(n), size=12, color=c, fontweight="bold")
    a.text(
        0.0,
        1.043,
        "Each point represents one gene. Numbers give quadrant totals.",
        transform=a.transAxes,
        fontsize=9,
        color=INK,
    )
    colours = (BLUE, OCHRE, TEAL)
    x = np.arange(3)
    for index, (key, name) in enumerate(
        zip(
            ("dual_panel", "outside_core", "both_elsewhere"),
            ("Both assays", "Outside core", "Both peak elsewhere"),
        )
    ):
        vals = [int(r[key]) for r in thresholds]
        obj = b.bar(x + (0.245 * (index - 1)), vals, 0.22, color=colours[index], label=name)
        b.bar_label(obj, padding=3, fontsize=10)
    b.set_xticks(x, [f"> {float(r['sperm_tpm_gt']):g}" for r in thresholds])
    b.set(
        ylabel="Transcript candidates (genes)",
        xlabel="Minimum sperm RNA abundance (TPM)",
        ylim=(0, 89),
    )
    b.legend(
        loc="lower left",
        bbox_to_anchor=(-0.02, 1.005),
        ncol=3,
        frameon=False,
        handlelength=1.1,
        handletextpad=0.4,
        columnspacing=1,
        fontsize=8.8,
        borderaxespad=0,
    )
    return fig


def atlas(*, hpa: list, examples: list):
    """Plot external tissue usage and the eight candidates with distinguishing peptides."""
    fig, axes = plt.subplots(1, 2, figsize=(11.4, 5.6), gridspec_kw={"width_ratios": [0.95, 1.1]})
    fig.subplots_adjust(left=0.086, right=0.98, bottom=0.19, top=0.79, wspace=0.34)
    a, b = axes
    panel(ax=a, label="A", title="Transcript usage in the Human Protein Atlas")
    panel(ax=b, label="B", title="Candidates with distinguishing sperm peptides")
    for chosen, col, marker, name in [
        (False, GREY, "o", "Other matched transcripts (321)"),
        (True, TEAL, "D", "Both peak elsewhere (46)"),
    ]:
        group = [r for r in hpa if flag(value=r["concordant_missed"]) == chosen]
        a.scatter(
            [float(r["hpa_other_max_share"]) for r in group],
            [float(r["hpa_testis_share"]) for r in group],
            s=21 if not chosen else 31,
            color=col,
            marker=marker,
            edgecolors="white",
            linewidths=0.4,
            alpha=0.85,
            zorder=4 if chosen else 3,
            label=name,
        )
    a.plot([0, 1], [0, 1], color=INK, lw=0.85, ls="--")
    a.plot([0, 0.5], [0, 1], color=OCHRE, lw=1)
    a.axhline(0.25, lw=0.8, color=INK, ls=":")
    a.set(
        xlim=(-0.023, 1.035),
        ylim=(-0.023, 1.035),
        xlabel="Highest median share in another tissue",
        ylabel="Median share in testis",
    )
    a.xaxis.set_major_formatter(PercentFormatter(1))
    a.yaxis.set_major_formatter(PercentFormatter(1))
    a.legend(
        loc="lower left",
        bbox_to_anchor=(-0.021, 1.005),
        ncol=2,
        frameon=False,
        handlelength=0.9,
        handletextpad=0.4,
        columnspacing=1,
        fontsize=8.5,
        borderaxespad=0,
    )
    pos = np.arange(len(examples))
    b.grid(axis="y", visible=False)
    b.grid(axis="x", color=GRID, lw=0.65)
    for i, (label, key, c, marker) in enumerate(
        [
            ("GTEx testis", "gtex_share", BLUE, "s"),
            ("HPA testis", "hpa_testis_share", TEAL, "o"),
            ("HPA highest other", "hpa_other_max_share", OCHRE, "^"),
        ]
    ):
        b.scatter(
            [float(r[key]) for r in examples],
            pos + (i - 1) * 0.19,
            label=label,
            marker=marker,
            color=c,
            s=38,
            zorder=4,
        )
    b.set_yticks(pos, [r["symbol"] for r in examples], fontstyle="italic")
    b.set(xlabel="Median share of the gene’s RNA", xlim=(-0.02, 1.02), ylim=(7.6, -0.6))
    b.xaxis.set_major_formatter(PercentFormatter(1))
    b.legend(
        loc="lower left",
        bbox_to_anchor=(-0.012, 1.005),
        ncol=3,
        frameon=False,
        handlelength=1,
        handletextpad=0.5,
        columnspacing=1.4,
        fontsize=9,
        borderaxespad=0,
    )
    return fig


def draw(*, folder: Path, output: Path) -> None:
    """Render journal graphs with embedded text and vector paths, plus a PNG proof."""
    pairs, hpa, examples, thresholds = plot_data(folder=folder)
    output.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 10,
            "axes.labelcolor": INK,
            "xtick.color": INK,
            "ytick.color": INK,
            "text.color": INK,
            "pdf.fonttype": 42,
            "svg.fonttype": "none",
            "axes.labelpad": 8,
        }
    )
    for num, fig in [
        (3, matched(pairs=pairs, thresholds=thresholds)),
        (4, atlas(hpa=hpa, examples=examples)),
    ]:
        for ext in ("pdf", "png", "svg"):
            fig.savefig(output / f"Figure_{num}.{ext}", dpi=240, facecolor="white")
        plt.close(fig)
        logging.getLogger(__name__).info("Rendered Figure %s", num)


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=ROOT / "results")
    parser.add_argument("--output", type=Path, default=ROOT / "plots")
    options = parser.parse_args()
    draw(folder=options.results, output=options.output)
