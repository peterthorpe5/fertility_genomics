"""Generate publication figures and editable vector scenes from canonical public results."""

from __future__ import annotations

import argparse
import json
import logging
from pathlib import Path
import textwrap

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import patches
from matplotlib.colors import to_hex
import numpy as np
import pandas as pd

from public_analysis import MAIN_GENOMIC_SETS, SET_NAMES

LOGGER = logging.getLogger(__name__)
BLUE = "#245886"
ORANGE = "#BE641F"
INK = "#202B35"
GREY = "#71808C"


def path_element(*, points: list, fill: str = "none", stroke: str = "none",
                 stroke_width: float = .7, closed: bool = False) -> dict:
    """Create a native editable path from absolute scene coordinates.

    Args:
        points: At least two finite two-dimensional points in scene pixels.
        fill: Polygon fill colour or none.
        stroke: Path outline colour or none.
        stroke_width: Positive outline width in scene pixels.
        closed: Whether the last point connects to the first.

    Returns:
        A scene element with local path coordinates and its absolute bounds.

    Raises:
        ValueError: If coordinates, point counts or outline width are invalid.
    """
    values = np.asarray(a=points, dtype=float)
    minimum = 3 if closed else 2
    if (values.ndim != 2 or values.shape[1] != 2 or len(values) < minimum
            or not np.isfinite(values).all() or (values < 0).any()
            or not np.isfinite(stroke_width) or stroke_width <= 0):
        raise ValueError("A path requires finite non-negative points and positive line width")
    origin = values.min(axis=0)
    extent = np.maximum(values.max(axis=0) - origin, .01)
    result = element(kind="rectangle", x=float(origin[0]), y=float(origin[1]),
                     width=float(extent[0]), height=float(extent[1]), fill=fill, stroke=stroke)
    result.update(kind="path", points=(values-origin).tolist(),
                  closed=closed, stroke_width=stroke_width)
    return result


def element(*, kind: str, x: float, y: float, width: float = 0, height: float = 0,
            text: str = "", size: float = 20, colour: str = INK,
            fill: str = "none", stroke: str = "none", bold: bool = False,
            align: str = "left") -> dict:
    """Construct a renderer-neutral, editable vector element.

    Args:
        kind: text, rectangle, ellipse or line.
        x: Left coordinate in scene pixels.
        y: Top coordinate in scene pixels.
        width: Width, or horizontal extent for a line.
        height: Height, or vertical extent for a line.
        text: Literal label, including deliberate newlines.
        size: Text size in scene pixels.
        colour: Text colour.
        fill: Shape fill or none.
        stroke: Shape outline or none.
        bold: Whether label text is bold.
        align: left, centre or right text alignment.

    Returns:
        A JSON-compatible element with fully named coordinates and style.

    Raises:
        ValueError: For unsupported elements or non-finite geometry.
    """
    if kind not in {"text", "rectangle", "ellipse", "line"}:
        raise ValueError("Unsupported editable element")
    if not np.isfinite([x, y, width, height, size]).all() or width < 0 or height < 0:
        raise ValueError("Invalid scene geometry")
    return dict(kind=kind, x=x, y=y, width=width, height=height, text=text, size=size,
                colour=colour, fill=fill, stroke=stroke, bold=bold, align=align)


def workflow_scene(*, sets: dict[str, list[str]]) -> dict:
    """Build the candidate selection diagram from canonical counts.

    Args:
        sets: Canonical unique-symbol lists.

    Returns:
        Figure 1 scene containing native text, boxes and lines.
    """
    items = []
    sizes = {key: len(genes) for key, genes in sets.items()}
    shared = len(set(sets["public_proteome"]) & set(sets["sperm_rna"]))
    shared_filters = len(set(sets["strict_candidates"]) & set(sets["tractable_candidates"]))
    labels = [
        (65, 35, 380, 95, "Sperm RNA\n" + f'{sizes["sperm_rna"]:,} genes'),
        (555, 35, 380, 95, "Public proteome\n" + f'{sizes["public_proteome"]:,} genes'),
        (245, 180, 510, 92, "Both sperm assays\n" + f"{shared:,} genes"),
        (245, 330, 510, 92, "Core candidates\n" + f'{sizes["core_candidates"]:,} genes'),
        (65, 490, 380, 95, "Strict candidates\n" + f'{sizes["strict_candidates"]:,} genes'),
        (555, 490, 380, 95, "Tractable candidates\n" + f'{sizes["tractable_candidates"]:,} genes'),
    ]
    for x, y, width, height, label in labels:
        items.append(element(kind="rectangle", x=x, y=y, width=width, height=height,
                             fill="#EDF3F8", stroke=BLUE))
        items.append(element(kind="text", x=x, y=y+17, width=width, height=60,
                             text=label, size=23, bold=True, align="centre"))
    for x, y, w, h in [(255, 130, 0, 35), (745, 130, 0, 35), (255, 165, 490, 0),
                        (500, 165, 0, 15), (500, 272, 0, 58), (500, 422, 0, 35),
                        (255, 457, 490, 0), (255, 457, 0, 33), (745, 457, 0, 33)]:
        items.append(element(kind="line", x=x, y=y, width=w, height=h, stroke=GREY))
    items.append(element(kind="text", x=530, y=288, width=430, height=35,
                         text="Testis-dominant expression", size=19))
    items.append(element(kind="text", x=65, y=601, width=380, height=70,
                         text="tau ≥ 0.99\nlog2 testis/next tissue ≥ 5", size=19, align="centre"))
    items.append(element(kind="text", x=555, y=601, width=380, height=70,
                         text="At least one Open Targets\ntractability flag", size=19, align="centre"))
    items.append(element(kind="text", x=90, y=690, width=820, height=82,
                         text=f"{shared_filters} genes meet both filters\n" +
                         f'{sizes["additional_candidates"]} additional candidates also meet the RNA tissue criteria\nand lie outside the reference',
                         size=19, align="centre"))
    return {"number": 1, "width": 1000, "height": 780, "elements": items}


def overlap_scene(*, sets: dict[str, list[str]]) -> dict:
    """Draw schematic two-set overlaps, including the correct exclusive regions.

    Args:
        sets: Canonical unique-symbol lists.

    Returns:
        Figure 2 scene with all counts calculated from list intersections.
    """
    items = []
    panels = [(0, "a", "Public sperm assays", "public_proteome", "sperm_rna", None),
              (510, "b", "Filters within core candidates", "strict_candidates",
               "tractable_candidates", "core_candidates")]
    for offset, letter, title, left, right, parent in panels:
        a, b = set(sets[left]), set(sets[right])
        items.append(element(kind="text", x=offset+10, y=12, width=480, height=35,
                             text=letter + "  " + title, size=22, bold=True))
        for x, colour in [(offset+25, BLUE), (offset+205, ORANGE)]:
            items.append(element(kind="ellipse", x=x, y=105, width=260, height=260,
                                 stroke=colour))
        items.append(element(kind="text", x=offset+5, y=62, width=270, height=35,
                             text=SET_NAMES[left], size=19, colour=BLUE, align="centre"))
        items.append(element(kind="text", x=offset+215, y=62, width=275, height=35,
                             text=SET_NAMES[right], size=19, colour=ORANGE, align="centre"))
        for x, label in [(offset+76, len(a-b)), (offset+235, len(a & b)), (offset+385, len(b-a))]:
            items.append(element(kind="text", x=x-38, y=217, width=85, height=45,
                                 text=f"{label:,}", size=28, bold=True, align="centre"))
        if parent:
            neither = len(set(sets[parent]) - a - b)
            items.append(element(kind="text", x=offset+40, y=393, width=420, height=45,
                                 text=f"Neither filter: {neither}", size=21, align="centre"))
    return {"number": 2, "width": 1000, "height": 455, "elements": items}


def go_scene(*, results: pd.DataFrame) -> dict:
    """Plot corrected GO terms using the observed annotated molecular background.

    Args:
        results: Complete local GO test table with adjusted probabilities.

    Returns:
        Figure 3 scene with exact term labels, q values and gene overlaps.
    """
    items = []
    for key, letter, offset in [("strict_candidates", "a", 0),
                                 ("tractable_candidates", "b", 510)]:
        frame = results.loc[results.set_id.eq(key) & results.namespace.eq("BP") &
                            results.bh_q_all_go_within_query.lt(.05)].sort_values(
                                by=["bh_q_all_go_within_query", "go_id"]).head(5)
        items.append(element(kind="text", x=offset+5, y=12, width=485, height=40,
                             text=letter+"  "+SET_NAMES[key]+" (BP)", size=23, bold=True))
        for number, row in enumerate(frame.itertuples(index=False)):
            y = 72 + number * 77
            label = textwrap.fill(text=row.term_name, width=29)
            items.append(element(kind="text", x=offset+7, y=y, width=280, height=65,
                                 text=label, size=18))
            length = -np.log10(row.bh_q_all_go_within_query) * 19
            items.append(element(kind="rectangle", x=offset+290, y=y+10, width=length,
                                 height=25, fill=BLUE if letter == "a" else ORANGE))
            items.append(element(kind="text", x=offset+295+length, y=y+8, width=47, height=35,
                                 text=str(row.overlap), size=18))
        for tick in [0, 2, 4, 6, 8]:
            items.append(element(kind="text", x=offset+280+tick*19, y=466, width=32, height=30,
                                 text=str(tick), size=17, align="centre"))
        items.append(element(kind="line", x=offset+290, y=460, width=152, stroke=GREY))
        items.append(element(kind="text", x=offset+277, y=500, width=205, height=35,
                             text="−log10 BH q", size=18, align="centre"))
    additional = results.loc[results.set_id.eq("additional_candidates") &
                              results.bh_q_all_go_within_query.lt(.05)]
    items.append(element(kind="text", x=7, y=571, width=965, height=40,
                         text="c  Additional candidates", size=23, bold=True))
    for row in additional.itertuples(index=False):
        items.append(element(kind="text", x=7, y=623, width=960, height=35,
                             text=f"{row.term_name} ({row.namespace}): {row.overlap} genes, BH q = {row.bh_q_all_go_within_query:.4f}",
                             size=21))
    items.append(element(kind="text", x=7, y=674, width=960, height=35,
                         text="No BP or MF term passes correction in the additional candidates", size=19))
    return {"number": 3, "width": 1000, "height": 730, "elements": items}


def expression_scene(*, expression: dict) -> dict:
    """Show CATSPERZ tissue medians without implying donor-level distributions.

    Args:
        expression: GTEx tissue names and exactly one CATSPERZ row.

    Returns:
        Figure 4 scene for the ten highest tissue medians.

    Raises:
        ValueError: If there is no unique expression row or values are invalid.
    """
    if len(expression["rows"]) != 1:
        raise ValueError("A single CATSPERZ expression record is required")
    values = np.asarray(expression["rows"][0][1:], dtype=float)
    if not np.isfinite(values).all() or (values < 0).any():
        raise ValueError("TPM medians must be finite and non-negative")
    tissues = np.asarray(expression["columns"][1:])
    order = np.argsort(-values, kind="stable")[:10]
    items = [element(kind="text", x=10, y=10, width=970, height=40,
                      text="CATSPERZ: highest GTEx v11 tissue medians", size=25, bold=True)]
    for position, index in enumerate(order):
        y = 80 + position * 48
        label = tissues[index].replace("Brain - ", "Brain: ")
        items.append(element(kind="text", x=10, y=y, width=490, height=35, text=label, size=19))
        length = (np.log10(values[index] + .1) + 1) / 4.2 * 360
        items.append(element(kind="rectangle", x=510, y=y+4, width=length, height=26,
                             fill=ORANGE if tissues[index] == "Testis" else BLUE))
        items.append(element(kind="text", x=520+length, y=y, width=100, height=35,
                             text=f"{values[index]:.2f}", size=18))
    items.append(element(kind="line", x=510, y=575, width=360, stroke=GREY))
    for tick in [-1, 0, 1, 2, 3]:
        items.append(element(kind="text", x=495+(tick+1)/4.2*360, y=582,
                             width=35, height=30, text=str(tick), size=17, align="centre"))
    items.append(element(kind="text", x=520, y=622, width=350, height=35,
                         text="log10(TPM + 0.1)", size=19, align="centre"))
    items.append(element(kind="text", x=10, y=670, width=970, height=35,
                         text="Labels give untransformed median TPM; all 68 tissues are supplied in the figure data", size=18))
    return {"number": 4, "width": 1000, "height": 720, "elements": items}


def genomic_scene(*, chromosomes: pd.DataFrame, statistics: pd.DataFrame,
                  null_dir: Path) -> dict:
    """Draw chromosome effects and full-null median spacing summaries.

    Args:
        chromosomes: All 168 chromosome tests.
        statistics: Corrected genomic statistics with explicit test families.
        null_dir: Directory containing complete randomisation draws.

    Returns:
        Supplementary Figure S1 with direction, units, intervals and q-value labels.
    """
    items = [element(kind="text", x=5, y=8, width=975, height=40,
                      text="a  Chromosome representation", size=24, bold=True)]
    keys = [*MAIN_GENOMIC_SETS, "clinvar_high_confidence", "clinvar_high_confidence_pathogenic"]
    labels = [str(i) for i in range(1, 23)] + ["X", "Y"]
    colour_map = plt.get_cmap(name="RdBu_r")
    for row_number, key in enumerate(keys):
        label = SET_NAMES[key].replace("ClinVar high confidence pathogenic", "ClinVar HC pathogenic")
        label = label.replace("ClinVar high confidence", "ClinVar HC")
        y = 72 + row_number * 38
        items.append(element(kind="text", x=5, y=y+5, width=230, height=33,
                             text=label, size=18))
        for column, chromosome in enumerate(labels):
            record = chromosomes.loc[chromosomes.set_id.eq(key) &
                                     chromosomes.chromosome.astype(str).eq(chromosome)].iloc[0]
            effect = np.log2(record.odds_ratio) if record.odds_ratio > 0 else -3
            effect = np.clip(a=effect, a_min=-3, a_max=3)
            colour = to_hex(c=colour_map((effect + 3) / 6))
            x = 245 + column * 30
            items.append(element(kind="rectangle", x=x, y=y, width=28, height=34,
                                 fill=colour))
            if record.bh_q_all_168 < .05:
                items.append(element(kind="text", x=x, y=y+1, width=28, height=32,
                                     text="*", size=24, bold=True, align="centre",
                                     colour="#FFFFFF" if abs(effect) > 1.3 else INK))
    for column, chromosome in enumerate(labels):
        items.append(element(kind="text", x=245+column*30, y=44, width=28, height=28,
                             text=chromosome, size=16, align="centre"))
    items.append(element(kind="text", x=245, y=352, width=720, height=30,
                         text="Blue: depleted    White: odds ratio 1    Red: enriched    * BH q < 0.05", size=17))
    items.append(element(kind="text", x=245, y=384, width=720, height=30,
                         text="Colour scale: log2 odds ratio clipped at −3 and +3", size=17))
    items.append(element(kind="text", x=5, y=452, width=975, height=40,
                         text="b  Median nearest-neighbour distance", size=24, bold=True))
    for position, key in enumerate(MAIN_GENOMIC_SETS):
        row = statistics.loc[statistics.set_id.eq(key) &
                              statistics.test_family.eq("primary_median_spacing_5")].iloc[0]
        null = pd.read_csv(filepath_or_buffer=null_dir / key / "primary/complete_null.tsv.gz",
                            sep="\t", usecols=["median_nearest_neighbour_bp"])
        quantiles = np.quantile(a=null.iloc[:, 0].to_numpy() / 1e6, q=[.025, .5, .975])
        y = 523 + position * 51
        items.append(element(kind="text", x=5, y=y-12, width=255, height=35,
                             text=SET_NAMES[key], size=19))
        transformed = 300 + (np.log10(quantiles) + 1.5) / 2.3 * 480
        items.append(element(kind="line", x=transformed[0], y=y, width=transformed[2]-transformed[0],
                             stroke=GREY))
        items.append(element(kind="rectangle", x=transformed[1]-4, y=y-8,
                             width=8, height=16, fill=GREY))
        observed = 300 + (np.log10(row.observed / 1e6) + 1.5) / 2.3 * 480
        items.append(element(kind="ellipse", x=observed-6, y=y-6, width=12, height=12,
                             fill=ORANGE))
        items.append(element(kind="text", x=812, y=y-13, width=180, height=35,
                             text=f"q = {row.bh_q_family:.4g}", size=18))
    for tick in [.05, .1, .2, .5, 1, 2, 5]:
        x = 300 + (np.log10(tick) + 1.5) / 2.3 * 480
        items.append(element(kind="text", x=x-25, y=786, width=50, height=30,
                             text=str(tick), size=17, align="centre"))
    items.append(element(kind="line", x=300, y=780, width=480, stroke=GREY))
    items.append(element(kind="text", x=325, y=827, width=450, height=35,
                         text="Distance (Mb; logarithmic axis)", size=19, align="centre"))
    items.append(element(kind="text", x=55, y=887, width=900, height=40,
                         text="Orange: observed    Grey: null median and 2.5th–97.5th percentiles", size=19,
                         align="centre"))
    return {"number": "S1", "width": 1000, "height": 945, "elements": items}


def render_scene(*, scene: dict, output_dir: Path) -> None:
    """Render an editable scene as publication PNG, PDF and SVG using Matplotlib.

    Args:
        scene: Complete native-element figure scene.
        output_dir: Existing or newly created figure directory.
    """
    width, height = scene["width"], scene["height"]
    plt.rcParams.update({"font.family": "DejaVu Sans", "svg.fonttype": "none",
                         "pdf.fonttype": 42})
    fig = plt.figure(figsize=(width/100, height/100))
    ax = fig.add_axes(rect=(0, 0, 1, 1), xlim=(0, width), ylim=(height, 0))
    ax.set_axis_off()
    for item in scene["elements"]:
        x, y, w, h = [item[key] for key in ["x", "y", "width", "height"]]
        if item["kind"] == "text":
            align = {"left": "left", "centre": "center", "right": "right"}[item["align"]]
            offset = 0 if align == "left" else w/2 if align == "center" else w
            ax.text(x=x+offset, y=y, s=item["text"], fontsize=item["size"]*.75,
                    fontweight="bold" if item["bold"] else "normal", color=item["colour"],
                    ha=align, va="top", linespacing=1.3)
        elif item["kind"] == "line":
            ax.plot([x, x+w], [y, y+h], color=item["stroke"], linewidth=1.2)
        elif item["kind"] == "path":
            values = np.asarray(a=item["points"], dtype=float) + [x, y]
            ax.add_patch(p=patches.Polygon(
                xy=values, closed=item["closed"], facecolor=item["fill"],
                edgecolor=item["stroke"], linewidth=item["stroke_width"]*.75))
        else:
            common = dict(facecolor=item["fill"], edgecolor=item["stroke"], linewidth=1.3)
            shape = (patches.Rectangle(xy=(x, y), width=w, height=h, **common)
                     if item["kind"] == "rectangle" else
                     patches.Ellipse(xy=(x+w/2, y+h/2), width=w, height=h, **common))
            ax.add_patch(p=shape)
    output_dir.mkdir(parents=True, exist_ok=True)
    for suffix in ["png", "pdf", "svg"]:
        destination = output_dir / f'Figure_{scene["number"]}.{suffix}'
        temporary = output_dir / (destination.name + ".tmp")
        fig.savefig(fname=temporary, format=suffix, dpi=200, facecolor="white",
                    metadata={"Creator": "public_rebuild/make_figures.py"})
        temporary.replace(target=destination)
    plt.close(fig=fig)


def main(*, argv=None) -> int:
    """Build all figures from named canonical input and output directories.

    Args:
        argv: Optional named command-line arguments.

    Returns:
        Zero after all rendered figures and editable scene data are saved.
    """
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, required=True)
    parser.add_argument("--results-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--skip-genomic", action="store_true")
    parser.add_argument("--only-figure", type=int, choices=[1, 2, 3, 4, 5, 6, 7])
    args = parser.parse_args(args=argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    logging.getLogger("fontTools").setLevel(logging.WARNING)
    sets = json.loads((args.results_dir / "gene_sets.json").read_text())
    go = pd.read_csv(filepath_or_buffer=args.results_dir / "go_local/all_tests.tsv.gz", sep="\t")
    expression = json.loads((args.input_dir / "catsperz_tissue_medians.json").read_text())
    from restored_figures import expanded_overlap_scene, functional_scene

    master = pd.read_csv(filepath_or_buffer=args.results_dir / "public_genes_master.tsv.gz",
                         sep="\t", low_memory=False)
    scenes = [workflow_scene(sets=sets),
              expanded_overlap_scene(sets=sets, universe=master.gene_key.tolist(),
                                      output_dir=args.output_dir),
              go_scene(results=go), expression_scene(expression=expression)]
    if not args.skip_genomic:
        from genome_plot import genome_scene, prepare_genome_data

        chromosomes = pd.read_csv(
            filepath_or_buffer=args.results_dir / "chromosome_tests.tsv", sep="\t")
        data = prepare_genome_data(
            universe=pd.read_csv(filepath_or_buffer=args.input_dir / "genomic_universe.tsv.gz",
                                 sep="\t", low_memory=False), sets=sets, output_dir=args.output_dir)
        scenes.append(genome_scene(data=data, chromosomes=chromosomes))
        supplement = genomic_scene(
            chromosomes=chromosomes,
            statistics=pd.read_csv(filepath_or_buffer=args.results_dir / "genomic_randomisation.tsv", sep="\t"),
            null_dir=args.results_dir / "nulls")
        supplement["number"] = 6
        scenes.append(supplement)
    scenes.append(functional_scene(
        medians=pd.read_csv(filepath_or_buffer=args.input_dir / "illustrative_tissue_medians.tsv",
                            sep="\t"), master=master,
        mapping=pd.read_csv(filepath_or_buffer=args.results_dir / "string/input_mapping.tsv", sep="\t"),
        edges=pd.read_csv(filepath_or_buffer=args.results_dir / "string/functional_associations_score700.tsv",
                          sep="\t"),
        summary=json.loads((args.results_dir / "string/summary.json").read_text()),
        output_dir=args.output_dir))
    for scene in scenes:
        if args.only_figure is not None and scene["number"] != args.only_figure:
            continue
        render_scene(scene=scene, output_dir=args.output_dir)
        LOGGER.info("Rendered Figure %s", scene["number"])
    (args.output_dir / "editable_figure_scenes.json").write_text(data=json.dumps(scenes, indent=2)+"\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
