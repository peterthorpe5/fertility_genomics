"""Generate original-inspired public overlap, expression and association figure panels."""

from __future__ import annotations

import math
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.colors import to_hex
import numpy as np
import pandas as pd

from extended_results import ILLUSTRATIVE_GENES, exact_membership_patterns
from make_figures import BLUE, GREY, INK, ORANGE, element, overlap_scene, path_element
from public_analysis import SET_NAMES

OVERLAP_KEYS = ("public_proteome", "sperm_rna", "testis_enriched_rna", "strict_candidates",
                "tractable_candidates", "reproductive_reference")


def expanded_overlap_scene(*, sets: dict, universe: list[str],
                           output_dir: Path | None = None) -> dict:
    """Add all exact public membership patterns above the existing two Venn comparisons.

    Args:
        sets: Canonical gene lists, including the complete reproductive reference.
        universe: Public molecular background; annotations are restricted to observed genes.
        output_dir: Optional location for the complete exact-pattern count table.

    Returns:
        Figure 2 with all patterns and the original two corrected Venn panels.
    """
    patterns = exact_membership_patterns(sets=sets, universe=universe, keys=OVERLAP_KEYS)
    if output_dir is not None:
        output_dir.mkdir(parents=True, exist_ok=True)
        patterns.to_csv(path_or_buf=output_dir / "Figure_2_exact_patterns.tsv",
                         sep="\t", index=False)
    items = [element(kind="text", x=8, y=8, width=980, height=35,
                     text="a  Exact memberships in the public molecular background",
                     size=24, bold=True)]
    pitch = 690/len(patterns)
    maximum = float(patterns.genes.max())
    items.append(element(kind="line", x=285, y=274, width=690, stroke=GREY))
    for column, row in enumerate(patterns.itertuples(index=False)):
        x = 285+(column+.5)*pitch
        height = 174*row.genes/maximum
        items.append(element(kind="rectangle", x=x-pitch*.3, y=274-height,
                             width=pitch*.6, height=height, fill=BLUE))
        items.append(element(kind="text", x=x-pitch/2, y=246-height, width=pitch, height=24,
                             text=f"{row.genes:,}", size=15, align="centre"))
        active = [index for index, key in enumerate(OVERLAP_KEYS) if getattr(row, key)]
        if len(active) > 1:
            items.append(element(kind="line", x=x, y=318+active[0]*26,
                                 height=(active[-1]-active[0])*26, stroke=BLUE))
        for index, key in enumerate(OVERLAP_KEYS):
            items.append(element(kind="ellipse", x=x-4, y=314+index*26, width=8, height=8,
                                 fill=BLUE if getattr(row, key) else "#E8ECF1"))
    for index, key in enumerate(OVERLAP_KEYS):
        items.append(element(kind="text", x=8, y=307+index*26, width=262, height=25,
                             text=SET_NAMES[key], size=18))
    items.append(element(kind="text", x=285, y=57, width=690, height=28,
                         text="Genes per exact membership pattern", size=18))
    observed_reference = len(set(sets["reproductive_reference"]) & set(universe))
    items.append(element(kind="text", x=8, y=480, width=980, height=30,
                         text=f"All patterns shown: {len(universe):,} genes in total; "
                              f"reproductive reference restricted to "
                              f"{observed_reference} observed genes",
                         size=17))
    venn = overlap_scene(sets=sets)
    for item in venn["elements"]:
        adjusted = {**item, "y": item["y"]+540}
        if item["kind"] == "text":
            adjusted["text"] = item["text"].replace("a  Public", "b  Public").replace(
                "b  Filters", "c  Filters")
        items.append(adjusted)
    return dict(number=2, width=1000, height=1010, elements=items,
                panel_break=520, panel_b_start=540, exact_patterns=len(patterns))


def selected_tissue_matrix(*, medians: pd.DataFrame, non_testis_tissues: int = 10) -> pd.DataFrame:
    """Select the strongest non-testis expression categories and retain Testis last.

    Args:
        medians: Seven public genes and all 68 tissue-category medians.
        non_testis_tissues: Number of non-testis categories ranked by maximum gene median.

    Returns:
        Tissue-by-gene matrix with untransformed TPM values.

    Raises:
        ValueError: For incomplete genes, tissues or invalid expression values.
    """
    if ("Testis" not in medians or medians.gene_key.duplicated().any()
            or set(medians.gene_key) != set(ILLUSTRATIVE_GENES) or non_testis_tissues <= 0):
        raise ValueError("Seven unique genes and a Testis expression column are required")
    matrix = medians.set_index(keys="gene_key").loc[list(ILLUSTRATIVE_GENES)].drop(
        columns="ensembl_gene_id").T
    if not np.isfinite(matrix.to_numpy(dtype=float)).all() or matrix.lt(other=0).any().any():
        raise ValueError("Tissue medians must be finite and non-negative")
    order = matrix.drop(index="Testis").max(axis=1).rename(index="maximum").reset_index()
    order.columns = ["tissue", "maximum"]
    tissues = order.sort_values(by=["maximum", "tissue"], ascending=[False, True]).head(
        n=non_testis_tissues).tissue.tolist()
    return matrix.loc[tissues+["Testis"]]


def functional_scene(*, medians: pd.DataFrame, master: pd.DataFrame, mapping: pd.DataFrame,
                     edges: pd.DataFrame, summary: dict, output_dir: Path | None = None) -> dict:
    """Build Figure 6 from verified public tissue, class and STRING association data.

    Args:
        medians: Seven genes with all 68 GTEx tissue medians.
        master: Corrected public molecular master table.
        mapping: All 199 strict-candidate STRING mapping outcomes, including unavailable IDs.
        edges: Complete strict-candidate associations at combined score at least 700.
        summary: Verified descriptive network summary.
        output_dir: Optional directory for the exact plotted tissue and class data.

    Returns:
        A fully editable expression heatmap, complete class chart and labelled network.

    Raises:
        ValueError: If source counts or largest-component membership are inconsistent.
    """
    matrix = selected_tissue_matrix(medians=medians)
    classes = master.loc[master.in_tractable_candidates, "predicted_target_class"].value_counts()
    if int(classes.sum()) != 609 or len(mapping) != 199 or len(edges) != summary["unique_edges"]:
        raise ValueError("Figure source counts disagree with the corrected public candidates")
    if output_dir is not None:
        output_dir.mkdir(parents=True, exist_ok=True)
        matrix.rename_axis(index="tissue").to_csv(
            path_or_buf=output_dir / "Figure_7_tissue_medians.tsv", sep="\t")
        classes.rename_axis(index="heuristic_class").rename(index="genes").to_csv(
            path_or_buf=output_dir / "Figure_7_class_counts.tsv", sep="\t")
    items = [element(kind="text", x=8, y=8, width=980, height=32,
                     text="a  Tissue expression in the seven illustrative candidates",
                     size=23, bold=True)]
    x_origin, y_origin, cell_width, cell_height = 330, 90, 92, 27
    maximum = max(1.0, float(np.ceil(np.log10(matrix.to_numpy().max()+1))))
    colour_map = plt.get_cmap(name="YlOrRd")
    for column, gene in enumerate(matrix.columns):
        items.append(element(kind="text", x=x_origin+column*cell_width, y=54,
                             width=cell_width, height=30, text=gene, size=15, bold=True,
                             align="centre"))
    for row_number, (tissue, values) in enumerate(matrix.iterrows()):
        y = y_origin+row_number*cell_height
        label = tissue.replace("Brain - ", "Brain: ").replace("Skin - ", "Skin: ")
        label = label.replace("Nucleus accumbens (basal ganglia)", "Nucleus accumbens")
        label = label.replace("Anterior cingulate cortex", "Anterior cingulate")
        label = label.replace(" (basal ganglia)", "")
        items.append(element(kind="text", x=8, y=y+4, width=310, height=25,
                             text=label, size=16, bold=tissue == "Testis"))
        for column, value in enumerate(values):
            items.append(element(kind="rectangle", x=x_origin+column*cell_width, y=y,
                                 width=cell_width-2, height=cell_height-2,
                                 fill=to_hex(c=colour_map(np.log10(value+1)/maximum))))
    for step in range(60):
        items.append(element(kind="rectangle", x=350+step*4, y=410, width=4.1, height=12,
                             fill=to_hex(c=colour_map(step/59))))
    items.append(element(kind="text", x=350, y=431, width=600, height=28,
                         text=f"0             log10(TPM + 1)             {maximum:g}", size=17))
    items.append(element(kind="text", x=8, y=489, width=390, height=56,
                         text="b  Protein classes in\ntractable candidates", size=22, bold=True))
    items.append(element(kind="text", x=445, y=489, width=550, height=50,
                         text="c  Largest STRING component\nwithin strict candidates",
                         size=22, bold=True))
    labels = {"unknown": "Unknown", "enzyme": "Enzyme", "structural": "Structural",
              "secreted_factor": "Secreted factor", "receptor": "Receptor",
              "transporter": "Transporter", "ion_channel": "Ion channel"}
    for index, (category, count) in enumerate(classes.items()):
        y = 578+index*53
        label = labels.get(category, str(category).replace("_", " ").capitalize())
        items.append(element(kind="text", x=8, y=y+4, width=177, height=30, text=label, size=17))
        width = count/classes.max()*168
        items.append(element(kind="rectangle", x=185, y=y+4, width=width, height=22,
                             fill=BLUE if index else "#9AA9B7"))
        items.append(element(kind="text", x=192+width, y=y+2, width=45, height=28,
                             text=str(count), size=17))
    items.append(element(kind="text", x=8, y=975, width=400, height=28,
                         text="All 609 genes; heuristic classes", size=17))

    genes = summary["largest_component_genes"]
    selected = mapping.loc[mapping.gene_key.isin(values=genes)].set_index(keys="gene_key")
    if set(selected.index) != set(genes):
        raise ValueError("Largest-component genes are absent from the mapping table")
    hub = sorted(genes, key=lambda gene: (-selected.loc[gene, "degree"], gene))[0]
    outer = [gene for gene in genes if gene != hub]
    positions = {hub: (722, 756)}
    for index, gene in enumerate(outer):
        angle = 2*math.pi*index/len(outer)
        positions[gene] = (722+185*math.sin(angle), 756-155*math.cos(angle))
    component_edges = edges.loc[edges.gene_a.isin(values=genes) & edges.gene_b.isin(values=genes)]
    for row in component_edges.itertuples(index=False):
        items.append(path_element(points=[positions[row.gene_a], positions[row.gene_b]],
                                   stroke="#A9B8C7", stroke_width=1.1))
    for gene, (x, y) in positions.items():
        items.append(element(kind="ellipse", x=x-8, y=y-8, width=16, height=16,
                             fill=ORANGE if gene == hub else BLUE))
        items.append(element(kind="text", x=x-55, y=y+12, width=110, height=25,
                             text=gene, size=16, bold=True, align="centre"))
    lines = [f'{len(genes)} genes, {len(component_edges)} edges shown',
             f'Full query: {summary["mapped_genes"]}/199 mapped, '
             f'{summary["genes_with_edges"]} linked',
             f'{summary["unique_edges"]} edges; {summary["isolated_mapped_genes"]} isolates, '
             f'{summary["unmapped_genes"]} unmapped',
             'STRING v12.0; combined score ≥ 700',
             'Functional associations, not proof of physical binding']
    for index, text in enumerate(lines):
        items.append(element(kind="text", x=445, y=960+index*27, width=550, height=26,
                             text=text, size=17 if index < 4 else 16))
    return dict(number=7, width=1000, height=1110, elements=items,
                panel_break=470, panel_b_start=489)
