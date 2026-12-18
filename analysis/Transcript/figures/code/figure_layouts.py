"""Author-supplied results arranged as editable, publication-ready figures."""

from __future__ import annotations

import math

import numpy as np
import pandas as pd

from figure_data import CDS_COLOURS, summarise_data
from figure_scene import Scene, validate_scene

BLUE = "#0072B2"
GREEN = "#009E73"
ORANGE = "#E69F00"
PURPLE = "#7A5195"
GREY = "#A7AFBA"
DARK = "#20252C"
MUTED = "#586575"
GRID = "#E2E7ED"


def base_scene(*, key: str, title: str, subtitle: str, notes: str) -> Scene:
    """Create a white figure with consistent source-deck typography.

    Args:
        key: Stable output stem.
        title: Figure heading.
        subtitle: Short interpretative description.
        notes: Full provenance and interpretation notes.

    Returns:
        Initialised scene.
    """
    scene = Scene(key=key, title=title, notes=notes)
    scene.text(x=48, y=32, w=1504, h=58, text=title, size=35, bold=False)
    scene.text(x=50, y=104, w=1498, h=78, text=subtitle, size=25, colour=MUTED)
    return scene


def card(
    *,
    scene: Scene,
    x: float,
    y: float,
    w: float,
    h: float,
    title: str,
    body: str,
    colour: str,
    size: float = 25,
) -> None:
    """Draw a labelled diagram box with separately padded heading and body.

    Args:
        scene: Destination scene.
        x: Left coordinate.
        y: Top coordinate.
        w: Width.
        h: Height.
        title: Heading text.
        body: Descriptive text.
        colour: Border and heading colour.
        size: Body font size.
    """
    scene.rect(x=x, y=y, w=w, h=h, stroke=colour, stroke_width=2.5)
    scene.text(
        x=x + 22,
        y=y + 20,
        w=w - 44,
        h=75,
        text=title,
        size=29,
        bold=True,
        colour=colour,
        align="center",
    )
    scene.text(
        x=x + 22,
        y=y + 105,
        w=w - 44,
        h=h - 125,
        text=body,
        size=size,
        align="center",
    )


def panel_heading(
    *, scene: Scene, letter: str, title: str, x: float, y: float, w: float
) -> None:
    """Add a panel letter and concise heading.

    Args:
        scene: Destination scene.
        letter: Panel identifier.
        title: Panel title.
        x: Left coordinate.
        y: Top coordinate.
        w: Available width.
    """
    scene.text(x=x, y=y, w=44, h=42, text=letter, size=30, bold=True)
    scene.text(
        x=x + 50, y=y + 3, w=w - 50, h=70, text=title, size=25, bold=True
    )


def workflow_scene(*, counts: dict) -> Scene:
    """Build the corrected selection and parallel-review workflow.

    Returns:
        Editable workflow figure.
    """
    scene = base_scene(
        key="figure_01_workflow",
        title="Figure S6. Selection and review of testis-preferential isoforms",
        subtitle=(
            "One representative transcript is retained per Ensembl gene before"
            " evidence review."
        ),
        notes=(
            "Source: manuscript Methods and Supplementary Tables S1–S4, S6 and"
            " S8. CDS comparison and peptide matching are parallel"
            " descriptions of the review set. Peptide matches are exploratory"
            " sequence matches, not validation of intact isoforms."
        ),
    )
    boxes = [
        (
            60,
            218,
            BLUE,
            "GTEx v11",
            "RSEM transcript TPM\nacross adult tissues",
        ),
        (
            600,
            218,
            BLUE,
            "Within-gene usage",
            "Transcript TPM divided by\nsummed gene TPM",
        ),
        (
            1140,
            218,
            BLUE,
            "Testis screen",
            "TPM ≥ 1; usage ≥ 0.25\nusage ratio ≥ 2\nusage rank ≤ 3",
        ),
        (
            1140,
            514,
            PURPLE,
            "One per gene",
            "4,458 representatives\nacross four priority tiers",
        ),
        (
            600,
            514,
            PURPLE,
            "GENCODE v47",
            "Protein-coding annotation,\nexons and CDS intervals",
        ),
        (
            60,
            514,
            GREEN,
            "Strict candidate set",
            "371 transcripts from\n371 Ensembl gene IDs",
        ),
    ]
    for x, y, colour, title, body in boxes:
        card(
            scene=scene,
            x=x,
            y=y,
            w=400,
            h=248,
            title=title,
            body=body,
            colour=colour,
        )
    scene.arrow(x=460, y=342, x2=600, y2=342)
    scene.arrow(x=1000, y=342, x2=1140, y2=342)
    scene.arrow(x=1340, y=466, x2=1340, y2=514)
    scene.arrow(x=1140, y=638, x2=1000, y2=638)
    scene.arrow(x=600, y=638, x2=460, y2=638)
    card(
        scene=scene,
        x=60,
        y=818,
        w=400,
        h=240,
        title="Review set",
        body=(
            f"Public sperm support\nand targetability\n{counts['review']} candidates"
        ),
        colour=ORANGE,
    )
    scene.arrow(x=260, y=762, x2=260, y2=818)
    card(
        scene=scene,
        x=600,
        y=818,
        w=400,
        h=240,
        title="CDS comparison",
        body=f"{counts['distinct_cds']} with different\nannotated CDS intervals",
        colour=GREEN,
    )
    card(
        scene=scene,
        x=1140,
        y=818,
        w=400,
        h=240,
        title="Peptide matching",
        body=(
            f"{counts['peptide_matches']} with sequence matches\n{counts['distinguishing_matches']} distinguish candidates\nwithin the"
            " same gene"
        ),
        colour=PURPLE,
        size=23,
    )
    scene.arrow(x=460, y=920, x2=600, y2=920)
    scene.line(x=485, y=920, x2=485, y2=790)
    scene.line(x=485, y=790, x2=1340, y2=790)
    scene.arrow(x=1340, y=790, x2=1340, y2=818)
    return scene


def candidate_sets_scene(*, counts: dict) -> Scene:
    """Build the nested candidate-set schematic with parallel review branches.

    Returns:
        Editable candidate-set figure.
    """
    scene = base_scene(
        key="figure_02_candidate_sets",
        title="Figure S7. Candidate sets and complementary evidence checks",
        subtitle=(
            "CDS comparison and peptide matching describe the same"
            f" {counts['review']}-candidate public review set."
        ),
        notes=(
            "Source: manuscript Results and Supplementary Tables S1, S3, S4,"
            " S6, S8. The eight distinguishing candidates are a subset of the"
            f" {counts['peptide_matches']} with any peptide match. Distinguishing is relative to the"
            " same-gene GENCODE reference proteins examined."
        ),
    )
    card(
        scene=scene,
        x=60,
        y=360,
        w=330,
        h=315,
        title="4,458",
        body=(
            "Representative\ntestis-preferential\ntranscripts\nacross four"
            " tiers"
        ),
        colour=BLUE,
    )
    card(
        scene=scene,
        x=450,
        y=360,
        w=330,
        h=315,
        title="371",
        body="Strict protein-coding\nisoform-rescue\ncandidates",
        colour=GREEN,
    )
    card(
        scene=scene,
        x=840,
        y=360,
        w=330,
        h=315,
        title=str(counts["review"]),
        body=(
            "Public sperm evidence\nplus a tractability or\naccessibility annotation"
        ),
        colour=ORANGE,
    )
    scene.arrow(x=390, y=518, x2=450, y2=518)
    scene.arrow(x=780, y=518, x2=840, y2=518)
    card(
        scene=scene,
        x=1230,
        y=206,
        w=320,
        h=340,
        title="CDS intervals",
        body=(
            f"{counts['distinct_cds']} different\n{counts['same_cds']} same CDS with\nexon or UTR differences\n{counts['no_comparator']} self-comparison"
        ),
        colour=GREEN,
        size=24,
    )
    card(
        scene=scene,
        x=1230,
        y=640,
        w=320,
        h=360,
        title="Peptide matches",
        body=(
            f"{counts['peptide_matches']} with any match\n{counts['distinguishing_matches']} distinguishing\nwithin the same"
            " gene\n\nExploratory matches"
        ),
        colour=PURPLE,
        size=24,
    )
    scene.arrow(x=1170, y=518, x2=1230, y2=376)
    scene.arrow(x=1170, y=518, x2=1230, y2=820)
    scene.text(
        x=70,
        y=860,
        w=1070,
        h=150,
        size=26,
        colour=MUTED,
        text=(
            "Review-set membership is assigned at gene level. Structural"
            " comparisons and peptide sequence matches provide additional,"
            " isoform-aware descriptions."
        ),
    )
    return scene


def priority_scene() -> Scene:
    """Build the original four-tier count graph with readable labels.

    Returns:
        Editable priority-tier figure.
    """
    scene = base_scene(
        key="figure_03_priority_tiers",
        title="Figure S8. Priority tiers among 4,458 representative candidates",
        subtitle=(
            "Each candidate represents one selected testis-preferential"
            " transcript per Ensembl gene ID."
        ),
        notes=(
            "Source: original Figure 3 source table and manuscript Results."
            " Tier counts are 371, 510, 511 and 3,066; denominator 4,458."
            " Membership is retained unchanged."
        ),
    )
    labels = [
        "Tier 1: protein-coding isoform rescue",
        "Tier 2: rescue; non-coding or uncertain",
        "Tier 3: protein-coding; no broad-gene rescue",
        "Tier 4: other testis-preferential transcript",
    ]
    values = [371, 510, 511, 3066]
    colours = [BLUE, GREEN, "#56B4E9", "#56B4E9"]
    left, top, width, maximum = 660, 250, 760, 3500
    for tick in range(0, 3501, 500):
        px = left + width * tick / maximum
        scene.line(x=px, y=top - 15, x2=px, y2=950, colour=GRID, width=1)
        scene.text(
            x=px - 45,
            y=967,
            w=90,
            h=36,
            text=f"{tick:,}",
            size=22,
            align="center",
        )
    for index, (label, value, colour) in enumerate(
        zip(labels, values, colours)
    ):
        y = top + index * 175
        scene.text(
            x=55, y=y + 25, w=570, h=82, text=label, size=27, align="right"
        )
        length = width * value / maximum
        scene.rect(
            x=left,
            y=y,
            w=length,
            h=102,
            fill=colour,
            name=f"tier_{index + 1}_n_{value}",
        )
        scene.text(
            x=left + length + 14,
            y=y + 22,
            w=150,
            h=80,
            text=f"{value:,}\n({value / 4458:.1%})",
            size=25,
            bold=True,
        )
    scene.line(x=left, y=950, x2=left + width, y2=950, colour=DARK)
    scene.text(
        x=680,
        y=1030,
        w=720,
        h=40,
        text="Representative transcript candidates",
        size=27,
        align="center",
    )
    return scene


def evidence_scene(*, data: pd.DataFrame) -> Scene:
    """Combine the CDS and exploratory peptide summaries as two panels.

    Args:
        data: Checked candidate snapshot.

    Returns:
        Editable two-panel evidence figure.
    """
    counts = summarise_data(data=data)
    scene = base_scene(
        key="figure_04_structural_and_peptide_evidence",
        title=(
            "Figure S11. Structural comparisons and exploratory peptide matches"
        ),
        subtitle=(
            f"Both panels describe the same {counts['review']} public review candidates."
        ),
        notes=(
            "Table S4 compares GENCODE v47 coding intervals. A self-comparison has no distinct "
            "transcript comparator. Tables S6–S8 summarise exact matches to PXD037531 peptides. "
            "Specificity is assessed among the annotated translations of the same gene."
        ),
    )
    panel_heading(
        scene=scene,
        letter="A",
        title="Annotated structure",
        x=55,
        y=218,
        w=705,
    )
    panel_heading(
        scene=scene,
        letter="B",
        title="Peptide sequence matches",
        x=835,
        y=218,
        w=710,
    )
    first = [
        ("Different CDS intervals", counts["distinct_cds"], GREEN),
        ("Same CDS, exon or UTR difference", counts["same_cds"], BLUE),
        ("No distinct comparator", counts["no_comparator"], GREY),
    ]
    second = [
        ("All review candidates", counts["review"], GREY),
        ("Any peptide match", counts["peptide_matches"], BLUE),
        (
            "Distinguishing within gene",
            counts["distinguishing_matches"],
            PURPLE,
        ),
    ]
    for panel_x, rows in ((55, first), (835, second)):
        for index, (label, value, colour) in enumerate(rows):
            y = 330 + index * 180
            scene.text(
                x=panel_x + 5, y=y - 5, w=680, h=60, text=label, size=26
            )
            scene.rect(
                x=panel_x + 8,
                y=y + 65,
                w=530 * value / counts["review"],
                h=60,
                fill=colour,
                name=f"{label}_n_{value}",
            )
            scene.text(
                x=panel_x + 555,
                y=y + 66,
                w=135,
                h=75,
                text=f"{value}\n({value / counts['review']:.1%})",
                size=25,
                bold=True,
            )
    scene.text(
        x=65,
        y=918,
        w=680,
        h=130,
        size=24,
        colour=MUTED,
        text=(
            f"Among the {counts['distinct_cds']} with different coding regions:\n"
            f"{counts['partial']} partial overlaps · {counts['subset']} subsets · {counts['superset']} supersets"
        ),
    )
    scene.text(
        x=845,
        y=918,
        w=680,
        h=130,
        size=24,
        colour=MUTED,
        text=(
            f"The {counts['distinguishing_matches']} candidates with distinguishing peptides are "
            f"included among the {counts['peptide_matches']} with any match."
        ),
    )
    return scene


def ranking_scene(*, data: pd.DataFrame) -> Scene:
    """Pair the existing top-20 ranking with aligned expression and match data.

    Args:
        data: Checked candidate snapshot.

    Returns:
        Editable two-panel ranking figure.
    """
    rows = (
        data.loc[data["biological_review_class"].eq("cds_changing_candidate")]
        .sort_values(
            by=["strict_rank"],
        )
        .head(n=20)
    )
    scene = base_scene(
        key="figure_05_ranked_candidates",
        title=(
            "Figure S12. Highest-scoring candidates with different CDS intervals"
        ),
        subtitle=(
            "The same 20 candidates are aligned across panels; the review"
            " score is a ranking measure, not a probability."
        ),
        notes=(
            "Source: Tables S3 and S13. Each row shows the public integrated score, testis "
            "usage, testis TPM and number of matching deposited peptide sequences. "
            "Shading is scaled within each column."
        ),
    )
    panel_heading(
        scene=scene,
        letter="A",
        title="Integrated review score",
        x=50,
        y=206,
        w=860,
    )
    panel_heading(
        scene=scene,
        letter="B",
        title="Expression and peptide matches",
        x=965,
        y=206,
        w=585,
    )
    x0, width, top, step = 225, 640, 328, 31.8
    for tick in (0, 50, 100, 150):
        px = x0 + width * tick / 150
        scene.line(
            x=px, y=top - 12, x2=px, y2=top + step * 20, colour=GRID, width=1
        )
        scene.text(
            x=px - 35,
            y=top + step * 20 + 15,
            w=70,
            h=32,
            text=str(tick),
            size=21,
            align="center",
        )
    columns = [
        "target_median_isoform_usage",
        "target_median_tpm",
        "n_observed_peptides_mapping_candidate",
    ]
    heads = ["Testis usage\n(%)", "Testis\nTPM", "Matching\npeptides (n)"]
    col_x = [1000, 1182, 1364]
    for x, head in zip(col_x, heads):
        scene.text(x=x, y=274, w=167, h=55, text=head, size=20, align="center")
    for index, (_, row) in enumerate(rows.iterrows()):
        y = top + index * step
        gene = row["gene_symbol"]
        scene.text(
            x=53,
            y=y + 1,
            w=154,
            h=31,
            text=gene,
            size=23,
            align="right",
            italic=True,
        )
        score = float(row["integrated_review_score"])
        length = width * score / 150
        scene.rect(
            x=x0,
            y=y + 3,
            w=length,
            h=24,
            fill=CDS_COLOURS[row["cds_change_class"]],
            name=f"score_{gene}_{score:.4f}",
        )
        scene.text(
            x=x0 + length + 7,
            y=y + 1,
            w=78,
            h=31,
            text=f"{score:.1f}",
            size=19,
        )
        for x, column in zip(col_x, columns):
            value = float(row[column])
            fraction = value / max(float(rows[column].max()), 1)
            shade = tuple(
                round(255 * (1 - 0.34 * fraction) + base * 0.34 * fraction)
                for base in (0, 114, 178)
            )
            fill = "#" + "".join(f"{item:02X}" for item in shade)
            scene.rect(x=x, y=y, w=167, h=step - 2, fill=fill)
            label = (
                f"{value * 100:.1f}"
                if column.endswith("usage")
                else (
                    f"{value:.1f}"
                    if column.endswith("tpm")
                    else f"{value:.0f}"
                )
            )
            scene.text(
                x=x, y=y + 1, w=167, h=31, text=label, size=21, align="center"
            )
    legends = [
        (BLUE, "Partial CDS overlap"),
        (GREEN, "Candidate CDS subset"),
        (ORANGE, "Candidate CDS superset"),
    ]
    for x, (colour, label) in zip((75, 565, 1085), legends):
        scene.rect(x=x, y=1042, w=28, h=23, fill=colour)
        scene.text(x=x + 42, y=1036, w=395, h=44, text=label, size=24)
    return scene


def gene_panel(
    *,
    scene: Scene,
    model: dict,
    data: pd.DataFrame,
    x: float,
    y: float,
    w: float,
    h: float,
    letter: str,
    detailed: bool,
) -> None:
    """Draw source gene-model coordinates as native transcript components.

    Args:
        scene: Destination scene.
        model: Vector geometry with candidate and comparator identifiers.
        data: Candidate expression data.
        x: Left coordinate.
        y: Top coordinate.
        w: Panel width.
        h: Panel height.
        letter: Optional panel letter.
        detailed: Whether to include all original annotated tracks.
    """
    gene = model["gene"]
    row = data.loc[data["gene_symbol"].eq(gene)].iloc[0]
    heading = f"{letter}  {gene}" if letter else gene
    scene.text(x=x, y=y, w=w, h=42, text=heading, size=29, bold=True)
    scene.text(
        x=x,
        y=y + 48,
        w=w,
        h=60,
        size=20,
        colour=MUTED,
        text=(
            f"{model['chromosome']} ({model['strand']} strand) · testis TPM"
            f" {row['target_median_tpm']:.1f} · usage"
            f" {row['target_median_isoform_usage']:.1%}"
        ),
    )
    tracks = model["tracks"]
    if not detailed:
        tracks = [
            item
            for item in tracks
            if item["label"] == "Collapsed gene model"
            or item["label"].startswith(("P: ", "S: "))
            or item["label"] == model["reference_id"]
        ]
    plot_left = x + (300 if detailed else 222)
    plot_width = w - (340 if detailed else 248)
    low, high = model["minimum"], model["maximum"]
    increment = (h - 200) / max(len(tracks), 3)
    first_y = y + 150
    for index, track in enumerate(tracks):
        cy = first_y + index * increment
        candidate = track["label"].startswith(("P: ", "S: "))
        collapsed = track["label"] == "Collapsed gene model"
        comparator = track["label"] == model["reference_id"]
        colour = (
            "#D55E00"
            if candidate
            else (DARK if collapsed else (BLUE if comparator else GREY))
        )
        label = (
            "All annotated exons"
            if collapsed
            else (
                "Candidate\n" + track["label"][3:]
                if candidate
                else (
                    "Selected comparator\n" + track["label"]
                    if comparator
                    else track["label"]
                )
            )
        )
        scene.text(
            x=x,
            y=cy - 22,
            w=plot_left - x - 16,
            h=65,
            text=label,
            size=20 if detailed else 17,
            colour=colour,
        )
        sx = plot_left + (track["start"] - low) * plot_width / (high - low)
        ex = plot_left + (track["end"] - low) * plot_width / (high - low)
        scene.line(x=sx, y=cy, x2=ex, y2=cy, colour=colour, width=1.6)
        maximum_height = max(rect["height"] for rect in track["rectangles"])
        for number, rect in enumerate(track["rectangles"]):
            rx = plot_left + (rect["start"] - low) * plot_width / (high - low)
            rw = (rect["end"] - rect["start"]) * plot_width / (high - low)
            rh = 19 * rect["height"] / maximum_height
            scene.rect(
                x=rx,
                y=cy - rh / 2,
                w=max(rw, 0.7),
                h=rh,
                fill=colour,
                name=f"{gene}_{track['label']}_exon_component_{number + 1}",
            )
    axis_y = y + h - 57
    scene.line(
        x=plot_left,
        y=axis_y,
        x2=plot_left + plot_width,
        y2=axis_y,
        colour=GREY,
        width=1,
    )
    for value in (low, round((low + high) / 2), high):
        px = plot_left + (value - low) * plot_width / (high - low)
        scene.line(x=px, y=axis_y, x2=px, y2=axis_y + 7, colour=GREY, width=1)
        scene.text(
            x=px - 63,
            y=axis_y + 10,
            w=126,
            h=30,
            text=f"{value / 1e6:.3f}",
            size=18,
            align="center",
        )
    scene.text(
        x=plot_left,
        y=axis_y + 40,
        w=plot_width,
        h=30,
        text="Genomic position (Mb)",
        size=18,
        align="center",
        colour=MUTED,
    )


def gene_models_scene(*, data: pd.DataFrame, models: list[dict]) -> Scene:
    """Build the four-panel gene-model figure using the original exon geometry.

    Args:
        data: Checked candidate data.
        models: Four recovered vector models.

    Returns:
        Editable structural-example figure.
    """
    scene = base_scene(
        key="figure_06_gene_models",
        title=(
            "Figure 5. Candidate structures and selected annotated comparators"
        ),
        subtitle=(
            "Each panel shows the annotated exon catalogue, the candidate and"
            " its selected same-gene comparator."
        ),
        notes=(
            "Source: original author-supplied vector gene models, GENCODE v47"
            " and Supplementary Tables S1/S4. Coordinates and exon/CDS"
            " thickness are recovered from source vector geometry. Thick"
            " transcript components denote CDS; thin components denote exonic"
            " UTR sequence; lines denote introns. Collapsed tracks show the"
            " union of annotated exons. Candidate expression values are from"
            " GTEx v11. Source gene models contain other annotated"
            " transcripts, supplied on the four detail slides. These"
            " structural examples do not establish intact protein isoforms."
        ),
    )
    for index, model in enumerate(models):
        gene_panel(
            scene=scene,
            model=model,
            data=data,
            x=55 + (index % 2) * 780,
            y=206 + (index // 2) * 405,
            w=710,
            h=365,
            letter="ABCD"[index],
            detailed=False,
        )
    scene.text(
        x=65,
        y=1035,
        w=1470,
        h=62,
        size=21,
        colour=MUTED,
        text=(
            "Orange: candidate · Blue: selected comparator · Black: exon"
            " catalogue. Thick blocks: CDS; thin blocks: UTR; lines: introns."
            " Full annotated tracks are supplied separately."
        ),
    )
    return scene


def gene_detail_scene(*, data: pd.DataFrame, model: dict) -> Scene:
    """Build an editable detail slide with all original transcript tracks.

    Args:
        data: Checked candidate data.
        model: Original vector geometry for one gene.

    Returns:
        Editable gene-model detail scene.
    """
    scene = base_scene(
        key=f"detail_{model['gene']}",
        title=f"Gene-model detail: {model['gene']}",
        subtitle=(
            "Full annotated transcript tracks from the original supplied"
            " vector figure."
        ),
        notes=(
            "Source: original author-supplied vector figure; GENCODE v47;"
            " Supplementary Tables S1 and S4. Coordinates retain the source"
            " figure boundary convention. This is a drawing snapshot, not a"
            " new annotation analysis."
        ),
    )
    gene_panel(
        scene=scene,
        model=model,
        data=data,
        x=70,
        y=195,
        w=1420,
        h=810,
        letter="",
        detailed=True,
    )
    scene.text(
        x=70,
        y=1064,
        w=1460,
        h=40,
        size=21,
        colour=MUTED,
        text=(
            "Orange: candidate · Blue: selected comparator · Grey: other"
            " transcripts · Thick blocks: CDS; thin blocks: UTR; lines:"
            " introns"
        ),
    )
    return scene


def scatter_panel(
    *,
    scene: Scene,
    data: pd.DataFrame,
    x: float,
    y: float,
    w: float,
    h: float,
    x_column: str,
    y_column: str,
    x_label: str,
    y_label: str,
    log_x: bool = False,
) -> None:
    """Draw an exact two-group scatter plot with labelled axes.

    Args:
        scene: Destination scene.
        data: Candidate-level data.
        x: Plot left coordinate.
        y: Plot top coordinate.
        w: Plot width.
        h: Plot height.
        x_column: Horizontal data column.
        y_column: Vertical data column.
        x_label: Horizontal axis label.
        y_label: Vertical axis label.
        log_x: Whether to use base-ten horizontal coordinates.
    """
    xs = data[x_column].to_numpy(dtype=float)
    ys = data[y_column].to_numpy(dtype=float)
    if log_x:
        xs = np.log10(xs)
        low_x, high_x = math.floor(xs.min()), math.ceil(xs.max())
        low_y, high_y = 0, 1.05
        xticks = np.arange(low_x, high_x + 1)
        yticks = [0, 0.25, 0.5, 0.75, 1]
    else:
        low_x, high_x = math.floor(xs.min() - 0.5), 1.7
        low_y, high_y = 0, math.ceil(ys.max() / 5) * 5
        xticks = np.linspace(low_x, 1, num=5)
        yticks = np.linspace(0, high_y, num=5)
    for tick in xticks:
        px = x + (tick - low_x) * w / (high_x - low_x)
        scene.line(x=px, y=y, x2=px, y2=y + h, colour=GRID, width=1)
        label = f"{10 ** tick:,.0f}" if log_x else f"{tick:.1f}"
        scene.text(
            x=px - 47,
            y=y + h + 10,
            w=94,
            h=32,
            text=label,
            size=19,
            align="center",
        )
    for tick in yticks:
        py = y + h - (tick - low_y) * h / (high_y - low_y)
        scene.line(x=x, y=py, x2=x + w, y2=py, colour=GRID, width=1)
        label = f"{tick:.0%}" if log_x else f"{tick:g}"
        scene.text(
            x=x - 83, y=py - 12, w=73, h=30, text=label, size=19, align="right"
        )
    if not log_x:
        tx = x + (1 - low_x) * w / (high_x - low_x)
        ty = y + h - (1 - low_y) * h / (high_y - low_y)
        scene.line(x=tx, y=y, x2=tx, y2=y + h, colour=ORANGE, width=1.5)
        scene.line(x=x, y=ty, x2=x + w, y2=ty, colour=ORANGE, width=1.5)
    for member in (False, True):
        for index in np.flatnonzero(
            data["review_member"].to_numpy() == member
        ):
            px = x + (xs[index] - low_x) * w / (high_x - low_x)
            py = y + h - (ys[index] - low_y) * h / (high_y - low_y)
            scene.add(
                kind="ellipse",
                x=px - 3.4,
                y=py - 3.4,
                w=6.8,
                h=6.8,
                fill=BLUE if member else GREY,
                stroke="none",
                stroke_width=0,
                name=f"candidate_{data.iloc[index]['transcript_id_with_version']}",
            )
    scene.line(x=x, y=y + h, x2=x + w, y2=y + h, colour=DARK, width=1.4)
    scene.line(x=x, y=y, x2=x, y2=y + h, colour=DARK, width=1.4)
    scene.text(
        x=x, y=y + h + 51, w=w, h=62, text=x_label, size=20, align="center"
    )
    scene.text(x=x, y=y - 47, w=w, h=40, text=y_label, size=20, colour=MUTED)


def profiles_scene(*, data: pd.DataFrame) -> Scene:
    """Describe expression, usage, rank and tissue preference.

    Args:
        data: Checked strict candidate snapshot.

    Returns:
        New four-panel descriptive figure without additional experiments.
    """
    scene = base_scene(
        key="figure_07_expression_profiles",
        title=(
            "Figure S9. Expression and usage profiles of the 371 strict"
            " candidates"
        ),
        subtitle=(
            f"Blue marks the {int(data.review_member.sum())} public review candidates. "
            f"Grey marks the other {int((~data.review_member).sum())} strict candidates."
        ),
        notes=(
            "New descriptive visualisation of Supplementary Table S1,"
            " using public review membership. A: gene-level log2"
            " median-TPM contrast against the largest non-testis value versus"
            " log2 median isoform-usage contrast; orange lines indicate log2"
            " ratio 1, the twofold threshold. B: median testis transcript TPM"
            " (logarithmic horizontal axis) versus median isoform usage. C:"
            " within-gene testis usage rank, split by review membership; ranks"
            " 1, 2 and 3 contain 264, 105 and 2 candidates. D: 342 candidates"
            " have their largest absolute median transcript TPM in testis; 29"
            " do not. Tissue-specific usage and absolute expression are"
            " distinct properties. Ratios retain the original 1e-8"
            " pseudocount. Large usage contrasts can reflect near-zero"
            " non-testis usage. There are no hypothesis tests or additional"
            " validation claims."
        ),
    )
    panel_heading(
        scene=scene,
        letter="A",
        title="Gene expression and isoform usage",
        x=50,
        y=208,
        w=720,
    )
    panel_heading(
        scene=scene,
        letter="B",
        title="Transcript abundance and usage",
        x=850,
        y=208,
        w=700,
    )
    scatter_panel(
        scene=scene,
        data=data,
        x=140,
        y=330,
        w=570,
        h=235,
        x_column="log2_target_vs_max_non_target_gene_tpm",
        y_column="log2_target_vs_max_non_target_isoform_usage",
        x_label="Gene TPM contrast (log2 testis / max. other)",
        y_label="Isoform-usage contrast (log2 ratio)",
    )
    scatter_panel(
        scene=scene,
        data=data,
        x=940,
        y=330,
        w=570,
        h=235,
        x_column="target_median_tpm",
        y_column="target_median_isoform_usage",
        x_label="Median testis transcript TPM (log scale)",
        y_label="Median testis isoform usage",
        log_x=True,
    )
    panel_heading(
        scene=scene,
        letter="C",
        title="Within-gene testis usage rank",
        x=50,
        y=718,
        w=720,
    )
    panel_heading(
        scene=scene,
        letter="D",
        title="Tissue with highest transcript TPM",
        x=850,
        y=718,
        w=700,
    )
    for index, rank in enumerate((1, 2, 3)):
        y = 815 + index * 73
        counts = data.loc[
            data["target_usage_rank_within_gene"].eq(rank), "review_member"
        ].value_counts()
        review, other = int(counts.get(True, 0)), int(counts.get(False, 0))
        scene.text(x=60, y=y + 4, w=100, h=40, text=f"Rank {rank}", size=23)
        start = 190
        for count, colour in ((review, BLUE), (other, GREY)):
            scene.rect(
                x=start,
                y=y,
                w=430 * count / 280,
                h=43,
                fill=colour,
                name=f"rank_{rank}_{colour}_n_{count}",
            )
            if count >= 10:
                scene.text(
                    x=start + 4,
                    y=y + 7,
                    w=430 * count / 280 - 8,
                    h=31,
                    text=str(count),
                    size=20,
                    colour="#FFFFFF" if colour == BLUE else DARK,
                    align="center",
                )
            start += 430 * count / 280
        scene.text(
            x=start + 12,
            y=y + 4,
            w=85,
            h=35,
            text=str(review + other),
            size=24,
            bold=True,
        )
    for index, (label, value, colour) in enumerate(
        (("Testis", 342, GREEN), ("Another tissue", 29, ORANGE))
    ):
        y = 825 + index * 100
        scene.text(x=855, y=y, w=215, h=42, text=label, size=24)
        scene.rect(
            x=1090,
            y=y,
            w=330 * value / 371,
            h=44,
            fill=colour,
            name=f"max_TPM_{label}_n_{value}",
        )
        scene.text(
            x=1090 + 330 * value / 371 + 10,
            y=y - 2,
            w=125,
            h=75,
            text=f"{value}\n({value / 371:.1%})",
            size=23,
            bold=True,
        )
    scene.text(
        x=65,
        y=1035,
        w=1465,
        h=70,
        text=(
            "A: orange lines mark twofold contrasts; ratios retain the"
            " original 1e-8 pseudocount. Large usage contrasts can reflect"
            " near-zero non-testis usage. C and D: all 371 strict candidates."
        ),
        size=21,
        colour=MUTED,
    )
    return scene


def build_scenes(*, data: pd.DataFrame, models: list[dict]) -> list[Scene]:
    """Build and validate seven figures and four detail slides.

    Args:
        data: Checked candidate data.
        models: Original gene-model geometry.

    Returns:
        Ordered scenes for the combined editable figure deck.
    """
    scenes = [
        workflow_scene(counts=summarise_data(data=data)),
        candidate_sets_scene(counts=summarise_data(data=data)),
        priority_scene(),
        evidence_scene(data=data),
        ranking_scene(data=data),
        gene_models_scene(data=data, models=models),
        profiles_scene(data=data),
    ]
    scenes.extend(
        gene_detail_scene(data=data, model=model) for model in models
    )
    for scene in scenes:
        validate_scene(scene=scene)
    return scenes
