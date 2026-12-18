"""Map the public candidates to descriptive GRCh38 genome panels."""

from __future__ import annotations

import logging
import math
from copy import deepcopy
from pathlib import Path

import numpy as np
import pandas as pd

from figure_layouts import BLUE, DARK, GREEN, MUTED, PURPLE, panel_heading
from figure_scene import Scene, validate_scene

ORANGE = "#D55E00"
CHROMOSOMES = [f"chr{number}" for number in range(1, 23)] + ["chrX", "chrY"]
LOGGER = logging.getLogger(__name__)


def genome_inputs(
    *, data: pd.DataFrame, length_path: Path
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Prepare coordinates and public review flags for each strict candidate.

    Args:
        data: Checked manuscript candidate snapshot.
        length_path: UCSC GRCh38 primary chromosome lengths TSV.

    Returns:
        Candidate genome locations and ordered chromosome lengths.

    Raises:
        ValueError: If coordinates, keys, lengths or memberships disagree.
    """
    lengths = pd.read_csv(filepath_or_buffer=length_path, sep="\t")
    if (
        lengths["chromosome"].duplicated().any()
        or lengths["chromosome"].tolist() != CHROMOSOMES
    ):
        raise ValueError(
            "Expected exactly the 24 ordered GRCh38 primary chromosomes."
        )
    if (
        not np.isfinite(lengths["length_bp"]).all()
        or not lengths["length_bp"].gt(0).all()
    ):
        raise ValueError("Chromosome lengths must be finite and positive.")
    locations = data.copy()
    if (
        locations["gene_id"].duplicated().any()
        or locations["transcript_id_with_version"].duplicated().any()
    ):
        raise ValueError("Map each gene and candidate transcript once.")
    if not locations["gencode_seqname"].isin(values=CHROMOSOMES).all():
        raise ValueError("A candidate is outside the 24 primary chromosomes.")
    coordinates = locations[
        ["gencode_transcript_start", "gencode_transcript_end"]
    ]
    if not np.isfinite(coordinates.to_numpy(dtype=float)).all():
        raise ValueError("Candidate coordinates must be finite.")
    maximum = locations["gencode_seqname"].map(
        arg=lengths.set_index(keys="chromosome")["length_bp"]
    )
    if not (
        locations["gencode_transcript_start"].ge(1)
        & locations["gencode_transcript_end"].ge(
            locations["gencode_transcript_start"]
        )
        & locations["gencode_transcript_end"].le(maximum)
    ).all():
        raise ValueError("Candidate coordinates exceed chromosome boundaries.")
    locations["midpoint_bp"] = coordinates.mean(axis=1)
    locations["distinguishing_match"] = locations[
        "n_gene_unique_observed_peptides"
    ].gt(0)
    top_ids = set(
        locations.loc[
            locations["biological_review_class"].eq("cds_changing_candidate")
        ]
        .sort_values(
            by=["strict_rank"],
        )
        .head(n=20)["transcript_id_with_version"]
    )
    locations["top20_CDS"] = locations["transcript_id_with_version"].isin(
        values=top_ids
    )
    if len(top_ids) != min(20, int(locations.biological_review_class.eq("cds_changing_candidate").sum())):
        raise ValueError("Incomplete top-ranked candidate list.")
    if (
        (locations["top20_CDS"] | locations["distinguishing_match"])
        & ~locations["review_member"]
    ).any():
        raise ValueError(
            "Highlighted candidates must belong to the review set."
        )
    locations["linear_group"] = np.select(
        condlist=[
            locations["distinguishing_match"],
            locations["top20_CDS"],
            locations["review_member"],
        ],
        choicelist=["distinguishing_match", "top20_CDS", "other_review"],
        default="other_strict",
    )
    LOGGER.info(
        "Mapped %s candidates to %s primary chromosomes",
        len(locations),
        len(lengths),
    )
    return locations, lengths


def chromosome_sectors(
    *, lengths: pd.DataFrame, gap_degrees: float = 1.5
) -> dict[str, tuple[float, float]]:
    """Allocate chromosome arcs in proportion to their physical lengths.

    Args:
        lengths: Positive primary chromosome lengths in plotting order.
        gap_degrees: Equal angular separation between chromosome sectors.

    Returns:
        Start and end angles in clockwise screen-coordinate degrees.

    Raises:
        ValueError: If the gap leaves no usable circular arc.
    """
    usable = 360 - gap_degrees * len(lengths)
    if not 0 <= gap_degrees or usable <= 0:
        raise ValueError(
            "The chromosome gaps must leave a positive circular arc."
        )
    sectors, angle = {}, -90.0
    total = float(lengths["length_bp"].sum())
    for row in lengths.itertuples(index=False):
        extent = usable * float(row.length_bp) / total
        sectors[row.chromosome] = (angle, angle + extent)
        angle += extent + gap_degrees
    return sectors


def annular_sector(
    *,
    scene: Scene,
    cx: float,
    cy: float,
    inner: float,
    outer: float,
    start: float,
    end: float,
    colour: str,
    name: str,
) -> None:
    """Draw a smooth editable annular sector as a native vector polygon.

    Args:
        scene: Destination figure.
        cx: Circle centre x coordinate.
        cy: Circle centre y coordinate.
        inner: Inner radius.
        outer: Outer radius.
        start: Start angle in degrees.
        end: End angle in degrees.
        colour: Fill colour.
        name: Shape identifier.

    Raises:
        ValueError: If radii or angular extent are invalid.
    """
    if not 0 <= inner < outer or not start < end or end - start > 360:
        raise ValueError(
            "Annular sectors need valid radii and angular extent."
        )
    angles = np.linspace(
        start=start, stop=end, num=max(3, math.ceil((end - start) / 2.0) + 1)
    )
    points = [
        [
            cx + outer * math.cos(math.radians(angle)),
            cy + outer * math.sin(math.radians(angle)),
        ]
        for angle in angles
    ]
    points += [
        [
            cx + inner * math.cos(math.radians(angle)),
            cy + inner * math.sin(math.radians(angle)),
        ]
        for angle in reversed(angles)
    ]
    scene.polygon(points=points, fill=colour, name=name)


def genome_scene(*, locations: pd.DataFrame, lengths: pd.DataFrame) -> Scene:
    """Build the circular and linear genome-location panels for Figure 8.

    Args:
        locations: Validated candidate coordinates and memberships.
        lengths: Primary chromosome lengths.

    Returns:
        Fully editable descriptive genome figure.
    """
    groups = locations.linear_group.value_counts()
    review_count = int(locations.review_member.sum())
    scene = Scene(
        key="figure_08_genome_locations",
        width=1600,
        height=1280,
        title="Figure S10. Genomic distribution of candidate isoforms",
        notes=(
            "Source: manuscript Supplementary Tables S1/S3; GENCODE v47 "
            "candidate transcript boundaries. Positions are arithmetic "
            "midpoints of the selected transcript start/end, not gene TSS. "
            "Chromosome lengths: https://hgdownload.soe.ucsc.edu/"
            "goldenPath/hg38/bigZips/hg38.chrom.sizes "
            "(accessed 8 November 2026). Rings mark strict candidates, the public review set, "
            "the top-ranked candidates with distinct coding intervals and candidates with a "
            "distinguishing peptide. In the linear tracks a distinguishing match takes priority "
            "over a top-ranking marker if they overlap."
        ),
    )
    scene.text(x=48, y=32, w=1504, h=58, text=scene.title, size=35, bold=False)
    scene.text(
        x=50,
        y=105,
        w=1498,
        h=78,
        size=25,
        colour=MUTED,
        text=(
            "GRCh38 locations of the strict candidates, with the review "
            "set, top-ranked CDS candidates and distinguishing peptide "
            "matches highlighted."
        ),
    )
    panel_heading(
        scene=scene,
        letter="A",
        title="Circular genome view",
        x=55,
        y=198,
        w=740,
    )
    panel_heading(
        scene=scene,
        letter="B",
        title="Chromosome locations",
        x=825,
        y=198,
        w=730,
    )
    sectors = chromosome_sectors(lengths=lengths)
    size_map = lengths.set_index(keys="chromosome")["length_bp"].to_dict()
    cx, cy = 425.0, 610.0
    rings = [
        (270, BLUE, "strict", pd.Series(data=True, index=locations.index)),
        (235, GREEN, "review", locations["review_member"]),
        (200, PURPLE, "top20", locations["top20_CDS"]),
        (165, ORANGE, "distinguishing", locations["distinguishing_match"]),
    ]
    for index, chromosome in enumerate(CHROMOSOMES):
        start, end = sectors[chromosome]
        annular_sector(
            scene=scene,
            cx=cx,
            cy=cy,
            inner=300,
            outer=314,
            start=start,
            end=end,
            colour="#AABCCF" if index % 2 == 0 else "#C7D5E3",
            name=f"chromosome_{chromosome}",
        )
        angle = math.radians((start + end) / 2)
        scene.text(
            x=cx + 343 * math.cos(angle) - 32,
            y=cy + 343 * math.sin(angle) - 17,
            w=64,
            h=38,
            text=chromosome.replace("chr", ""),
            size=24,
            bold=True,
            align="center",
        )
        for radius, colour, label, _ in rings:
            annular_sector(
                scene=scene,
                cx=cx,
                cy=cy,
                inner=radius - 8,
                outer=radius + 8,
                start=start,
                end=end,
                colour="#ECF1F6",
                name=f"{label}_{chromosome}_guide",
            )
    for radius, colour, label, mask in rings:
        for row in locations.loc[mask].itertuples(index=False):
            start, end = sectors[row.gencode_seqname]
            angle = math.radians(
                start
                + (end - start)
                * row.midpoint_bp
                / size_map[row.gencode_seqname]
            )
            scene.line(
                x=cx + (radius - 8) * math.cos(angle),
                y=cy + (radius - 8) * math.sin(angle),
                x2=cx + (radius + 8) * math.cos(angle),
                y2=cy + (radius + 8) * math.sin(angle),
                colour=colour,
                width=2.2 if label == "strict" else 3.2,
                name=f"ring_{label}_{row.transcript_id_with_version}",
            )
    scene.text(
        x=285,
        y=515,
        w=280,
        h=32,
        text="Rings, outer to inner",
        size=21,
        align="center",
        colour=MUTED,
    )
    for index, (text, colour) in enumerate(
        (
            ("371 strict", BLUE),
            (f"{review_count} review", GREEN),
            ("20 top-ranked CDS", PURPLE),
            ("8 distinguishing", ORANGE),
        )
    ):
        scene.text(
            x=285,
            y=555 + index * 35,
            w=280,
            h=35,
            text=text,
            size=24,
            bold=True,
            colour=colour,
            align="center",
        )
    scene.text(
        x=55,
        y=985,
        w=730,
        h=50,
        text="Candidates with distinguishing matches",
        size=24,
        bold=True,
    )
    highlighted = locations.loc[locations["distinguishing_match"]].copy()
    highlighted["chromosome_order"] = highlighted["gencode_seqname"].map(
        arg={name: i for i, name in enumerate(CHROMOSOMES)}
    )
    highlighted = highlighted.sort_values(
        by=["chromosome_order", "midpoint_bp"]
    )
    for index, row in enumerate(highlighted.itertuples(index=False)):
        x, y = 55 + (index // 4) * 385, 1040 + (index % 4) * 35
        scene.text(
            x=x,
            y=y,
            w=190,
            h=34,
            text=row.gene_symbol,
            size=24,
            italic=True,
            colour=ORANGE,
        )
        scene.text(
            x=x + 205,
            y=y + 2,
            w=125,
            h=32,
            text=row.gencode_seqname,
            size=21,
            colour=MUTED,
        )
    x0, plot_width, top, step = 920.0, 580.0, 298.0, 30.0
    maximum = 250_000_000
    for tick in range(0, maximum + 1, 50_000_000):
        px = x0 + plot_width * tick / maximum
        scene.line(
            x=px,
            y=top - 20,
            x2=px,
            y2=top + step * 23 + 20,
            colour="#E1E7EF",
            width=1,
        )
        scene.text(
            x=px - 32,
            y=1030,
            w=64,
            h=35,
            text=str(tick // 1_000_000),
            size=22,
            align="center",
        )
    counts = locations["gencode_seqname"].value_counts()
    scene.text(
        x=1530,
        y=top - 48,
        w=60,
        h=32,
        text="n",
        size=21,
        colour=MUTED,
        align="center",
    )
    colours = {
        "other_strict": BLUE,
        "other_review": GREEN,
        "top20_CDS": PURPLE,
        "distinguishing_match": ORANGE,
    }
    for index, chromosome in enumerate(CHROMOSOMES):
        y = top + index * step
        scene.text(
            x=825,
            y=y - 13,
            w=80,
            h=33,
            text=chromosome,
            size=22,
            align="right",
        )
        scene.line(
            x=x0,
            y=y,
            x2=x0 + plot_width * size_map[chromosome] / maximum,
            y2=y,
            colour="#DCE4EE",
            width=8,
            name=f"linear_{chromosome}_length",
        )
        for group in (
            "other_strict",
            "other_review",
            "top20_CDS",
            "distinguishing_match",
        ):
            subset = locations.loc[
                locations["gencode_seqname"].eq(chromosome)
                & locations["linear_group"].eq(group)
            ]
            for row in subset.itertuples(index=False):
                px = x0 + plot_width * row.midpoint_bp / maximum
                scene.line(
                    x=px,
                    y=y - 8,
                    x2=px,
                    y2=y + 8,
                    colour=colours[group],
                    width=2.6 if group.startswith("other") else 4,
                    name=f"linear_{row.transcript_id_with_version}",
                )
        scene.text(
            x=1530,
            y=y - 13,
            w=60,
            h=33,
            text=str(int(counts.get(chromosome, 0))),
            size=21,
            align="center",
            colour=MUTED,
        )
    scene.line(
        x=x0, y=1015, x2=x0 + plot_width, y2=1015, colour=DARK, width=1.2
    )
    scene.text(
        x=835,
        y=1082,
        w=720,
        h=42,
        text="GRCh38 chromosome position (Mb)",
        size=24,
        align="center",
    )
    labels = [
        (f"Other strict: {groups.get('other_strict', 0)}", BLUE),
        (f"Other review: {groups.get('other_review', 0)}", GREEN),
        ("Top-ranked CDS: 20", PURPLE),
        ("Distinguishing: 8", ORANGE),
    ]
    for index, (label, colour) in enumerate(labels):
        x, y = 850 + (index % 2) * 345, 1150 + (index // 2) * 45
        scene.rect(x=x, y=y + 4, w=24, h=20, fill=colour)
        scene.text(x=x + 36, y=y - 1, w=296, h=38, text=label, size=23)
    scene.text(
        x=55,
        y=1240,
        w=1490,
        h=32,
        size=20,
        colour=MUTED,
        text=(
            "Marks show selected transcript midpoints. Circular rings show "
            "overlapping sets; linear colours show exclusive groups."
        ),
    )
    validate_scene(scene=scene)
    return scene


def fit_scene(*, scene: Scene, width: int = 1600, height: int = 1120) -> Scene:
    """Fit a figure into the shared deck canvas without stretching it.

    Args:
        scene: Figure scene, potentially taller than the common slide canvas.
        width: Target width in pixels.
        height: Target height in pixels.

    Returns:
        Independent scene with uniformly scaled editable objects.
    """
    if min(width, height) <= 0:
        raise ValueError("Target dimensions must be positive.")
    scale = min(width / scene.width, height / scene.height)
    dx, dy = (width - scene.width * scale) / 2, (
        height - scene.height * scale
    ) / 2
    result = Scene(
        key=scene.key,
        title=scene.title,
        notes=scene.notes,
        width=width,
        height=height,
    )
    for original in scene.elements:
        item = deepcopy(original)
        item["x"], item["y"] = dx + item["x"] * scale, dy + item["y"] * scale
        for field in ("w", "h", "size", "stroke_width"):
            if field in item:
                item[field] *= scale
        if item["kind"] == "line":
            item["x2"], item["y2"] = (
                dx + item["x2"] * scale,
                dy + item["y2"] * scale,
            )
        if item["kind"] == "polygon":
            item["points"] = [
                [dx + point[0] * scale, dy + point[1] * scale]
                for point in item["points"]
            ]
        result.elements.append(item)
    validate_scene(scene=result)
    return result


def write_genome_sources(
    *, locations: pd.DataFrame, lengths: pd.DataFrame, output_directory: Path
) -> None:
    """Write all plotted loci and chromosome counts as transparent TSV inputs.

    Args:
        locations: Validated candidate coordinates and group memberships.
        lengths: Primary chromosome lengths.
        output_directory: Figure-source-data directory.
    """
    output_directory.mkdir(parents=True, exist_ok=True)
    columns = [
        "gene_id",
        "gene_symbol",
        "transcript_id_with_version",
        "gencode_seqname",
        "gencode_strand",
        "gencode_transcript_start",
        "gencode_transcript_end",
        "midpoint_bp",
        "review_member",
        "top20_CDS",
        "distinguishing_match",
        "linear_group",
    ]
    locations[columns].to_csv(
        path_or_buf=output_directory / "figure8_genome_locations.tsv",
        sep="\t",
        index=False,
    )
    counts = lengths.copy()
    for label, mask in (
        ("strict", pd.Series(data=True, index=locations.index)),
        ("review", locations["review_member"]),
        ("top20_CDS", locations["top20_CDS"]),
        ("distinguishing_match", locations["distinguishing_match"]),
    ):
        counts[label + "_n"] = (
            counts["chromosome"]
            .map(arg=locations.loc[mask, "gencode_seqname"].value_counts())
            .fillna(value=0)
            .astype(int)
        )
    counts.to_csv(
        path_or_buf=output_directory / "figure8_chromosome_counts.tsv",
        sep="\t",
        index=False,
    )
