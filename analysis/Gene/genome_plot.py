"""Restore the circular and linear genome view from frozen public-only results."""

from __future__ import annotations

import logging
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.colors import to_hex
import numpy as np
import pandas as pd

from make_figures import BLUE, INK, element, path_element
from public_analysis import SET_NAMES

LOGGER = logging.getLogger(__name__)
CHROMOSOMES = tuple([str(value) for value in range(1, 23)] + ["X", "Y"])
RINGS = ("strict_candidates", "testis_enriched_rna", "tractable_candidates")
PURPLE = "#85276D"
ENRICHED = "#D16A51"
DEPLETED = "#3A83AE"
NEUTRAL = "#EDF0F4"


def recover_chromosome_lengths(*, universe: pd.DataFrame) -> dict[str, int]:
    """Recover exact reference lengths from the stored telomere-distance features.

    The source feature is min(TSS, chromosome_length - TSS - 1). Genes closer
    to the right chromosome end therefore identify its reference length exactly.

    Args:
        universe: Frozen genomic universe including TSS and chromosome-end distance.

    Returns:
        Length in bases for each standard chromosome, in karyotype order.

    Raises:
        ValueError: If a chromosome is missing or its inferred lengths disagree.
    """
    required = {"Chromosome", "tss_0based", "dist_to_chr_end_bp", "End"}
    if not required.issubset(universe.columns):
        raise ValueError("The genomic universe lacks chromosome-length evidence")
    labels = universe.Chromosome.astype(str).str.removeprefix("chr")
    lengths = {}
    for chromosome in CHROMOSOMES:
        frame = universe.loc[labels.eq(chromosome)]
        evidence = frame.loc[frame.dist_to_chr_end_bp.lt(frame.tss_0based)]
        inferred = (evidence.tss_0based + 1 + evidence.dist_to_chr_end_bp).unique()
        if (len(inferred) != 1 or not np.isfinite(inferred[0]) or inferred[0] <= 0
                or inferred[0] != int(inferred[0]) or frame.End.gt(inferred[0]).any()):
            raise ValueError(f"Inconsistent chromosome-length evidence: {chromosome}")
        lengths[chromosome] = int(inferred[0])
    return lengths


def prepare_genome_data(*, universe: pd.DataFrame, sets: dict,
                        output_dir: Path | None = None, bin_bp: int = 5_000_000) -> dict:
    """Prepare exact positions and descriptive context bins for the genome view.

    Args:
        universe: Frozen unique GENCODE gene features, with approved gene keys.
        sets: Canonical public-only gene lists.
        output_dir: Optional directory for the plotted TSV data.
        bin_bp: Positive genomic bin width in bases.

    Returns:
        Chromosome lengths, context bins, mapped candidates and mapping counts.

    Raises:
        ValueError: If bins, unique mapping or required features are invalid.
    """
    if not isinstance(bin_bp, int) or isinstance(bin_bp, bool) or bin_bp <= 0:
        raise ValueError("Genomic bin width must be a positive integer")
    required = {"gene_key", "gene_id", "Chromosome", "tss_0based", "gc_tss_pm_50000_pct"}
    if not required.issubset(universe.columns) or universe.gene_id.duplicated().any():
        raise ValueError("A complete unique genomic universe is required")
    lengths = recover_chromosome_lengths(universe=universe)
    frame = universe.copy()
    frame["chromosome"] = frame.Chromosome.astype(str).str.removeprefix("chr")
    frame["gene_key"] = frame.gene_key.astype(str).str.upper()
    rows = []
    for chromosome, length in lengths.items():
        chromosome_genes = frame.loc[frame.chromosome.eq(chromosome)]
        for start in range(0, length, bin_bp):
            end = min(start + bin_bp, length)
            genes = chromosome_genes.loc[chromosome_genes.tss_0based.ge(start)
                                          & chromosome_genes.tss_0based.lt(end)]
            rows.append(dict(chromosome=chromosome, start_0based=start,
                             end_exclusive=end, gene_count=len(genes),
                             genes_per_mb=len(genes) * 1e6 / (end-start),
                             median_gene_centred_gc_pct=genes.gc_tss_pm_50000_pct.median()))
    bins = pd.DataFrame(data=rows)
    mapped_counts = {}
    for key in RINGS:
        genes = frame.loc[frame.gene_key.isin(sets[key])]
        if genes.gene_key.duplicated().any():
            raise ValueError(f"Ambiguous plotted candidate mapping: {key}")
        mapped_counts[key] = len(genes)
    positions = frame.loc[frame.gene_key.isin(sets["tractable_candidates"]),
                          ["gene_key", "gene_id", "chromosome", "tss_0based"]].copy()
    positions = positions.sort_values(by=["chromosome", "tss_0based", "gene_key"])
    if output_dir is not None:
        output_dir.mkdir(parents=True, exist_ok=True)
        pd.DataFrame(data={"chromosome": list(lengths), "length_bp": list(lengths.values())}).to_csv(
            path_or_buf=output_dir / "Figure_5_chromosome_lengths.tsv", sep="\t", index=False)
        bins.to_csv(path_or_buf=output_dir / "Figure_5_context_bins.tsv", sep="\t", index=False)
        positions.to_csv(path_or_buf=output_dir / "Figure_5_tractable_positions.tsv",
                         sep="\t", index=False)
    LOGGER.info("Genome view: %s context bins; mapped candidates %s", len(bins), mapped_counts)
    return dict(lengths=lengths, bins=bins, positions=positions, mapped_counts=mapped_counts,
                bin_bp=bin_bp)


def ring_sector(*, start: float, end: float, inner: float, outer: float,
                fill: str, centre: tuple[float, float] = (255, 250)) -> dict:
    """Construct an editable annular sector, with angles measured clockwise.

    Args:
        start: Start angle in radians, with zero at twelve o'clock.
        end: Larger end angle in radians.
        inner: Positive inner radius in scene pixels.
        outer: Larger outer radius in scene pixels.
        fill: Sector fill colour.
        centre: Circle centre in scene pixels.

    Returns:
        Closed vector path approximating the arc at no more than one-degree steps.

    Raises:
        ValueError: If radii or angles are invalid.
    """
    if not np.isfinite([start, end, inner, outer]).all() or end <= start or not 0 < inner < outer:
        raise ValueError("A sector requires ordered finite angles and positive ordered radii")
    angles = np.linspace(start=start, stop=end, num=max(3, int(np.ceil((end-start)*180/np.pi))+1))
    points = [(centre[0]+radius*np.sin(angle), centre[1]-radius*np.cos(angle))
              for radius, ordered in [(outer, angles), (inner, angles[::-1])]
              for angle in ordered]
    return path_element(points=points, fill=fill, closed=True)


def chromosome_effect(*, record: pd.Series) -> tuple[str, str]:
    """Map a globally corrected chromosome test to its colour and direction.

    Args:
        record: A test with odds_ratio and bh_q_all_168 fields.

    Returns:
        Colour and significance direction, using grey for non-significant tests.

    Raises:
        ValueError: If probabilities or odds ratios are invalid.
    """
    q_value, odds_ratio = float(record.bh_q_all_168), float(record.odds_ratio)
    if not np.isfinite(q_value) or not 0 <= q_value <= 1 or np.isnan(odds_ratio) or odds_ratio < 0:
        raise ValueError("Chromosome effects require valid odds ratios and adjusted probabilities")
    if q_value >= .05:
        return NEUTRAL, "not significant"
    effect = float(np.clip(a=np.log2(odds_ratio) if odds_ratio > 0 else -3, a_min=-3, a_max=3))
    return to_hex(c=plt.get_cmap(name="RdBu_r")((effect+3)/6)), (
        "enriched" if odds_ratio > 1 else "depleted")


def genome_scene(*, data: dict, chromosomes: pd.DataFrame) -> dict:
    """Draw the restored circular context plot above all 24 chromosome tracks.

    Args:
        data: Validated context bins, chromosome lengths and candidate positions.
        chromosomes: Frozen chromosome tests with global BH correction.

    Returns:
        Figure 5 as fully editable paths, text and native plot marks.

    Raises:
        ValueError: If any plotted chromosome test is missing or repeated.
    """
    items = [element(kind="text", x=8, y=5, width=35, height=35,
                     text="a", size=25, bold=True)]
    centre = (255, 250)
    gap = np.deg2rad(1.2)
    span = 2*np.pi/24
    density_max = float(np.ceil(data["bins"].genes_per_mb.max()/10)*10)
    for index, chromosome in enumerate(CHROMOSOMES):
        start, end = index*span+gap/2, (index+1)*span-gap/2
        items.append(ring_sector(start=start, end=end, inner=205, outer=217,
                                 fill="#B7C8D8" if index % 2 == 0 else "#CAD6E1"))
        middle = (start+end)/2
        items.append(element(kind="text", x=centre[0]+232*np.sin(middle)-14,
                             y=centre[1]-232*np.cos(middle)-10, width=28, height=23,
                             text=chromosome, size=16, bold=True, align="centre"))
        length = data["lengths"][chromosome]
        bins = data["bins"].loc[data["bins"].chromosome.eq(chromosome)]
        gc_points = []
        for row in bins.itertuples(index=False):
            left = start+(end-start)*row.start_0based/length
            right = start+(end-start)*row.end_exclusive/length
            colour = to_hex(c=plt.get_cmap(name="Blues")(.12+.73*row.genes_per_mb/density_max))
            items.append(ring_sector(start=left, end=right, inner=184, outer=200, fill=colour))
            if np.isfinite(row.median_gene_centred_gc_pct):
                angle = (left+right)/2
                radius = 184+16*row.median_gene_centred_gc_pct/100
                gc_points.append((centre[0]+radius*np.sin(angle),
                                  centre[1]-radius*np.cos(angle)))
        if len(gc_points) >= 2:
            items.append(path_element(points=gc_points, stroke="#143C5B", stroke_width=.8))
        for ring, key in enumerate(RINGS):
            records = chromosomes.loc[chromosomes.set_id.eq(key)
                                       & chromosomes.chromosome.astype(str).eq(chromosome)]
            if len(records) != 1:
                raise ValueError(f"One chromosome test required for {key}, chromosome {chromosome}")
            colour, direction = chromosome_effect(record=records.iloc[0])
            mark = ring_sector(start=start, end=end, inner=166-17*ring,
                               outer=178-17*ring, fill=colour)
            mark.update(role="chromosome_effect", set_id=key, chromosome=chromosome,
                        direction=direction)
            items.append(mark)
    legend = [("Context tracks", 42, 22, True),
              (f'Gene density ({data["bin_bp"]/1e6:g} Mb bins)', 86, 19, False),
              (f"0–{density_max:.0f} genes/Mb", 114, 17, False),
              ("GC profile (gene-centred)", 151, 19, False),
              ("GC 0–100%; TSS ±50 kb windows", 179, 17, False),
              ("Candidate rings, outer to inner", 225, 21, True)]
    for label, y, size, bold in legend:
        items.append(element(kind="text", x=565, y=y, width=430, height=30,
                             text=label, size=size, bold=bold))
    items.append(element(kind="rectangle", x=532, y=86, width=18, height=18, fill="#438DC0"))
    items.append(element(kind="line", x=531, y=161, width=22, stroke="#143C5B"))
    for index, key in enumerate(RINGS):
        items.append(element(kind="text", x=535, y=266+29*index, width=460, height=28,
                             text=f'{index+1}. {SET_NAMES[key]} ({data["mapped_counts"][key]:,} mapped)',
                             size=18))
    items.append(element(kind="text", x=535, y=365, width=450, height=30,
                         text="Chromosome effects: BH q < 0.05", size=20, bold=True))
    for index in range(80):
        colour = to_hex(c=plt.get_cmap(name="RdBu_r")(index/79))
        items.append(element(kind="rectangle", x=535+index*5.4, y=401,
                             width=5.5, height=15, fill=colour))
    items.append(element(kind="text", x=535, y=424, width=435, height=27,
                         text="−3       log2 odds ratio       +3", size=17, align="centre"))
    items.append(element(kind="rectangle", x=535, y=461, width=16, height=16, fill=NEUTRAL))
    items.append(element(kind="text", x=565, y=458, width=420, height=28,
                         text="Grey: not significant", size=18))

    items.append(element(kind="text", x=8, y=505, width=975, height=34,
                         text=f'b  Tractable candidates: {len(data["positions"]):,} mapped genes',
                         size=23, bold=True))
    x_origin, pixels_per_bp = 77, 880/250_000_000
    for tick in range(0, 251, 50):
        x = x_origin+tick*1e6*pixels_per_bp
        items.append(element(kind="line", x=x, y=549, height=489, stroke="#E5EAF0"))
        items.append(element(kind="text", x=x-24, y=1046, width=48, height=24,
                             text=str(tick), size=17, align="centre"))
    for index, chromosome in enumerate(CHROMOSOMES):
        y = 558+index*20
        records = chromosomes.loc[chromosomes.set_id.eq("tractable_candidates")
                                   & chromosomes.chromosome.astype(str).eq(chromosome)]
        if len(records) != 1:
            raise ValueError(f"One tractable chromosome test required: {chromosome}")
        _, direction = chromosome_effect(record=records.iloc[0])
        colour = {"enriched": ENRICHED, "depleted": DEPLETED}.get(direction, "#D3DEE8")
        items.append(element(kind="text", x=5, y=y-8, width=57, height=22,
                             text="chr"+chromosome, size=16, align="right"))
        track = element(kind="rectangle", x=x_origin, y=y-3.5,
                        width=data["lengths"][chromosome]*pixels_per_bp, height=7, fill=colour)
        track.update(role="chromosome_track", chromosome=chromosome, direction=direction)
        items.append(track)
        genes = data["positions"].loc[data["positions"].chromosome.eq(chromosome)]
        for row in genes.itertuples(index=False):
            tick_mark = element(kind="line", x=x_origin+row.tss_0based*pixels_per_bp,
                                y=y-5.5, height=11, stroke=PURPLE)
            tick_mark.update(role="candidate_tss", gene_key=row.gene_key,
                             chromosome=chromosome, tss_0based=int(row.tss_0based))
            items.append(tick_mark)
    for label, colour, x in [("Gene TSS", PURPLE, 638), ("Enriched", ENRICHED, 765),
                              ("Depleted", DEPLETED, 884)]:
        items.append(element(kind="rectangle", x=x, y=918, width=14, height=10, fill=colour))
        items.append(element(kind="text", x=x+19, y=913, width=95, height=25,
                             text=label, size=16))
    items.append(element(kind="text", x=365, y=1075, width=450, height=27,
                         text="GRCh38 chromosome position (Mb)", size=18, align="centre"))
    return dict(number=5, width=1000, height=1110, elements=items,
                panel_break=500, panel_b_start=505,
                metadata={"bin_bp": data["bin_bp"], "chromosome_sector_scale": "equal angles",
                          "within_chromosome_scale": "linear base position",
                          "chromosome_bh_family": 168, "public_proteome": "PXD037531"})
