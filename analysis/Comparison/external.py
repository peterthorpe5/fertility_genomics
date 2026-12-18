"""Measure within-gene RNA usage in the Human Protein Atlas tissue series."""

from __future__ import annotations

from collections import defaultdict
from pathlib import Path
from statistics import median

from records import EPS, key_by, number, require, stable, table


def preferred(*, tpm: float, usage: float, other: float, rank: float) -> bool:
    """Apply the pre-existing transcript criteria to one fixed representative.

    Args:
        tpm: Median abundance of the transcript in testis.
        usage: Median within-gene share in testis.
        other: Largest median within-gene share among the other tissues.
        rank: Descending competition rank of median usage within the gene.

    Returns:
        Whether all four requirements hold with the original ratio offset.
    """
    return (
        tpm >= 1
        and usage >= 0.25
        and usage > other
        and (usage + EPS) / (other + EPS) >= 2
        and 1 <= rank <= 3
    )


def read_atlas(*, inputs: Path) -> tuple:
    """Build tissue and gene indexes without filtering on expression or coding status."""
    tissues = defaultdict(list)
    samples = table(path=inputs / "samples.tsv")
    key_by(rows=samples, key="sample")
    for row in samples:
        group = row["tissue"]
        tissues[group].append(f"TPM.{group}.{row['sample']}")
    require(
        valid=len(samples) == 186 and len(tissues) == 40 and len(tissues["testis"]) == 10,
        message="HPA tissue/sample manifest mismatch",
    )
    rows = table(path=inputs / "hpa_tpm.tsv.gz")
    headers = {s for group in tissues.values() for s in group}
    require(valid=headers == set(rows[0]) - {"ensgid", "enstid"}, message="HPA column mismatch")
    genes = defaultdict(dict)
    for tx, row in key_by(rows=rows, key="enstid").items():
        genes[row["ensgid"]][tx] = {s: number(value=row[s]) for s in headers}
    models = {}
    for version in (43, 47):
        rows = table(path=inputs / f"models{version}.tsv")
        models[version] = key_by(
            rows=[dict(r, base=stable(identifier=r["transcript"])) for r in rows], key="base"
        )
    return tissues, genes, models


def measure(*, tx: str, matrix: dict, tissues: dict) -> tuple[dict, list]:
    """Calculate per-sample shares first, then compare tissue medians.

    Args:
        tx: Fixed unversioned candidate ID.
        matrix: TPM for every available transcript of the same gene, by sample.
        tissues: Mapping of tissue labels to HPA sample keys.

    Returns:
        Candidate statistics and the complete per-tissue profile. A zero total
        contributes zero share, as in the discovery analysis.
    """
    stats = dict(
        hpa_testis_tpm=None,
        hpa_testis_share=None,
        hpa_other_max_share=None,
        hpa_top_other=None,
        hpa_rank=None,
        hpa_testis_detected_ge1=None,
        hpa_testis_has_max_share=None,
        hpa_twofold=None,
        hpa_pass=None,
        hpa_pass_without_singletons=None,
    )
    if tx not in matrix:
        return stats, []
    profiles = []
    ranks = {}
    for tissue, samples in tissues.items():
        totals = {s: sum(data[s] for data in matrix.values()) for s in samples}
        shares = {
            k: median(values[s] / (totals[s] + EPS) for s in samples)
            for k, values in matrix.items()
        }
        if tissue == "testis":
            ranks = shares
        profile = dict(
            tissue=tissue,
            n_samples=len(samples),
            median_transcript_tpm=median(matrix[tx][s] for s in samples),
            median_gene_sum_tpm=median(totals.values()),
            median_share=shares[tx],
            samples_ge1=sum(matrix[tx][s] >= 1 for s in samples),
            zero_gene_samples=sum(x == 0 for x in totals.values()),
        )
        profiles.append(profile)
    testis = next(row for row in profiles if row["tissue"] == "testis")
    others = [row for row in profiles if row["tissue"] != "testis"]
    strongest = max(row["median_share"] for row in others)
    repeated = max(row["median_share"] for row in others if row["n_samples"] > 1)
    usage = testis["median_share"]
    tpm = testis["median_transcript_tpm"]
    rank = 1 + sum(x > usage for x in ranks.values())
    stats.update(
        hpa_testis_tpm=tpm,
        hpa_testis_share=usage,
        hpa_other_max_share=strongest,
        hpa_top_other="|".join(r["tissue"] for r in others if r["median_share"] == strongest),
        hpa_rank=rank,
        hpa_testis_detected_ge1=testis["samples_ge1"],
        hpa_testis_has_max_share=usage > strongest,
        hpa_twofold=(usage + EPS) / (strongest + EPS) >= 2,
        hpa_pass=preferred(tpm=tpm, usage=usage, other=strongest, rank=rank),
        hpa_pass_without_singletons=preferred(tpm=tpm, usage=usage, other=repeated, rank=rank),
    )
    return stats, profiles


def external(*, row: dict, atlas: tuple) -> tuple[dict, list]:
    """Check parentage and exon boundaries before interpreting an HPA match."""
    tissues, genes, models = atlas
    full = row["transcript_id_with_version"]
    tx = stable(identifier=full)
    parent = row["gene_id"]
    earlier = models[43].get(tx)
    current = models[47][tx]
    require(
        valid=current["transcript"] == full and current["gene_id"] == parent,
        message=f"GENCODE v47 mismatch for {tx}",
    )
    same = bool(earlier) and all(
        earlier[k] == current[k] for k in ["gene_id", "chromosome", "strand", "exons"]
    )
    matrix = genes.get(parent, {})
    stats, profiles = measure(tx=tx, matrix=matrix, tissues=tissues)
    return dict(
        chromosome=current["chromosome"],
        strand=current["strand"],
        gene43=earlier["gene_id"] if earlier else None,
        transcript43=earlier["transcript"] if earlier else None,
        identical_exons=same,
        hpa_n_transcripts=len(matrix),
        hpa_matched=tx in matrix,
        **stats,
    ), profiles
