"""Prepare GRCh38 loci, exon structures and matched tissue RNA summaries.

Run with --research ../05_Research_code --gtf43 FILE --gtf47 FILE
--output data/atlas.json.gz. The ordinary app build uses the bundled snapshot.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import logging
import math
import re
from collections import defaultdict
from pathlib import Path
from statistics import median

LOGGER = logging.getLogger(__name__)
ROOT = Path(__file__).resolve().parent
STABLE = re.compile(r'gene_id "(ENSG\d+)')
TX = re.compile(r'transcript_id "(ENST\d+\.\d+)"')


def records(*, path: Path):
    """Yield validated, tab-delimited records, optionally gzip compressed."""
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t", strict=True):
            if None in row or None in row.values():
                raise ValueError(f"Ragged TSV in {path.name}")
            yield row


def models(*, path: Path, wanted: set[str], digest: str, extra: set[str]):
    """Extract exon and CDS intervals only for the exact GRCh38 gene IDs.

    Args:
        path: GENCODE primary assembly GTF.
        wanted: Genes of interest for the selected transcript panel.
        digest: Expected SHA-256 of the original compressed file.
        extra: Genes needing an explicitly labelled fallback position.

    Returns:
        Nested transcript models and fallback whole-gene locations. GTF
        coordinates retain the original 1-based closed convention.
    """
    with path.open("rb") as source:
        if hashlib.file_digest(source, "sha256").hexdigest() != digest:
            raise ValueError(f"Unrecognised GTF release for {path.name}")
    result = defaultdict(dict)
    fallback = {}
    ids = {gene.encode() for gene in wanted | extra}
    with gzip.open(path, "rb") as source:
        for line in source:
            if line.startswith(b"#") or b'\tgene_id "' not in line:
                continue
            cols = line.split(b"\t", 8)
            if len(cols) != 9 or (cols[8][9:24] not in ids and cols[0] != b"chrM"):
                continue
            if cols[2] not in (b"gene", b"transcript", b"exon", b"CDS"):
                continue
            attr = cols[8].decode()
            if "_PAR_Y" in attr:
                continue
            gene = STABLE.match(attr)[1]
            chrom, strand = cols[0].decode(), cols[6].decode()
            start, end = int(cols[3]), int(cols[4])
            if cols[2] == b"gene" and (gene in extra or chrom == "chrM"):
                symbol = re.search(r'gene_name "([^"]+)"', attr)[1]
                fallback[gene] = [symbol, chrom, start, end, strand]
            if gene not in wanted or cols[2] == b"gene":
                continue
            tx = TX.search(attr)[1]
            base = tx.split(".")[0]
            if cols[2] == b"transcript":
                if base in result[gene]:
                    raise ValueError(f"Non-unique transcript {tx}")
                result[gene][base] = [tx, chrom, strand, [], []]
            else:
                model = result[gene][base]
                if model[:3] != [tx, chrom, strand]:
                    raise ValueError(f"Inconsistent parent {tx}")
                model[3 if cols[2] == b"exon" else 4].append([start, end])
    for group in result.values():
        for model in group.values():
            model[3].sort()
            model[4].sort()
            if not model[3]:
                raise ValueError(f"Missing exons for {model[0]}")
    return result, fallback


def tissue_profiles(*, matrix: dict, groups: list[list[str]]) -> dict:
    """Compute gene shares within each sample before summarising by tissue.

    Args:
        matrix: Transcript to sample TPM, including non-coding transcripts.
        groups: Ordered lists of sample column names per tissue.

    Returns:
        Per transcript, alternating median fraction and median TPM by tissue.
        A sample with no measured gene expression contributes zero share.
    """
    profiles = {tx: [] for tx in matrix}
    for group in groups:
        totals = {}
        for sample in group:
            values = [entry[sample] for entry in matrix.values()]
            if not all(math.isfinite(v) and v >= 0 for v in values):
                raise ValueError(f"Invalid TPM in {sample}")
            totals[sample] = sum(values) + 1e-8
        for tx, entry in matrix.items():
            profiles[tx].extend(
                [
                    median(entry[k] / totals[k] for k in group),
                    median(entry[k] for k in group),
                ]
            )
    return profiles


def atlas(*, research: Path, gtf43: Path, gtf47: Path) -> dict:
    """Construct the atlas, checking each selected measurement against the paper.

    Args:
        research: Folder with the Comparison, Gene and Transcript directories.
        gtf43: GENCODE v43 annotation used for HPA tissue transcripts.
        gtf47: GENCODE v47 annotation used in the structural comparisons.

    Returns:
        A JSON-compatible snapshot for the offline explorer.
    """
    source = research / "Comparison" / "inputs"
    results = research / "Comparison" / "results"
    genes = {r["gene_id"]: r for r in records(path=results / "gene_screen.tsv.gz")}
    selected = {r["gene_id"]: r for r in records(path=results / "candidates.tsv")}
    lengths = {
        r["chromosome"]: int(r["length_bp"])
        for r in records(path=source / "chromosomes.tsv")
    }
    locations = {}
    for row in records(path=research / "Gene/inputs/genomic_universe.tsv.gz"):
        gene = row["gene_id"].split(".")[0]
        chr_ = row["Chromosome"]
        start, end = int(row["Start"]) + 1, int(row["End"])
        if gene in locations or not 1 <= start <= end <= lengths[chr_]:
            raise ValueError(f"Invalid or duplicate feature {gene}")
        locations[gene] = [row["gene_name"], chr_, start, end, row["Strand"], 49]
    if (len(locations), len(genes), len(selected), len(lengths)) != (
        76558,
        8171,
        371,
        24,
    ):
        raise ValueError("Unexpected study denominators")
    missing = (genes.keys() | selected.keys()) - locations.keys()
    hashes = {r["file"]: r["sha256"] for r in records(path=source / "sources.tsv")}
    v43, _ = models(
        path=gtf43,
        wanted=set(selected),
        extra=set(),
        digest=hashes["gencode.v43.gtf.gz"],
    )
    v47, fallback = models(
        path=gtf47,
        wanted=set(selected),
        extra=missing,
        digest=hashes["gencode.v47.gtf.gz"],
    )
    lengths["chrM"] = 16569
    for gene, record in fallback.items():
        if record[1] in lengths:
            locations[gene] = [*record, 47]
    if missing - locations.keys() or len(locations) != 76659:
        raise ValueError("Missing genome positions")
    LOGGER.info(
        "Additional v47 locations %d. Unplaced %s",
        len(locations) - 76558,
        sorted(missing - locations.keys()),
    )
    features = []
    for gene, model in sorted(locations.items(), key=lambda item: item[1][1:4]):
        r = genes.get(gene, {})
        features.append(
            [gene, *model, r.get("symbol", ""), int(r.get("core") == "True")]
        )
    if sum(row[-1] for row in features) != 770:
        raise ValueError("Incomplete gene core")
    samples = defaultdict(list)
    for r in records(path=source / "samples.tsv"):
        samples[r["tissue"]].append(f"TPM.{r['tissue']}.{r['sample']}")
    matrix = defaultdict(dict)
    for r in records(path=source / "hpa_tpm.tsv.gz"):
        gene, tx = r.pop("ensgid"), r.pop("enstid")
        if tx in matrix[gene] or len(r) != 186:
            raise ValueError(f"Invalid HPA record {tx}")
        matrix[gene][tx] = {k: float(v) for k, v in r.items()}
    references = {
        (r["gene_id"], r["tissue"]): r
        for r in records(path=results / "hpa_profiles.tsv.gz")
    }
    comparator_path = (
        research / "Transcript/supplementary/Table_S4_CDS_and_exon_comparisons.tsv"
    )
    comp = {
        r["gene_id"]: r["final_reference_transcript_id"]
        for r in records(path=comparator_path)
        if r["distinct_comparator"] == "True"
    }
    checked = 0
    panels = {}
    for gene, r in selected.items():
        candidate = r["transcript"].split(".")[0]
        model = v47[gene][candidate]
        if model[0] != r["transcript"] or model[1:3] != [r["chromosome"], r["strand"]]:
            raise ValueError(f"Different study model for {gene}")
        structural = [model]
        if gene in comp:
            other = v47[gene][comp[gene].split(".")[0]]
            if other[0] != comp[gene] or other[0] == model[0]:
                raise ValueError(f"Invalid v47 comparison for {gene}")
            structural.append(other)
        usage = tissue_profiles(matrix=matrix[gene], groups=list(samples.values()))
        if (candidate in usage) != (r["hpa_matched"] == "True"):
            raise ValueError(f"Unexpected match for {gene}")
        if candidate in usage:
            for i, tissue in enumerate(samples):
                ref = references[gene, tissue]
                for j, field in enumerate(("median_share", "median_transcript_tpm")):
                    if not math.isclose(
                        usage[candidate][2 * i + j],
                        float(ref[field]),
                        rel_tol=1e-11,
                        abs_tol=1e-12,
                    ):
                        raise ValueError(f"Different {field} for {gene} in {tissue}")
                checked += 1
        grouped = []
        for base, profile in usage.items():
            entry = v43[gene].get(base)
            if not entry:
                raise ValueError(f"No matching v43 annotation for {gene} {base}")
            grouped.append([*entry, [float(f"{x:.8g}") for x in profile]])
        panels[gene] = [structural, grouped]
    if checked != 14680 or len(comp) != 197 or len(samples) != 40:
        raise ValueError(
            f"Unexpected profiles ({checked}) or comparators ({len(comp)})"
        )
    LOGGER.info(
        "Verified %d tissue summaries. %d HPA models. %d v47 pairs.",
        checked,
        sum(len(m[1]) for m in panels.values()),
        len(comp),
    )
    return {
        "lengths": lengths,
        "features": features,
        "panels": panels,
        "tissues": [[k, len(v)] for k, v in samples.items()],
    }


def save(*, output: Path, bundle: dict) -> None:
    """Atomically store the compact data without non-finite numbers."""
    if not output.name.endswith(".json.gz"):
        raise ValueError("Choose a .json.gz output")
    raw = json.dumps(bundle, allow_nan=False, separators=(",", ":")).encode()
    output.parent.mkdir(parents=True, exist_ok=True)
    temp = output.with_suffix(".tmp")
    temp.write_bytes(gzip.compress(raw, compresslevel=9, mtime=0))
    temp.replace(output)
    LOGGER.info("SHA-256 %s", hashlib.sha256(output.read_bytes()).hexdigest())


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("research", "gtf43", "gtf47", "output"):
        parser.add_argument("--" + key, required=True, type=Path)
    args = vars(parser.parse_args())
    save(output=args.pop("output"), bundle=atlas(**args))
