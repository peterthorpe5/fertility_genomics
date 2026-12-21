"""Build the offline transcript explorer from the corrected public study tables."""

from __future__ import annotations

import argparse
import base64
import csv
import hashlib
import json
import logging
import math
import os
import re
import tempfile
from pathlib import Path
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
LOG = logging.getLogger("transcript_explorer")
TX = "transcript_id_with_version"
COUNTS = {1: 371, 4: 198, 6: 198, 7: 1857, 8: 16, 13: 20}
NAMES = {
    "id": "gene_id", "tx": TX, "protein_id": "gencode_protein_id",
    "label": "gencode_transcript_name", "chr": "gencode_seqname",
    "strand": "gencode_strand", "uniprot": "uniprot_acc",
}
MEASURES = {
    "tpm": "target_median_tpm", "other": "max_non_target_median_tpm",
    "use": "target_median_isoform_usage", "otherUse": "max_non_target_isoform_usage",
    "contrast": "log2_target_vs_max_non_target_isoform_usage",
    "geneTpm": "target_gene_median_tpm", "geneOther": "max_non_target_gene_median_tpm",
    "geneContrast": "log2_target_vs_max_non_target_gene_tpm",
    "detect": "target_fraction_samples_tpm_ge_threshold",
    "usageRank": "target_usage_rank_within_gene", "tpmRank": "target_tpm_rank_within_gene",
    "length": "gencode_cds_length_bp", "exons": "gencode_exon_count",
    "start": "gencode_transcript_start", "end": "gencode_transcript_end",
    "base": "priority_score", "evidence": "gene_evidence_score",
    "original": "integrated_review_score", "strictRank": "strict_rank",
}
FLAGS = {
    "basic": "is_basic", "mane": "is_mane_select", "rna": "in_sperm_rna",
    "protein": "in_public_proteome", "surface": "is_cell_surface_candidate",
    "secreted": "is_secreted", "membrane": "is_membrane",
    "small": "ot_any_small_molecule_tractable", "antibody": "ot_any_antibody_tractable",
    "degradation": "ot_any_protac_tractable", "ot": "ot_annotation_recorded",
    "hpo": "hpo_association", "literature": "selected_literature",
    "clinvar": "clinvar_pathogenic", "fertility": "fertility_evidence",
    "sperm": "public_sperm_support", "assessed": "localisation_assessed",
    "review": "review_member", "joint": "public_protein_and_ot",
}


def rows(*, path: Path, count: int) -> list[dict[str, str]]:
    """Read a public TSV with a fixed record count and a unique header.

    Args:
        path: Tab-separated file to read.
        count: Expected number of data records.

    Returns:
        Dictionaries with the source header as keys.
    """
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = reader.fieldnames or []
        records = list(reader)
    if not fields or len(set(fields)) != len(fields) or len(records) != count:
        raise ValueError(f"Invalid header or row count in {path.name}")
    if any(None in row or None in row.values() for row in records):
        raise ValueError(f"Malformed row in {path.name}")
    return records


def number(*, raw: str, signed: bool = False) -> float | int:
    """Parse a finite measurement.

    Args:
        raw: Value from the source record.
        signed: Whether negative numbers are allowed.

    Returns:
        Parsed number, with exact integers retained.
    """
    n = float(raw)
    if not math.isfinite(n) or (not signed and n < 0):
        raise ValueError(f"Unexpected measurement {raw!r}")
    return int(n) if n.is_integer() else n


def flag(*, raw: str) -> bool:
    """Parse a Boolean without treating missing evidence as negative.

    Args:
        raw: Literal 0, 1, True or False.

    Returns:
        Boolean equivalent.
    """
    if raw not in {"True", "False", "1", "0"}:
        raise ValueError(f"Invalid flag {raw!r}")
    return raw in {"True", "1"}


def tissue_values(*, raw: str) -> list[list]:
    """Split the leading tissue summaries at the final colon in each item.

    Args:
        raw: Semicolon-delimited tissue labels and measurements.

    Returns:
        Pairs in the same order as Table S1.
    """
    entries = []
    for token in raw.split(";"):
        label, _, value = token.rpartition(":")
        if not label:
            raise ValueError("Tissue label missing")
        entries.append([label, number(raw=value)])
    if len(entries) != 5 or len({label for label, _ in entries}) != 5:
        raise ValueError("Expected five distinct tissue summaries")
    return entries


def candidate(*, source: dict, extra: dict) -> dict:
    """Extract the fields used for display, review selection and ranking.

    Args:
        source: One Table S1 record.
        extra: Matched public companion annotation.

    Returns:
        Typed transcript record with its original scores.
    """
    item = {k: source[v] for k, v in NAMES.items()}
    measurements = {k: number(raw=source[v], signed=k == "geneContrast")
                    for k, v in MEASURES.items()}
    item.update(measurements)
    item.update({k: flag(raw=source[v]) for k, v in FLAGS.items()})
    item["symbol"] = source["gene_symbol"] or item["id"]
    item["spermTpm"] = number(raw=source["sperm_tpm"]) if source["sperm_tpm"] else None
    item["reviewRank"] = int(source["review_rank"]) if source["review_rank"] else None
    item["tissues"] = tissue_values(raw=source["top_tissues_by_median_tpm"])
    item["usage"] = tissue_values(raw=source["top_tissues_by_median_isoform_usage"])
    item["name"] = extra["name"]
    item["tm"] = flag(raw=extra["tm"]) if extra["tm"] else None
    if extra["id"] != item["id"] or extra["transcript"] != item["tx"]:
        raise ValueError("Inconsistent public gene annotation")
    if not (
        source["gencode_transcript_type"] == "protein_coding" and item["length"] > 0
        and flag(raw=source["target_is_max_usage_tissue"]) and item["tpmRank"] >= 1
        and item["tpm"] >= 1 and 0.25 <= item["use"] <= 1 and item["usageRank"] in {1, 2, 3}
        and 0.2 <= item["detect"] <= 1 and item["contrast"] >= 1
        and item["geneContrast"] <= 1 and item["otherUse"] <= 1
    ):
        raise ValueError(f"Strict criteria failed for {item['tx']}")
    if item["rna"] != ((item["spermTpm"] or 0) > 0.1):
        raise ValueError("Sperm RNA detection disagrees with the recorded threshold")
    if item["fertility"] != any(item[k] for k in ("hpo", "clinvar", "literature")):
        raise ValueError("Reproductive evidence flags disagree")
    modality = any(item[k] for k in ("small", "antibody", "degradation"))
    if item["joint"] != (item["protein"] and modality) or (modality and not item["ot"]):
        raise ValueError("Inconsistent Open Targets evidence")
    if item["sperm"] != (item["rna"] or item["protein"]):
        raise ValueError("Sperm detection flags disagree")
    qualifies = any(item[k] for k in ("small", "antibody", "degradation",
                                      "surface", "secreted", "membrane"))
    if item["review"] != (item["sperm"] and qualifies):
        raise ValueError("Review membership disagrees with public evidence")
    if item["assessed"] != (item["tm"] is not None):
        raise ValueError("Inconsistent localisation coverage")
    item["peptides"] = [] if item["review"] else None
    item["comparison"] = None
    return item


def comparison(*, source: dict) -> dict:
    """Read measured overlaps without substituting zero for a missing comparison.

    Args:
        source: One Table S4 record.

    Returns:
        Coding and exon measurements in base pairs.
    """
    distinct = flag(raw=source["distinct_comparator"])
    comparator = source["final_reference_transcript_id"]
    if distinct != (comparator != source[TX]):
        raise ValueError("Comparator identity conflicts with the distinct flag")
    info = {"tx": comparator, "reason": source["final_reference_reason"],
            "kind": source["cds_change_class"], "distinct": distinct}
    for key in ("candidate_cds", "reference_cds", "shared_cds", "candidate_specific_cds",
                "reference_specific_cds", "candidate_exon", "reference_exon",
                "candidate_specific_exon", "reference_specific_exon"):
        value = source[key + "_bp"]
        info[key] = int(value) if value else None
    if distinct:
        for side in ("candidate", "reference"):
            if info["shared_cds"] + info[side + "_specific_cds"] != info[side + "_cds"]:
                raise ValueError("Inconsistent coding interval lengths")
    elif info["shared_cds"] is not None or info["kind"] != "no_distinct_comparator":
        raise ValueError("Invalid self-comparison")
    return info


def link_peptides(*, records: dict, tables: dict) -> None:
    """Validate peptide identities and reconcile matches with Tables S6 and S8.

    Args:
        records: Strict candidates keyed by versioned transcript ID, updated in place.
        tables: Public supplementary records keyed by table number.
    """
    seen, distinguishing = set(), set()
    for row in tables[7]:
        item = records[row[TX]]
        seq = row["clean_peptide_sequence"]
        key = (row[TX], seq)
        found = row["same_gene_transcripts_containing_peptide"].split(";")
        unique = flag(raw=row["peptide_unique_within_gene"])
        n = int(row["n_same_gene_proteins_containing_peptide"])
        if (key in seen or not re.fullmatch("[A-Z]{7,}", seq) or not item["review"]
                or row["candidate_protein_id"] != item["protein_id"] or row[TX] not in found
                or n != len(set(found)) or (n == 1) != unique):
            raise ValueError(f"Invalid peptide match for {row[TX]}")
        seen.add(key)
        if unique:
            distinguishing.add(key)
        item["peptides"].append([seq, n, int(row["n_evidence_rows"]), found])
    if distinguishing != {(r[TX], r["clean_peptide_sequence"]) for r in tables[8]}:
        raise ValueError("Distinguishing peptides differ from Table S8")
    for row in tables[6]:
        item = records[row[TX]]
        matches = item["peptides"]
        matches.sort(key=lambda p: (p[1], p[0]))
        item["unique"] = sum(p[1] == 1 for p in matches)
        if (len(matches) != int(row["n_observed_peptides_mapping_candidate"])
                or item["unique"] != int(row["n_gene_unique_observed_peptides"])):
            raise ValueError(f"Peptide count mismatch for {row[TX]}")


def catalogue(*, folder: Path = DATA) -> dict:
    """Check the frozen study extracts and join using versioned transcript IDs.

    Args:
        folder: Directory of public inputs.

    Returns:
        Candidate records and the four illustrated gene models.
    """
    manifest = rows(path=folder / "checksums.tsv", count=8)
    expected = {"gene_annotations.tsv", "gene_model_geometry.json"}
    expected.update(p.name for p in folder.glob("Table_S*.tsv"))
    if len(expected) != 8 or {e["file"] for e in manifest} != expected:
        raise ValueError("Source checksum manifest has incomplete coverage")
    for entry in manifest:
        name = entry["file"]
        if Path(name).name != name:
            raise ValueError("Expected a single filename")
        if hashlib.sha256((folder / name).read_bytes()).hexdigest() != entry["sha256"]:
            raise ValueError(f"Source checksum mismatch in {name}")
    tables = {}
    for i, n in COUNTS.items():
        (path,) = folder.glob(f"Table_S{i}_*.tsv")
        tables[i] = rows(path=path, count=n)
    extras = {x["transcript"]: x for x in rows(path=folder / "gene_annotations.tsv", count=371)}
    records = {r[TX]: candidate(source=r, extra=extras[r[TX]]) for r in tables[1]}
    review = {tx for tx, r in records.items() if r["review"]}
    if (len({r["id"] for r in records.values()}) != 371 or len(review) != 198
            or sum(r["sperm"] for r in records.values()) != 207):
        raise ValueError("Expected 371 distinct genes and 198 review candidates")
    for i in (4, 6):
        if {r[TX] for r in tables[i]} != review:
            raise ValueError(f"Table S{i} has incorrect membership")
    for row in tables[4]:
        records[row[TX]]["comparison"] = comparison(source=row)
    link_peptides(records=records, tables=tables)
    top = [r[TX] for r in tables[13]]
    for tx, item in records.items():
        item["fig5"] = top.index(tx) + 1 if tx in top else None
        item.setdefault("unique", None)
    models = json.loads((folder / "gene_model_geometry.json").read_text(encoding="utf-8"))
    if len(models) != 4 or {m["gene"] for m in models} != {"PPP1CC", "PRDX4", "NDRG3", "NXT2"}:
        raise ValueError("Incorrect set of illustrated models")
    for model in models:
        item, = [r for r in records.values() if r["symbol"] == model["gene"]]
        if (item["tx"].split(".")[0] != model["candidate_id"]
                or item["comparison"]["tx"].split(".")[0] != model["reference_id"]):
            raise ValueError("Model and measured comparison refer to different transcripts")
    LOG.info("Verified %d transcripts, %d review records and %d peptide matches",
             len(records), len(review), len(tables[7]))
    return {"items": list(records.values()), "models": {m["gene"]: m for m in models}}


def encode(*, data: object) -> str:
    """Encode data safely inside a non-executable script element.

    Args:
        data: JSON-compatible input.

    Returns:
        Compact escaped text.
    """
    raw = json.dumps(data, ensure_ascii=False, allow_nan=False, separators=(",", ":"))
    return raw.replace("<", r"\u003c").replace("&", r"\u0026")


def build(*, output: Path) -> None:
    """Produce a single offline HTML and install it atomically.

    Args:
        output: Destination with an HTML extension.
    """
    if output.suffix.lower() != ".html":
        raise ValueError("Expected an HTML destination")
    app = catalogue()
    assets = ROOT / "assets"
    src = ROOT / "src"
    text = (src / "index.html").read_text(encoding="utf-8")
    style = (src / "style.css").read_text(encoding="utf-8")
    style += "\n" + (src / "weight-help.css").read_text(encoding="utf-8")
    style += "\n" + (ROOT.parent / "ranking.css").read_text(encoding="utf-8")
    for token, suffix in (("REG", "400Regular"), ("BOLD", "700Bold")):
        font = (assets / f"DMSans_{suffix}.ttf").read_bytes()
        style = style.replace(f"@@{token}@@", base64.b64encode(font).decode("ascii"))
    with ZipFile(file=assets / "template.xlsx") as book:
        parts = {name: book.read(name).decode("utf-8")
                 for name in book.namelist() if not name.endswith("/")}
    scripts = ("model.js", "report.js", "workbook.js", "plots.js", "help.js",
               "weight-help.js", "views.js", "../../ranking.js", "app.js")
    bundle = "\n".join((src / name).read_text(encoding="utf-8") for name in scripts)
    for tag, value in (("STYLE", style), ("SCRIPT", bundle), ("LICENCE", (assets / "OFL.txt")
                       .read_text(encoding="utf-8")), ("TEMPLATE", encode(data=parts)),
                       ("STUDY", encode(data=app))):
        marker = f"@@{tag}@@"
        if text.count(marker) != 1:
            raise ValueError(f"Unexpected placeholder for {tag}")
        text = text.replace(marker, value)
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=output.parent, delete=False) as stream:
        staged = Path(stream.name)
        try:
            stream.write(text.encode("utf-8"))
            stream.close()
            staged.chmod(0o644)
            os.replace(staged, output)
        finally:
            staged.unlink(missing_ok=True)
    LOG.info("Wrote %s (%d bytes)", output, output.stat().st_size)


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "Transcript_Isoforms.html")
    build(output=parser.parse_args().output)
