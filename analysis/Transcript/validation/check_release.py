"""Cross-check the public selection and downstream results independently of the build code."""

from __future__ import annotations

import argparse
import csv
import gzip
import logging
import math
from collections import Counter, defaultdict
from pathlib import Path

LOG = logging.getLogger(__name__)
TX = "transcript_id_with_version"
TARGETS = (
    "ot_any_small_molecule_tractable",
    "ot_any_antibody_tractable",
    "ot_any_protac_tractable",
)
LOCALISATION = ("is_cell_surface_candidate", "is_secreted", "is_membrane")


def read_rows(*, path: Path) -> list[dict]:
    """Read a plain or gzipped TSV.

    Args:
        path: Table to read.

    Returns:
        Rows with literal values.
    """
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, mode="rt", encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def master_rows(*, inputs: Path, workbook: Path | None) -> list[dict]:
    """Read the companion workbook directly when supplied.

    Args:
        inputs: Directory with the public molecular table.
        workbook: Optional original companion public gene workbook.

    Returns:
        One record per observed public gene.
    """
    if workbook is None:
        return read_rows(path=inputs / "public_sperm_genes.tsv.gz")
    from openpyxl import load_workbook

    book = load_workbook(filename=workbook, read_only=True, data_only=True)
    try:
        values = iter(book["Public_genes_master"].values)
        fields = next(values)
        return [dict(zip(fields, row, strict=True)) for row in values]
    finally:
        book.close()


def yes(*, value: object) -> bool:
    """Parse a literal evidence flag from either the TSV or the companion workbook.

    Args:
        value: Original flag value or a missing lookup.

    Returns:
        True for an explicit positive call.
    """
    label = "" if value is None else str(value).strip().lower()
    if label not in {"", "true", "false", "1", "0", "1.0", "0.0"}:
        raise ValueError(f"Unexpected evidence flag: {value!r}")
    return label in {"true", "1", "1.0"}


def expression_score(*, row: dict) -> float:
    """Recalculate the upstream score using scalar arithmetic.

    Args:
        row: One strict transcript measurement record.

    Returns:
        Transcript-only score rounded to the upstream precision.
    """
    rank = int(float(row["target_usage_rank_within_gene"]))
    mane = yes(value=row["is_mane_select"])
    basic = yes(value=row["is_basic"])
    fixed = 65 + 8 * (rank == 1) + 4 * (not mane) + 2 * basic + mane
    ratio = min(max(float(row["log2_target_vs_max_non_target_isoform_usage"]), 0), 8)
    tpm = min(max(math.log2(1 + float(row["target_median_tpm"])), 0), 8)
    usage = float(row["target_median_isoform_usage"])
    detection = float(row["target_fraction_samples_tpm_ge_threshold"])
    tpm_rank = min(max(int(float(row["target_tpm_rank_within_gene"])), 1), 99)
    return round(fixed + 1.5 * ratio + 12 * usage + 1.25 * tpm
                 + 7 * detection + 5 * (4 - rank) / 3 + 2 / tpm_rank, 4)


def independently_rank(*, inputs: Path, master: list[dict]) -> list[tuple]:
    """Apply molecular eligibility, annotation and ranking rules using public records.

    Args:
        inputs: Directory of public inputs.
        master: Rows from the published companion table or its workbook.

    Returns:
        Sorted records containing each gene, transcript, scores and evidence calls.
    """
    by_symbol = {row["gene_key"]: row for row in master}
    if len(by_symbol) != len(master):
        raise ValueError("Repeated gene in public master.")
    protein_calls = sum(yes(value=row["in_public_proteome"]) for row in master)
    rna_calls = sum(yes(value=row["in_sperm_rna"]) for row in master)
    if (len(master), rna_calls, protein_calls) != (8171, 4306, 5893):
        raise ValueError("Molecular background does not agree with the companion analysis.")
    by_id = defaultdict(set)
    for row in master:
        for field in ("gene_id", "gene_id_base", "ensembl_gene_id"):
            key = str(row.get(field) or "").split(".")[0]
            if key:
                by_id[key].add(row["gene_key"])
    ot = {r["gene_id"]: r for r in read_rows(path=inputs / "open_targets_strict_genes.tsv")}
    clinvar = {r["gene_id"]: r for r in read_rows(path=inputs / "strict_clinvar_flags.tsv")}
    reference = {r["gene_key"]: r for r in read_rows(path=inputs / "reproductive_reference.tsv")}
    entries = []
    for tx in read_rows(path=inputs / "strict_transcripts.tsv"):
        gid = tx["gene_id"]
        symbol = tx["gene_symbol"].upper()
        mapped = by_id[gid]
        if len(mapped) > 1 or (symbol in by_symbol and mapped and symbol not in mapped):
            raise ValueError(f"Ambiguous lookup for {gid}.")
        key = symbol if symbol in by_symbol or not mapped else next(iter(mapped))
        obs = by_symbol.get(key, {})
        public_rna = float(obs.get("sperm_tpm_mean") or 0) > 0.1
        if public_rna != yes(value=obs.get("in_sperm_rna")):
            raise ValueError(f"RNA call disagrees with the TPM for {gid}.")
        protein_field = "public_prot_present_any" if "public_prot_present_any" in obs else "in_public_proteome"
        public_protein = yes(value=obs.get(protein_field))
        targets = [yes(value=(obs or ot.get(gid, {})).get(col)) for col in TARGETS]
        local = [yes(value=obs.get(col)) for col in LOCALISATION]
        ref = reference.get(key, {})
        clinical = ([obs.get("clinvar_best_pathogenic_present"), obs.get("clinvar_hc_pathogenic_present")]
                    if obs else [clinvar[gid]["clinvar_pathogenic"], clinvar[gid]["clinvar_high_review_pathogenic"]])
        fertility = any(yes(value=x) for x in [ref.get("hpo"), ref.get("literature"), *clinical])
        evidence = (3 * public_rna + 4 * public_protein + 3 * fertility
                    + sum(w * flag for w, flag in zip((4, 3, 3), targets, strict=True))
                    + sum(w * flag for w, flag in zip((3, 2, 2), local, strict=True))
                    + 5 * (public_protein and any(targets)))
        eligible = (public_rna or public_protein) and any(targets + local)
        expr = expression_score(row=tx)
        entries.append((gid, tx[TX], expr, evidence, round(expr + evidence, 4),
                        public_rna, public_protein, eligible))
    return sorted(entries, key=lambda item: (-item[4], -item[2], item[0], item[1]))


def validate(*, root: Path, workbook: Path | None = None) -> dict[str, int]:
    """Compare every ranking, candidate, interval class and peptide count with source data.

    Args:
        root: Extracted release directory.
        workbook: Optional publication companion workbook for a separate molecular source.

    Returns:
        Named counts after all comparisons pass.

    Raises:
        ValueError: If files disagree.
    """
    inp = root / "inputs"
    supp = root / "supplementary"
    source = master_rows(inputs=inp, workbook=workbook)
    entries = independently_rank(inputs=inp, master=source)
    strict = read_rows(path=next(supp.glob("Table_S1_*")))
    actual = [(r["gene_id"], r[TX], float(r["priority_score"]), int(r["gene_evidence_score"]),
               float(r["integrated_review_score"]), yes(value=r["in_sperm_rna"]),
               yes(value=r["in_public_proteome"]), yes(value=r["review_member"])) for r in strict]
    if actual != entries or [int(r["strict_rank"]) for r in strict] != list(range(1, len(entries) + 1)):
        raise ValueError("Strict rankings, scores or assay evidence disagree.")
    review = [r[1] for r in entries if r[-1]]
    published = read_rows(path=next(supp.glob("Table_S2_*")))
    if review != [r[TX] for r in published] or any(int(r["review_rank"]) != i
                                                   for i, r in enumerate(published, start=1)):
        raise ValueError("Public review membership or ranks disagree.")
    measurements = read_rows(path=inp / "gencode_interval_measurements.tsv")
    classes = {}
    for row in measurements:
        tx = row[TX]
        separate = tx.split(".")[0] != row["final_reference_transcript_id"].split(".")[0]
        delta = sum(int(row[k])
                    for k in ("candidate_specific_cds_bp", "reference_specific_cds_bp"))
        exon = sum(int(row[k])
                   for k in ("candidate_specific_exon_bp", "reference_specific_exon_bp"))
        if not separate:
            group = "no_distinct_comparator"
        elif delta:
            group = "cds_changing_candidate"
        elif exon:
            group = "utr_or_non_coding_exon_change_only"
        else:
            group = "same_annotated_intervals"
        classes[tx] = group
    structural = read_rows(path=next(supp.glob("Table_S4_*")))
    if set(classes) != set(review) or classes != {r[TX]: r["biological_review_class"] for r in structural}:
        raise ValueError("Structural comparisons disagree.")
    examples = [r for r in structural if classes[r[TX]] == "no_distinct_comparator"]
    if [(r["gene_symbol"], r[TX], r["final_reference_transcript_id"]) for r in examples] != [
            ("ERICH6B", "ENST00000298738.3", "ENST00000298738.3")]:
        raise ValueError("The ERICH6B comparator record has changed.")
    matches = defaultdict(set)
    unique = defaultdict(set)
    records = read_rows(path=inp / "pxd037531_peptide_matches.tsv.gz")
    for row in records:
        tx = row[TX]
        others = set(row["same_gene_transcripts_containing_peptide"].split(";"))
        if tx not in others or tx not in review:
            raise ValueError("Peptide is outside its annotated translation set.")
        matches[tx].add(row["clean_peptide_sequence"])
        if others == {tx}:
            unique[tx].add(row["clean_peptide_sequence"])
    peptides = read_rows(path=next(supp.glob("Table_S6_*")))
    if set(review) != {r[TX] for r in peptides} or any(
            (len(matches[r[TX]]), len(unique[r[TX]])) !=
            (int(r["n_observed_peptides_mapping_candidate"]),
             int(r["n_gene_unique_observed_peptides"]))
            for r in peptides):
        raise ValueError("Candidate peptide counts disagree with the deposited match records.")
    rank_ids = [tx for tx in review if classes[tx] == "cds_changing_candidate"][:20]
    if rank_ids != [r[TX] for r in read_rows(path=next(supp.glob("Table_S13_*")))]:
        raise ValueError("Top 20 order differs from the independently ranked candidates.")
    counts = Counter(classes.values())
    return {
        "public_gene_background": len(source),
        "strict_transcripts_and_scores": len(entries),
        "with_public_molecular_evidence": sum(r[5] or r[6] for r in entries),
        "review_candidates_and_ranks": len(review),
        "distinct_same_gene_comparators": len(classes) - len(examples),
        "different_coding_intervals": counts["cds_changing_candidate"],
        "same_coding_intervals_different_exons": counts["utr_or_non_coding_exon_change_only"],
        "self_comparisons_excluded": len(examples),
        "peptide_match_records": len(records),
        "candidates_with_matching_peptides": sum(bool(p) for p in matches.values()),
        "within_gene_distinguishing_records": sum(map(len, unique.values())),
        "candidates_with_distinguishing_peptides": sum(bool(p) for p in unique.values()),
        "plotted_ranked_candidates": len(rank_ids),
    }


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", required=True, type=Path)
    parser.add_argument("--companion-workbook", type=Path)
    parser.add_argument("--report", type=Path)
    args = parser.parse_args()
    results = validate(root=args.root, workbook=args.companion_workbook)
    if args.report:
        args.report.parent.mkdir(parents=True, exist_ok=True)
        with args.report.open(mode="w", encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writer.writerow(["check", "confirmed_count"])
            writer.writerows(results.items())
    LOG.info("Validated all %d checks.", len(results))
