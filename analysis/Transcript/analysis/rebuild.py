"""Build manuscript tables from the public selection, GENCODE measurements and sperm peptides."""

from __future__ import annotations

import argparse
import json
import logging
from pathlib import Path

import numpy as np
import pandas as pd

from public_selection import LOCAL, OT, TX, flags, read_tsv, select_candidates

LOGGER = logging.getLogger(__name__)
DIFFERENT = "cds_changing_candidate"
UTR = "utr_or_non_coding_exon_change_only"
SELF = "no_distinct_comparator"
EQUAL = "same_annotated_intervals"
TABLE_FILES = {
    1: "strict_candidates", 2: "public_review_set", 3: "review_with_structure_and_peptides",
    4: "CDS_and_exon_comparisons", 5: "different_CDS_intervals", 6: "peptide_summary",
    7: "matched_peptide_sequences", 8: "distinguishing_peptides_within_gene",
    9: "public_eligibility_audit", 10: "four_preselected_gene_symbols",
    11: "top50_strict_candidates", 12: "screen_and_review_counts", 13: "top20_different_CDS",
}


def write_tsv(*, data: pd.DataFrame, path: Path) -> None:
    """Write a table with named columns and explicit missing values.

    Args:
        data: Table to write.
        path: Destination TSV file.
    """
    path.parent.mkdir(parents=True, exist_ok=True)
    data.to_csv(path_or_buf=path, sep="\t", index=False, na_rep="", lineterminator="\n")


def structures(*, review: pd.DataFrame, measurements: pd.DataFrame) -> pd.DataFrame:
    """Classify coding and exon differences only for distinct, same-gene comparators.

    Args:
        review: Public review candidates in ranked order.
        measurements: Frozen GENCODE genomic interval measurements.

    Returns:
        One structural record per eligible transcript, including any self selections.
    """
    if set(review[TX]) != set(measurements[TX]):
        raise ValueError("GENCODE interval coverage differs from public review membership.")
    columns = ["gene_symbol", "gene_id", TX, "review_rank"]
    result = review[columns].merge(measurements, on=["gene_id", TX], validate="one_to_one")
    if len(result) != len(review) or result.final_reference_transcript_id.eq("").any():
        raise ValueError("An interval record is missing its gene or comparator.")
    result["distinct_comparator"] = (result[TX].str.split(".").str[0]
                                     != result.final_reference_transcript_id.str.split(".").str[0])
    fields = ["candidate_cds_bp", "reference_cds_bp", "shared_cds_bp", "candidate_specific_cds_bp",
              "reference_specific_cds_bp", "candidate_exon_bp", "reference_exon_bp",
              "candidate_specific_exon_bp", "reference_specific_exon_bp"]
    for col in fields:
        result[col] = pd.to_numeric(result[col], errors="raise").astype("Int64")
    cand = result.candidate_specific_cds_bp
    comp = result.reference_specific_cds_bp
    if ((result[fields] < 0).any().any() or
            (cand + result.shared_cds_bp != result.candidate_cds_bp).any() or
            (comp + result.shared_cds_bp != result.reference_cds_bp).any()):
        raise ValueError("Inconsistent GENCODE interval lengths.")
    distinct = result.distinct_comparator
    changed = (cand.gt(0) | comp.gt(0)).astype(bool)
    exon_diff = (result.candidate_specific_exon_bp.gt(0) |
                 result.reference_specific_exon_bp.gt(0)).astype(bool)
    if ((~distinct) & (changed | exon_diff)).any():
        raise ValueError("A self-comparison must use the same intervals.")
    result["cds_change_class"] = np.select(
        [~distinct, (cand.gt(0) & comp.gt(0)).astype(bool), cand.gt(0).astype(bool),
         comp.gt(0).astype(bool)],
        [SELF, "cds_partial_overlap_change", "candidate_cds_superset_of_reference",
         "candidate_cds_subset_of_reference"], default="identical_cds_intervals")
    result["biological_review_class"] = np.select([~distinct, changed, exon_diff],
                                                  [SELF, DIFFERENT, UTR], default=EQUAL)
    for col in ["shared_cds_bp", "candidate_specific_cds_bp", "reference_specific_cds_bp",
                "candidate_specific_exon_bp", "reference_specific_exon_bp", "cds_jaccard", "exon_jaccard"]:
        result.loc[~distinct, col] = pd.NA
    return result


def peptide_tables(*, review: pd.DataFrame, matches: pd.DataFrame,
                   lookup: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Recount distinct deposited peptide strings and their matches within each gene.

    Args:
        review: Eligible transcripts with GENCODE protein identifiers.
        matches: Exact public PXD037531 sequence-match records.
        lookup: Translation records, including eligible proteins with zero peptide matches.

    Returns:
        Summary for every eligible candidate, matching sequence rows and distinguishing rows.
    """
    proteins = review[[TX, "gene_symbol", "gencode_protein_id"]].merge(
        lookup, on=TX, validate="one_to_one", how="left")
    if (set(review[TX]) != set(lookup[TX]) or
            not flags(values=proteins.candidate_protein_found_in_fasta).all() or
            proteins.gencode_protein_id.ne(proteins.candidate_protein_id).any()):
        raise ValueError("Public translation identifiers or FASTA coverage disagree.")
    matches = matches.copy()
    if (not set(matches[TX]) <= set(review[TX]) or
            matches.duplicated([TX, "clean_peptide_sequence"]).any() or
            not matches.clean_peptide_sequence.str.fullmatch(r"[A-Z]{7,}").all()):
        raise ValueError("Invalid or duplicate candidate/peptide combination.")
    prot = proteins.set_index(TX).candidate_protein_id
    if matches[TX].map(prot).ne(matches.candidate_protein_id).any():
        raise ValueError("Mismatch between the candidate translation and peptide record.")
    member_sets = [set(s.split(";")) for s in matches.same_gene_transcripts_containing_peptide]
    counts = np.array([len(s) for s in member_sets], dtype=int)
    if (not all(t in s for t, s in zip(matches[TX], member_sets, strict=True)) or
            not np.array_equal(counts, pd.to_numeric(matches.n_same_gene_proteins_containing_peptide))):
        raise ValueError("Same-gene match list disagrees with its candidate or count.")
    unique = counts == 1
    if not np.array_equal(unique, flags(values=matches.peptide_unique_within_gene)):
        raise ValueError("Reported within-gene specificity conflicts with its translation list.")
    matches["peptide_unique_within_gene"] = unique
    specific = matches.loc[unique].copy()
    for col, data in [("n_observed_peptides_mapping_candidate", matches),
                      ("n_gene_unique_observed_peptides", specific)]:
        proteins[col] = proteins[TX].map(data.groupby(TX).size()).fillna(0).astype(int)
    return proteins.drop(columns="gencode_protein_id"), matches, specific


def rebuild(*, inputs: Path, supplementary: Path) -> dict:
    """Regenerate all 13 supplementary tables, the figure inputs and manuscript counts.

    Args:
        inputs: Frozen public measurements.
        supplementary: Destination directory.

    Returns:
        Aggregate counts and rankings used in the manuscript and validation.
    """
    strict = select_candidates(inputs=inputs)
    review = strict.loc[strict.review_member].copy()
    cds = structures(review=review, measurements=read_tsv(
        path=inputs /"gencode_interval_measurements.tsv"))
    pep, raw, uniq = peptide_tables(review=review,
                                    matches=read_tsv(
                                        path=inputs /"pxd037531_peptide_matches.tsv.gz"),
                                    lookup=read_tsv(path=inputs /"gencode_protein_lookup.tsv"))
    combined = review.merge(cds[[TX, "final_reference_transcript_id", "distinct_comparator",
                                 "cds_change_class", "biological_review_class"]], on=TX, validate="one_to_one")
    combined = combined.merge(pep.drop(columns="gene_symbol"), on=TX, validate="one_to_one")
    different = combined.loc[combined.biological_review_class.eq(DIFFERENT)].copy()
    top = different.head(20).copy()
    examples = pd.DataFrame({"gene_symbol": ["AFG2B", "CFAP99", "SLC16A7", "ABCG4"]})
    examples["in_strict_set"] = examples.gene_symbol.isin(strict.gene_symbol)
    examples["in_review_set"] = examples.gene_symbol.isin(review.gene_symbol)
    audit_fields = ["gene_symbol", "gene_id", TX, "public_match", "in_sperm_rna", "in_public_proteome",
                    "sperm_tpm", *OT, *LOCAL, "public_sperm_support", "targetability_or_accessibility", "review_member"]
    tiers = read_tsv(path=inputs /"screen_tiers.tsv")
    aggregates = {
        "representatives": int(pd.to_numeric(tiers["count"]).sum()), "strict": len(strict),
        "public_sperm_support": int(strict.public_sperm_support.sum()), "review": len(review),
        "different_cds": len(different), "same_cds_exon_difference": int(cds.biological_review_class.eq(UTR).sum()),
        "same_intervals_distinct": int(cds.biological_review_class.eq(EQUAL).sum()),
        "no_distinct_comparator": int((~cds.distinct_comparator).sum()),
        "distinct_comparator": int(cds.distinct_comparator.sum()),
        "any_peptide": int(pep.n_observed_peptides_mapping_candidate.gt(0).sum()),
        "distinguishing_candidates": int(pep.n_gene_unique_observed_peptides.gt(0).sum()),
        "peptide_rows": len(raw), "distinguishing_rows": len(uniq),
        "rna_only_in_review": int((review.in_sperm_rna & ~review.in_public_proteome).sum()),
        "protein_only_in_review": int((~review.in_sperm_rna & review.in_public_proteome).sum()),
        "both_assays_in_review": int((review.in_sperm_rna & review.in_public_proteome).sum()),
    }
    summary = {**aggregates, "cds_classes": cds.cds_change_class.value_counts().to_dict(),
               "no_distinct_genes": cds.loc[~cds.distinct_comparator, "gene_symbol"].tolist(),
               "top20": top.gene_symbol.tolist(), "top20_distinguishing": top.loc[
                   top.n_gene_unique_observed_peptides.gt(0), "gene_symbol"].tolist(),
               "distinguishing": pep.loc[pep.n_gene_unique_observed_peptides.gt(0),
                                         ["gene_symbol", "n_gene_unique_observed_peptides"]].values.tolist()}
    counts = pd.concat([tiers.rename(columns={"tier": "set"}), pd.DataFrame(
        {"set": aggregates.keys(), "count": aggregates.values()})], ignore_index=True)
    tables = {1: strict, 2: review, 3: combined, 4: cds, 5: different, 6: pep, 7: raw, 8: uniq, 9: strict[audit_fields],
              10: examples, 11: strict.head(50), 12: counts, 13: top}
    for number, table in tables.items():
        write_tsv(data=table, path=supplementary /f"Table_S{number}_{TABLE_FILES[number]}.tsv")
    view_fields = [TX, "biological_review_class", "cds_change_class", "n_observed_peptides_mapping_candidate",
                   "n_gene_unique_observed_peptides"]
    figure_data = strict.merge(combined[view_fields], on=TX, how="left", validate="one_to_one")
    write_tsv(data=figure_data, path=supplementary /"figure_data" /"candidate_figure_data.tsv")
    (supplementary /"summary.json").write_text(json.dumps(summary, indent=2) +"\n", encoding="utf-8")
    LOGGER.info("Wrote %d public supplementary tables", len(tables))
    return summary


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, required=True)
    parser.add_argument("--supplementary", type=Path, required=True)
    args = parser.parse_args()
    rebuild(inputs=args.inputs, supplementary=args.supplementary)
