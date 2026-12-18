"""Prepare typed supplementary workbook data from canonical public analysis results."""

from __future__ import annotations

import argparse
import json
import logging
from pathlib import Path

import pandas as pd

from public_analysis import SET_NAMES

LOGGER = logging.getLogger(__name__)


def sheet_payload(*, name: str, frame: pd.DataFrame) -> dict:
    """Serialise one scientific table with typed values and explicit headers.

    Args:
        name: Excel worksheet name, at most 31 characters.
        frame: Complete source table; no rows are removed for presentation.

    Returns:
        JSON-compatible worksheet payload with null values for missing observations.

    Raises:
        ValueError: For invalid names, duplicate headers or an empty column schema.
    """
    if not name or len(name) > 31 or frame.columns.duplicated().any() or not len(frame.columns):
        raise ValueError("Invalid worksheet name or table columns")
    typed = frame.astype(object).where(cond=pd.notna(frame), other=None)
    # pandas.to_json uses decimal-place rounding that can turn tiny real P values into zero.
    # Native Python floats retain the original exponent and round-trip through JSON.
    return {"name": name, "columns": frame.columns.tolist(), "data": typed.values.tolist()}


def workbook_payloads(*, input_dir: Path, results_dir: Path) -> list[dict]:
    """Assemble the four replacement supplements with documented statistical provenance.

    Args:
        input_dir: Frozen public inputs.
        results_dir: Complete corrected analysis results.

    Returns:
        Four ordered workbook payloads with all requested gene and statistical records.
    """
    master = pd.read_csv(filepath_or_buffer=results_dir / "public_genes_master.tsv.gz",
                         sep="\t", low_memory=False)
    front = ["gene_key", "core_rank", "in_core_candidates", "in_strict_candidates",
             "in_tractable_candidates", "in_additional_candidates", "in_testis_enriched_rna",
             "sperm_tpm_mean", "public_prot_present_any", "target_median_tpm", "tau",
             "log2_fc_target_vs_max_non_target", "priority_score"]
    master = master[front + [column for column in master if column not in front]]
    reference = pd.read_csv(filepath_or_buffer=input_dir / "reproductive_reference.tsv", sep="\t")
    reference["observed_in_public_background"] = reference.gene_key.isin(master.gene_key)
    sets = json.loads((results_dir / "gene_sets.json").read_text())
    rules = {
        "public_proteome": "Binary processed PXD037531 protein presence",
        "sperm_rna": "GSM987942 TPM > 0.1",
        "testis_enriched_rna": "Testis dominance, tau >= 0.95, testis median TPM >= 5, sperm TPM > 0.1",
        "core_candidates": "Public protein and sperm RNA presence, plus testis dominance",
        "strict_candidates": "Core candidates with tau >= 0.99 and log2 testis/next tissue >= 5",
        "tractable_candidates": "Core candidates with at least one Open Targets modality flag",
        "additional_candidates": "Strict AND tractable AND testis-enriched RNA, excluding reproductive reference",
        "reproductive_reference": "Union of HPO, ClinVar-best and selected literature; 208/283 observed",
        "clinvar_high_confidence": "Frozen higher-review-status ClinVar gene extraction",
        "clinvar_high_confidence_pathogenic": "Higher-review-status ClinVar with pathogenic/likely pathogenic support",
    }
    definitions = pd.DataFrame.from_records(data=[
        {"set_id": key, "set_name": SET_NAMES[key], "genes": len(genes), "definition": rules[key]}
        for key, genes in sets.items()])
    classes = master.loc[master.in_tractable_candidates, "predicted_target_class"].value_counts()
    class_table = pd.DataFrame({"heuristic_class": classes.index, "genes": classes.values,
                                "fraction_of_609": classes.values / 609})
    chromosome = pd.read_csv(filepath_or_buffer=results_dir / "chromosome_tests.tsv", sep="\t")
    genomic = pd.read_csv(filepath_or_buffer=results_dir / "genomic_randomisation.tsv", sep="\t")
    go = pd.read_csv(filepath_or_buffer=results_dir / "go_local/all_tests.tsv.gz", sep="\t")
    go_summary = go.groupby(by=["set_id", "namespace"], as_index=False).agg(
        query_input=("n_query_input", "first"), query_annotated=("n_query_annotated", "first"),
        background_observed=("n_background_observed", "first"),
        background_annotated=("n_background_annotated", "first"), tested_terms=("go_id", "size"))
    common_notes = [
        ("Version", "Public-only corrected analysis 2.0.0; frozen results, 6 November 2026"),
        ("Public protein source", "Greither et al. 2023; PXD037531; binary processed gene-level presence"),
        ("RNA source", "GSE40181 processed file; GSM987942 only, one donor mRNA library"),
        ("Expression source", "GTEx v11, 68 tissue-category medians"),
        ("Public molecular background", "8,171 genes detected in sperm RNA or the public proteome"),
        ("Reference", "283 public reference genes; 208 observed in the public molecular background"),
        ("Code and complete data", "Accompanying public-only reproducibility package; no raw-MS reprocessing"),
    ]
    master_notes = common_notes + [
        ("Gene records", "One row per symbol; highest testis median TPM resolves repeated expression mappings"),
        ("Rank", "Core candidates only; score descending, gene symbol ascending for ties"),
        ("Score", "RNA + public protein + 4 small-molecule + 2 antibody + 2 degradation + 3 accessibility/8"),
        ("Missing annotation", "False indicates no positive supporting annotation, not demonstrated biological absence"),
        ("Classes", "Text-derived heuristic labels, not experimentally verified functions"),
    ]
    functional_notes = common_notes + [
        ("Recovery tests", "Two-sided Fisher; BH across six tested molecular/candidate sets; background 8,171 with 208 reference genes"),
        ("GO libraries", "Enrichr GO BP, MF and CC 2025; frozen public GMTs supplied; calculations run locally"),
        ("GO background", "Public molecular genes with at least one annotation in the relevant namespace"),
        ("GO test family", "One-sided hypergeometric; BH across all GO namespaces within each query; all zero-overlap tests retained"),
    ]
    chromosome_notes = common_notes + [
        ("Genomic background", "GENCODE v49 GRCh38, 76,558 distinct standard-chromosome gene features"),
        ("Mapping", "Case-normalised gene keys; unique symbols and feature identifiers"),
        ("Contingency", "a target/on chromosome; b target/other; c non-target/on; d non-target/other"),
        ("Primary correction", "BH across all 168 two-sided Fisher tests; use bh_q_all_168"),
        ("Secondary correction", "bh_q_within_set_24 is supplied for comparison, not primary reporting"),
    ]
    genomic_notes = common_notes + [
        ("Genomic background", "GENCODE v49 GRCh38; 76,558 standard-chromosome features; finite-value universe for recombination"),
        ("Null", "10,000 conditional label randomisations per query/universe; targets eligible; no replacement within a draw"),
        ("Matching", "Chromosome and ten full-universe quantile bins of log10 gene length; GC is an outcome"),
        ("Spacing", "Within-set midpoint distances; chromosome singletons omitted; lower-tail plus-one empirical P"),
        ("Feature tests", "Observed median versus random-set medians; twice smaller corrected tail; GC percent, distances bp, repeat/segdup fractions"),
        ("BH families", "Five primary median spacing; five secondary mean spacing; 40 exploratory feature tests"),
        ("Complete nulls", "results/nulls in accompanying package: all 100,000 draws, strata, recorded seeds and run settings"),
        ("Recombination units", "Frozen UCSC recombAvg track values; means within TSS +/- 50 kb"),
        ("Null interval", "2.5th–97.5th null percentiles describe the random-set distribution, not population confidence limits"),
    ]
    notes = lambda rows: pd.DataFrame.from_records(data=rows, columns=["item", "description"])
    return [
        {"filename": "Supplementary_File_1_Public_Genes_Master.xlsx", "sheets": [
            sheet_payload(name="Public_genes_master", frame=master),
            sheet_payload(name="Repeated_expression_records", frame=pd.read_csv(
                filepath_or_buffer=results_dir / "repeated_symbol_source_rows.tsv", sep="\t")),
            sheet_payload(name="ReadMe", frame=notes(master_notes))]},
        {"filename": "Supplementary_File_2_Candidate_Sets_and_GO.xlsx", "sheets": [
            sheet_payload(name="Definitions", frame=definitions),
            sheet_payload(name="Gene_sets", frame=pd.read_csv(
                filepath_or_buffer=results_dir / "gene_set_memberships.tsv", sep="\t")),
            sheet_payload(name="Reproductive_reference", frame=reference),
            sheet_payload(name="Reference_recovery", frame=pd.read_csv(
                filepath_or_buffer=results_dir / "reference_recovery.tsv", sep="\t")),
            sheet_payload(name="Protein_classes", frame=class_table),
            sheet_payload(name="GO_significant", frame=go.loc[go.bh_q_all_go_within_query.lt(.05)]),
            sheet_payload(name="GO_denominators", frame=go_summary),
            sheet_payload(name="GO_all_tests", frame=go),
            sheet_payload(name="ReadMe", frame=notes(functional_notes))]},
        {"filename": "Supplementary_File_3_Chromosome_Enrichment.xlsx", "sheets": [
            sheet_payload(name="Chromosome_tests", frame=chromosome),
            sheet_payload(name="ReadMe", frame=notes(chromosome_notes))]},
        {"filename": "Supplementary_File_4_Matched_Genomic_Tests.xlsx", "sheets": [
            sheet_payload(name="Matched_tests", frame=genomic),
            sheet_payload(name="ReadMe", frame=notes(genomic_notes))]},
    ]


def main(*, argv=None) -> int:
    """Export supplementary workbook payloads using named directories.

    Args:
        argv: Optional named command-line options.

    Returns:
        Zero after the complete typed data payload is written.
    """
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, required=True)
    parser.add_argument("--results-dir", type=Path, required=True)
    parser.add_argument("--output-json", type=Path, required=True)
    args = parser.parse_args(args=argv)
    payloads = workbook_payloads(input_dir=args.input_dir, results_dir=args.results_dir)
    args.output_json.write_text(data=json.dumps(payloads, allow_nan=False) + "\n")
    LOGGER.info("Prepared four complete supplementary workbook payloads")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
