"""Reproduce the reported RNA-cut-off and chromosome-background sensitivity analyses."""

from __future__ import annotations

import argparse
import json
import logging
from pathlib import Path

import pandas as pd

from public_analysis import bool_values, chromosome_tests

LOGGER = logging.getLogger(__name__)
RNA_CUTOFFS = (0.1, 0.5, 1.0)
SUPPLEMENT = "Supplementary_File_6_Sensitivity_Analyses.xlsx"


def rna_threshold_counts(*, master: pd.DataFrame) -> pd.DataFrame:
    """Count core and strict candidates after raising the sperm RNA threshold.

    Args:
        master: Frozen public gene-level results with primary candidate memberships.

    Returns:
        Counts at each strictly greater-than TPM cut-off.

    Raises:
        ValueError: If primary memberships are inconsistent with the starting cut-off.
    """
    tpm = pd.to_numeric(master["sperm_tpm_mean"], errors="raise")
    core = bool_values(series=master["in_core_candidates"])
    strict = bool_values(series=master["in_strict_candidates"])
    if (core & ~tpm.gt(other=RNA_CUTOFFS[0]).fillna(False)).any() or (strict & ~core).any():
        raise ValueError("Primary candidate memberships disagree with the starting filter")
    return pd.DataFrame(data=[
        {
            "sperm_rna_tpm_above": cutoff,
            "core_candidates": int((core & tpm.gt(other=cutoff)).sum()),
            "strict_candidates": int((strict & tpm.gt(other=cutoff)).sum()),
        }
        for cutoff in RNA_CUTOFFS
    ])


def chromosome_background_counts(*, master: pd.DataFrame, universe: pd.DataFrame,
                                 sets: dict[str, list[str]],
                                 primary: pd.DataFrame) -> pd.DataFrame:
    """Recheck the original Fisher tests and run the same family within public observations.

    Args:
        master: Frozen public molecular background, with one row per gene symbol.
        universe: Frozen GENCODE features on chromosomes 1–22, X and Y.
        sets: Original gene lists for the seven chromosome queries.
        primary: Saved original chromosome tests to reproduce.

    Returns:
        The 168 contingencies and statistical results for each of two backgrounds.

    Raises:
        ValueError: If no publicly observed gene maps to the GENCODE background.
        AssertionError: If the recomputed primary tests disagree with the saved results.
    """
    full = chromosome_tests(sets=sets, universe=universe)
    keys = ["set_id", "chromosome"]
    pd.testing.assert_frame_equal(
        left=full.set_index(keys).sort_index(),
        right=primary.set_index(keys).sort_index(),
        check_exact=False,
        rtol=1e-10,
        atol=1e-30,
    )
    observed_symbols = master["gene_key"].astype("string").str.strip().str.upper()
    genomic_symbols = universe["gene_key"].astype("string").str.strip().str.upper()
    observed = universe.loc[genomic_symbols.isin(values=observed_symbols.dropna())]
    if observed.empty:
        raise ValueError("No public molecular genes mapped to the chromosome background")
    restricted = chromosome_tests(sets=sets, universe=observed)
    LOGGER.info("Reproduced %d primary tests and ran %d tests across %d observed features",
                len(full), len(restricted), len(observed))
    return pd.concat(objs=[
        full.assign(background="All GENCODE features"),
        restricted.assign(background="Publicly observed genes"),
    ], ignore_index=True)[["background", *full.columns]]


def workbook_payload(*, rna: pd.DataFrame, chromosomes: pd.DataFrame) -> dict:
    """Prepare typed spreadsheet tables from the frozen sensitivity results.

    Args:
        rna: Sperm RNA threshold counts.
        chromosomes: Tests for the two chromosome backgrounds.

    Returns:
        Payload for the public supplement workbook exporter.
    """
    notes = [
        ["RNA thresholds", "Counts use the processed GSE40181 library GSM987942 and PXD037531 "
         "public protein calls. Only the sperm RNA cut-off changes."],
        ["Cut-off", "Each comparison uses strictly greater than the specified TPM."],
        ["Chromosome backgrounds", "The primary background is GENCODE v49 on chromosomes 1–22, "
         "X and Y. The alternative is the subset observed in sperm RNA (>0.1 TPM) or public "
         "protein. Each query is restricted to its mapped genes in that background."],
        ["Contingencies", "a and b count target genes on and off the chromosome. "
         "c and d count non-target genes on and off the chromosome. Infinite odds ratios "
         "are labelled Inf and undefined odds ratios are blank."],
        ["Significance", "Fisher tests are two-sided. The reported BH q values correct across "
         "168 tests separately for each background. Within-set q values are descriptive."],
        ["Scope", "The background comparison concerns chromosome representation. The matched "
         "nearest-neighbour analysis is described in Supplementary File 4."],
        ["Reproduction", "sensitivity_analyses.py regenerates both TSV tables from the "
         "frozen processed inputs and memberships in the reproducibility package."],
    ]
    rna_table = rna.rename(columns={
        "sperm_rna_tpm_above": "Sperm RNA cut-off (TPM >)",
        "core_candidates": "Core candidates",
        "strict_candidates": "Strict candidates",
    })
    chromosome_table = chromosomes.drop(columns="set_id").rename(columns={
        "background": "Comparison background",
        "set_name": "Gene set",
        "chromosome": "Chromosome",
        "n_input_symbols": "Input genes",
        "n_mapped_symbols": "Mapped genes",
        "n_universe": "Background genes",
        "odds_ratio": "Odds ratio",
        "fisher_p": "Fisher P",
        "bh_q_all_168": "BH q (168 tests)",
        "bh_q_within_set_24": "BH q (24 tests)",
    })
    chromosome_table = chromosome_table.astype(object).where(chromosome_table.notna(), None)
    chromosome_table.loc[chromosomes.odds_ratio.eq(other=float("inf")), "Odds ratio"] = "Inf"
    return {"filename": SUPPLEMENT, "sheets": [
        {"name": "Summary", "columns": ["Item", "Definition"], "data": notes},
        {"name": "RNA thresholds", "columns": list(rna_table.columns),
         "data": [list(row) for row in rna_table.itertuples(index=False, name=None)],
         "number_formats": {"Sperm RNA cut-off (TPM >)": "0.0"}},
        {"name": "Chromosome tests", "columns": list(chromosome_table.columns),
         "data": chromosome_table.to_numpy().tolist(),
         "column_widths": {"Comparison background": 184, "Gene set": 260,
                           "Chromosome": 102, "Input genes": 100, "Mapped genes": 110,
                           "Background genes": 130, "a": 64, "b": 64, "c": 64, "d": 64},
         "number_formats": {"Odds ratio": "0.000", "Fisher P": "0.000E+00",
                            "BH q (168 tests)": "0.000E+00", "BH q (24 tests)": "0.000E+00"}},
    ]}


def main(*, argv: list[str] | None = None) -> int:
    """Write the two supplementary result tables and the workbook payload.

    Args:
        argv: Optional named command-line arguments.

    Returns:
        Zero after the sensitivity outputs have been written.
    """
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--analysis-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args(args=argv)
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    results = args.analysis_dir / "results"
    master = pd.read_csv(filepath_or_buffer=results / "public_genes_master.tsv.gz",
                         sep="\t", low_memory=False)
    universe = pd.read_csv(filepath_or_buffer=args.analysis_dir / "inputs/genomic_universe.tsv.gz",
                           sep="\t", usecols=["gene_key", "gene_id", "Chromosome"])
    sets = json.loads((results / "gene_sets.json").read_text(encoding="utf-8"))
    primary = pd.read_csv(filepath_or_buffer=results / "chromosome_tests.tsv", sep="\t")
    rna = rna_threshold_counts(master=master)
    chromosomes = chromosome_background_counts(
        master=master, universe=universe, sets=sets, primary=primary,
    )
    args.output_dir.mkdir(parents=True, exist_ok=True)
    rna.to_csv(path_or_buf=args.output_dir / "rna_threshold_sensitivity.tsv",
               sep="\t", index=False)
    chromosomes.to_csv(path_or_buf=args.output_dir / "chromosome_background_sensitivity.tsv",
                       sep="\t", index=False)
    payload = workbook_payload(rna=rna, chromosomes=chromosomes)
    (args.output_dir / "sensitivity_workbook.json").write_text(
        data=json.dumps(payload, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8",
    )
    LOGGER.info("Wrote sensitivity results to %s", args.output_dir)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
