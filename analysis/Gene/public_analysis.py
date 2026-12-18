"""Rebuild the public-only sperm genomics analysis from frozen, public observations."""

from __future__ import annotations

import argparse
import json
import logging
from pathlib import Path
from typing import Mapping

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

from annotation_repair import repair_annotations
from matched_statistics import adjust_bh, prepare_universe, run_random_sets

LOGGER = logging.getLogger(__name__)
SET_NAMES = {
    "public_proteome": "Public proteome",
    "sperm_rna": "Sperm RNA",
    "testis_enriched_rna": "Testis-enriched RNA",
    "core_candidates": "Core candidates",
    "strict_candidates": "Strict candidates",
    "tractable_candidates": "Tractable candidates",
    "additional_candidates": "Additional candidates",
    "reproductive_reference": "Reproductive reference",
    "clinvar_high_confidence": "ClinVar high confidence",
    "clinvar_high_confidence_pathogenic": "ClinVar high confidence pathogenic",
}
MAIN_GENOMIC_SETS = (
    "public_proteome", "sperm_rna", "testis_enriched_rna", "strict_candidates",
    "tractable_candidates",
)
FEATURES = (
    "gc_gene_body_pct", "repeat_frac_tss_pm_50000", "dist_nearest_repeat_any_bp",
    "segdup_overlap_frac_gene_body", "dist_to_chr_end_bp", "gene_count_tss_pm_50000",
    "nn_dist_tss_bp",
)
TRACTABILITY = (
    "ot_any_small_molecule_tractable", "ot_any_antibody_tractable", "ot_any_protac_tractable",
)


def bool_values(*, series: pd.Series) -> pd.Series:
    """Parse frozen Boolean indicators without treating missing values as positive.

    Args:
        series: Input indicator values.

    Returns:
        Non-missing Boolean values; unsupported annotations give False.
    """
    return series.astype(str).str.strip().str.lower().isin(["true", "1", "1.0", "yes"])


def public_master(*, observations: pd.DataFrame, universe: pd.DataFrame
                  ) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Prepare one public-only record per symbol and recalculate protein annotation.

    Args:
        observations: Frozen public observations, containing no private proteomic fields.
        universe: Frozen GENCODE features and Open Targets annotations.

    Returns:
        Clean public master, annotation change log and records with repeated symbols.

    Raises:
        ValueError: For private fields, empty data, invalid identifiers or ambiguous joins.
    """
    forbidden = [c for c in observations if c.startswith("prot_") or
                 "internal" in c.lower() or "any_source" in c.lower() or
                 c in {"proteomics_evidence_level", "priority_score", "n_memberships"}]
    if forbidden:
        raise ValueError("Non-public or legacy-derived columns rejected: " + str(forbidden))
    if observations.empty or observations["gene_key"].isna().any():
        raise ValueError("A public table with non-empty gene symbols is required")
    out = observations.copy()
    out["gene_key"] = out["gene_key"].astype(str).str.strip().str.upper()
    if out["gene_key"].eq("").any():
        raise ValueError("Empty gene symbol")
    out["sperm_present_any"] = bool_values(series=out["sperm_present_any"])
    out["public_prot_present_any"] = bool_values(series=out["public_prot_present_any"])
    # Eligibility is determined entirely by public molecular observations.
    out = out.loc[out["sperm_present_any"] | out["public_prot_present_any"]].copy()
    duplicates = out.loc[out["gene_key"].duplicated(keep=False)].copy()
    out["target_median_tpm"] = pd.to_numeric(out["target_median_tpm"], errors="coerce")
    # One representative expression record per HGNC symbol. Other source rows remain available.
    out = out.sort_values(by=["gene_key", "target_median_tpm", "ensembl_gene_id"],
                          ascending=[True, False, True], na_position="last")
    out = out.drop_duplicates(subset="gene_key", keep="first").reset_index(drop=True)
    out, changes = repair_annotations(master=out)
    out["gene_id_base"] = out["ensembl_gene_id"].astype(str).str.replace(
        pat=r"\..*$", repl="", regex=True)
    annotations = universe[["gene_id", "ot_approved_symbol", *TRACTABILITY]].copy()
    annotations["gene_id_base"] = annotations["gene_id"].str.replace(
        pat=r"\..*$", repl="", regex=True)
    if annotations["gene_id_base"].duplicated().any():
        raise ValueError("Ambiguous GENCODE gene identifier in tractability table")
    out = out.merge(right=annotations, on="gene_id_base", how="left", validate="many_to_one")
    out["gencode_id_mapping_available"] = out["gene_id"].notna()
    for column in TRACTABILITY:
        out[column] = bool_values(series=out[column])
    out["any_tractability_flag"] = out[list(TRACTABILITY)].any(axis=1)
    out["ot_annotation_recorded"] = (out["ot_approved_symbol"].notna() |
                                       out["any_tractability_flag"])
    LOGGER.info("Prepared %s public symbols; %s repeated-symbol source rows",
                len(out), len(duplicates))
    return out, changes, duplicates


def define_sets(*, master: pd.DataFrame, reference: pd.DataFrame
                ) -> tuple[pd.DataFrame, dict[str, list[str]]]:
    """Apply fixed public-only eligibility rules and an explicitly bounded ranking score.

    Args:
        master: Public molecular universe with corrected annotations.
        reference: Public HPO, ClinVar and selected-literature union.

    Returns:
        Annotated master and canonical, alphabetically ordered symbol lists.

    Raises:
        ValueError: If scores or primary source indicators are inconsistent.
    """
    out = master.copy()
    tau = pd.to_numeric(out["tau"], errors="coerce")
    log_fc = pd.to_numeric(out["log2_fc_target_vs_max_non_target"], errors="coerce")
    dominant = pd.to_numeric(out["is_target_max_tissue"], errors="coerce").eq(1) & log_fc.gt(0)
    rna = bool_values(series=out["sperm_present_any"])
    protein = bool_values(series=out["public_prot_present_any"])
    if not rna.equals(pd.to_numeric(out["sperm_tpm_mean"], errors="coerce").gt(0.1)):
        raise ValueError("Frozen RNA indicator disagrees with TPM > 0.1")
    core = dominant & rna & protein
    enriched = dominant & rna & tau.ge(.95) & out["target_median_tpm"].ge(5)
    strict = core & tau.ge(.99) & log_fc.ge(5)
    tractable = core & out["any_tractability_flag"]
    reference_symbols = set(reference["gene_key"])
    additional = strict & tractable & enriched & ~out["gene_key"].isin(reference_symbols)
    masks = {
        "public_proteome": protein, "sperm_rna": rna, "testis_enriched_rna": enriched,
        "core_candidates": core, "strict_candidates": strict,
        "tractable_candidates": tractable, "additional_candidates": additional,
    }
    for key, mask in masks.items():
        out["in_" + key] = mask
    out["testis_dominant"] = dominant
    out["in_reproductive_reference"] = out["gene_key"].isin(reference_symbols)
    # Protein detection contributes only once. Frequency and private protein classes are unused.
    out["score_molecular_support"] = rna.astype(int) + protein.astype(int)
    out["score_small_molecule"] = 4 * out[TRACTABILITY[0]].astype(int)
    out["score_antibody"] = 2 * out[TRACTABILITY[1]].astype(int)
    out["score_degradation"] = 2 * out[TRACTABILITY[2]].astype(int)
    out["score_accessibility"] = 3 * out["biochemical_accessibility_score_norm"]
    score_columns = ["score_molecular_support", "score_small_molecule", "score_antibody",
                     "score_degradation", "score_accessibility"]
    out["priority_score"] = out[score_columns].sum(axis=1)
    if not out["biochemical_accessibility_score_norm"].between(0, 1).all():
        raise ValueError("Accessibility exceeds its fixed zero-to-eight scale")
    out["core_rank"] = pd.Series(index=out.index, dtype="Int64")
    ordered = out.loc[core].sort_values(by=["priority_score", "gene_key"],
                                      ascending=[False, True])
    out.loc[ordered.index, "core_rank"] = np.arange(1, len(ordered) + 1)
    sets = {key: sorted(out.loc[mask, "gene_key"].tolist()) for key, mask in masks.items()}
    sets["reproductive_reference"] = sorted(reference_symbols)
    for key, source_column in [
        ("clinvar_high_confidence", "clinvar_hc_present"),
        ("clinvar_high_confidence_pathogenic", "clinvar_hc_pathogenic_present"),
    ]:
        # The complete reference lists are supplied separately by main().
        sets[key] = sorted(out.loc[bool_values(series=out[source_column]), "gene_key"].tolist())
    return out, sets


def recovery_tests(*, sets: Mapping[str, list[str]], observed_genes: list[str]
                   ) -> pd.DataFrame:
    """Compare reference recovery against the publicly observed molecular universe.

    Args:
        sets: Canonical lists, including the reproductive reference.
        observed_genes: Public molecular universe symbols.

    Returns:
        Two-sided Fisher tests, effect sizes and BH values across six molecular/candidate sets.
    """
    background = set(observed_genes)
    reference = set(sets["reproductive_reference"]) & background
    rows = []
    for key in ["public_proteome", "sperm_rna", "testis_enriched_rna", "core_candidates",
                "strict_candidates", "tractable_candidates"]:
        target = set(sets[key]) & background
        a = len(target & reference)
        b = len(target - reference)
        c = len(reference - target)
        d = len(background - target - reference)
        odds, p_value = fisher_exact(table=[[a, b], [c, d]], alternative="two-sided")
        rows.append({"set_id": key, "set_name": SET_NAMES[key], "n_set": len(target),
                     "reference_overlap": a, "reference_in_universe": len(reference),
                     "n_universe": len(background), "a": a, "b": b, "c": c, "d": d,
                     "fold_enrichment": (a / len(target)) / (len(reference) / len(background)),
                     "odds_ratio": odds, "fisher_p": p_value})
    result = pd.DataFrame(rows)
    result["bh_q_six_sets"] = adjust_bh(p_values=result["fisher_p"])
    return result


def chromosome_tests(*, sets: Mapping[str, list[str]], universe: pd.DataFrame
                     ) -> pd.DataFrame:
    """Test chromosome representation against distinct standard-chromosome GENCODE features.

    Args:
        sets: Canonical public gene lists.
        universe: Frozen, unique-feature genomic background.

    Returns:
        Contingencies, odds ratios, two-sided Fisher probabilities and explicit BH families.

    Raises:
        ValueError: If the chromosome universe has repeated symbols or invalid units.
    """
    universe = universe.copy()
    universe["gene_key"] = universe["gene_key"].astype(str).str.strip().str.upper()
    if universe["gene_key"].duplicated().any() or universe["gene_id"].duplicated().any():
        raise ValueError("Genomic symbols and feature identifiers must be unique")
    chromosomes = [str(i) for i in range(1, 23)] + ["X", "Y"]
    chromosome = universe["Chromosome"].str.replace(pat="chr", repl="", regex=False)
    if not chromosome.isin(chromosomes).all():
        raise ValueError("Only standard chromosomes are eligible")
    rows = []
    for key in [*MAIN_GENOMIC_SETS, "clinvar_high_confidence",
                "clinvar_high_confidence_pathogenic"]:
        target = universe["gene_key"].isin(sets[key])
        for label in chromosomes:
            on_chromosome = chromosome.eq(label)
            a = int((target & on_chromosome).sum())
            b = int((target & ~on_chromosome).sum())
            c = int((~target & on_chromosome).sum())
            d = int((~target & ~on_chromosome).sum())
            odds, p_value = fisher_exact(table=[[a, b], [c, d]], alternative="two-sided")
            rows.append({"set_id": key, "set_name": SET_NAMES[key], "chromosome": label,
                         "n_input_symbols": len(sets[key]), "n_mapped_symbols": int(target.sum()),
                         "n_universe": len(universe), "a": a, "b": b, "c": c, "d": d,
                         "odds_ratio": odds, "fisher_p": p_value})
    result = pd.DataFrame(rows)
    result["bh_q_all_168"] = adjust_bh(p_values=result["fisher_p"])
    result["bh_q_within_set_24"] = result.groupby(by="set_id")["fisher_p"].transform(
        func=lambda p: adjust_bh(p_values=p))
    return result


def genomic_randomisation(*, sets: Mapping[str, list[str]], universe: pd.DataFrame,
                          output_dir: Path, n_permutations: int, seed: int) -> pd.DataFrame:
    """Rerun retained genomic claims using a correct conditional random-set null.

    Args:
        sets: Canonical symbol lists.
        universe: Frozen public genomic features.
        output_dir: Directory for complete nulls, stratum tables and summaries.
        n_permutations: Number of distinct-set Monte Carlo draws per query.
        seed: Seed offset; each query and feature universe receives a recorded seed.

    Returns:
        Combined results with separate global BH families for primary spacing,
        secondary mean spacing and 40 exploratory genomic-feature tests.
    """
    summaries = []
    for number, key in enumerate(MAIN_GENOMIC_SETS):
        for run_name, eligible, features in [
            ("primary", universe, FEATURES),
            ("recombination", universe.loc[universe["recomb_tss_pm_50000_mean"].notna()],
             ("recomb_tss_pm_50000_mean",)),
        ]:
            run_dir = output_dir / "nulls" / key / run_name
            run_dir.mkdir(parents=True, exist_ok=True)
            summary_path = run_dir / "summary.tsv"
            run_seed = seed + 10 * number + int(run_name == "recombination")
            if summary_path.exists():
                LOGGER.info("Reusing completed %s %s", key, run_name)
                # Keep the original floating-point values when resuming a run.
                summary = pd.read_csv(
                    filepath_or_buffer=summary_path, sep="\t", float_precision="round_trip"
                )
                if (not summary["n_permutations"].eq(n_permutations).all() or
                        not summary["seed"].eq(run_seed).all()):
                    raise ValueError("Existing run has different permutation settings")
            else:
                LOGGER.info("Starting %s %s", key, run_name)
                prepared = prepare_universe(frame=eligible, target_genes=sets[key],
                                            n_length_bins=10, n_gc_bins=10, match_on_gc=False)
                summary, null = run_random_sets(universe=prepared, features=features,
                                               n_permutations=n_permutations, seed=run_seed)
                summary["set_id"] = key
                summary["run_name"] = run_name
                null.to_csv(path_or_buf=run_dir / "complete_null.tsv.gz", sep="\t", index=False)
                strata = prepared.groupby(by="match_key")["is_target"].agg(["size", "sum"])
                strata.columns = ["n_eligible", "n_targets"]
                strata.to_csv(path_or_buf=run_dir / "strata.tsv", sep="\t", index=True)
                summary.to_csv(path_or_buf=summary_path, sep="\t", index=False)
            summaries.append(summary)
    results = pd.concat(objs=summaries, ignore_index=True)
    statistic = results["statistic"]
    results["test_family"] = "exploratory_features_40"
    results.loc[statistic.str.contains("nearest_neighbour") & results.run_name.eq("primary"),
                "test_family"] = "secondary_mean_spacing_5"
    results.loc[statistic.eq("median_nearest_neighbour_bp") & results.run_name.eq("primary"),
                "test_family"] = "primary_median_spacing_5"
    keep = ~((results.run_name == "recombination") & statistic.str.contains("nearest_neighbour"))
    results = results.loc[keep].copy()
    results["bh_q_family"] = results.groupby(by="test_family")["empirical_p"].transform(
        func=lambda p: adjust_bh(p_values=p))
    return results


def main(*, argv=None) -> int:
    """Run the public-only rebuild using named CLI options.

    Args:
        argv: Optional argument list for a command-line test.

    Returns:
        Zero after successful output and all numerical checks.
    """
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--n-permutations", type=int, default=10000)
    parser.add_argument("--seed", type=int, default=20261106)
    parser.add_argument("--skip-randomisation", action="store_true")
    args = parser.parse_args(args=argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    observations = pd.read_csv(filepath_or_buffer=args.input_dir / "public_observations.tsv.gz",
                               sep="\t", low_memory=False)
    universe = pd.read_csv(filepath_or_buffer=args.input_dir / "genomic_universe.tsv.gz",
                          sep="\t", low_memory=False)
    reference = pd.read_csv(filepath_or_buffer=args.input_dir / "reproductive_reference.tsv", sep="\t")
    master, changes, duplicates = public_master(observations=observations, universe=universe)
    master, sets = define_sets(master=master, reference=reference)
    complete_clinvar = json.loads((args.input_dir / "clinvar_gene_lists.json").read_text())
    sets.update(complete_clinvar)
    master.to_csv(path_or_buf=args.output_dir / "public_genes_master.tsv.gz", sep="\t", index=False)
    master.loc[master.in_core_candidates].sort_values(by="core_rank").to_csv(
        path_or_buf=args.output_dir / "core_candidates_ranked.tsv", sep="\t", index=False)
    changes.to_csv(path_or_buf=args.output_dir / "annotation_changes.tsv.gz", sep="\t", index=False)
    duplicates.to_csv(path_or_buf=args.output_dir / "repeated_symbol_source_rows.tsv", sep="\t", index=False)
    (args.output_dir / "gene_sets.json").write_text(data=json.dumps(sets, indent=2) + "\n")
    long_sets = pd.DataFrame.from_records(
        data=[{"set_id": key, "set_name": SET_NAMES[key], "gene_key": gene}
              for key, genes in sets.items() for gene in genes])
    long_sets.to_csv(path_or_buf=args.output_dir / "gene_set_memberships.tsv", sep="\t", index=False)
    recovery_tests(sets=sets, observed_genes=master.gene_key.tolist()).to_csv(
        path_or_buf=args.output_dir / "reference_recovery.tsv", sep="\t", index=False)
    chromosome_tests(sets=sets, universe=universe).to_csv(
        path_or_buf=args.output_dir / "chromosome_tests.tsv", sep="\t", index=False)
    metadata = {"analysis_version": "2.0.0", "public_molecular_universe": len(master),
                "set_names": SET_NAMES, "set_sizes": {key: len(genes) for key, genes in sets.items()},
                "testis_dominant": int(master.testis_dominant.sum()),
                "public_proteome_accession": "PXD037531", "rna_accession": "GSE40181",
                "rna_library": "GSM987942", "n_permutations": args.n_permutations,
                "seed": args.seed, "matching": "chromosome and 10 log10-length quantile bins",
                "null": "conditional labels, all eligible genes, no replacement within a draw",
                "ranking": "RNA+public protein+4SM+2AB+2degradation+3(accessibility/8)",
                "reproductive_reference_total": len(reference),
                "reproductive_reference_observed": int(master.in_reproductive_reference.sum())}
    (args.output_dir / "analysis_settings.json").write_text(data=json.dumps(metadata, indent=2) + "\n")
    LOGGER.info("Canonical set sizes: %s", metadata["set_sizes"])
    if not args.skip_randomisation:
        genomic_randomisation(sets=sets, universe=universe, output_dir=args.output_dir,
                              n_permutations=args.n_permutations, seed=args.seed).to_csv(
            path_or_buf=args.output_dir / "genomic_randomisation.tsv", sep="\t", index=False)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
