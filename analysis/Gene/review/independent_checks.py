"""Independently audit numerical claims without changing the submission files."""

import gzip
import argparse
import json
import logging
from pathlib import Path
import re

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control, fisher_exact, hypergeom

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--analysis-dir", type=Path, required=True)
parser.add_argument("--output-dir", type=Path, required=True)
args = parser.parse_args()
BASE = args.analysis_dir.resolve()
OUT = args.output_dir.resolve()
OUT.mkdir(parents=True, exist_ok=True)
logging.basicConfig(level=logging.INFO,
                    format="%(asctime)s %(levelname)s %(message)s")
master = pd.read_csv(filepath_or_buffer=BASE / "results/public_genes_master.tsv.gz",
                     sep="\t", low_memory=False)
source = pd.read_csv(filepath_or_buffer=BASE / "inputs/public_observations.tsv.gz",
                     sep="\t", low_memory=False)
universe = pd.read_csv(filepath_or_buffer=BASE / "inputs/genomic_universe.tsv.gz",
                       sep="\t", low_memory=False)
universe["gene_key"] = universe.gene_key.astype(str).str.strip().str.upper()
sets = json.loads((BASE / "results/gene_sets.json").read_text())
reference = pd.read_csv(filepath_or_buffer=BASE / "inputs/reproductive_reference.tsv", sep="\t")
report = {}

source = source.sort_values(by=["gene_key", "target_median_tpm", "ensembl_gene_id"],
                            ascending=[True, False, True], na_position="last")
source = source.drop_duplicates(subset="gene_key", keep="first")
assert set(source.gene_key) == set(master.gene_key)
rna = master.sperm_tpm_mean.gt(other=0.1)
protein = master.public_prot_present_any.astype(bool)
dominant = master.is_target_max_tissue.eq(other=1) & master.log2_fc_target_vs_max_non_target.gt(0)
core = rna & protein & dominant
strict = core & master.tau.ge(other=0.99) & master.log2_fc_target_vs_max_non_target.ge(other=5)
tractable = core & master[["ot_any_small_molecule_tractable", "ot_any_antibody_tractable",
                          "ot_any_protac_tractable"]].any(axis=1)
enriched = rna & dominant & master.tau.ge(other=0.95) & master.target_median_tpm.ge(other=5)
additional = strict & tractable & enriched & ~master.gene_key.isin(values=reference.gene_key)
for key, mask in [("public_proteome", protein), ("sperm_rna", rna),
                  ("testis_enriched_rna", enriched), ("core_candidates", core),
                  ("strict_candidates", strict), ("tractable_candidates", tractable),
                  ("additional_candidates", additional)]:
    assert set(master.loc[mask, "gene_key"]) == set(sets[key]), key
report["set_counts"] = {key: len(value) for key, value in sets.items()}
report["assay_intersection"] = int((rna & protein).sum())
report["strict_tractable_intersection"] = int((strict & tractable).sum())

recovery = pd.read_csv(filepath_or_buffer=BASE / "results/reference_recovery.tsv", sep="\t")
observed_genes = set(master.gene_key)
observed_reference = set(reference.gene_key) & observed_genes
recovery_p = []
for row in recovery.itertuples(index=False):
    selected = set(sets[row.set_id])
    a, b = len(selected & observed_reference), len(selected - observed_reference)
    c = len(observed_reference - selected)
    d = len(observed_genes - selected - observed_reference)
    assert [a, b, c, d] == [row.a, row.b, row.c, row.d]
    result = fisher_exact(table=[[a, b], [c, d]], alternative="two-sided")
    assert np.isclose(a=len(observed_genes)*a/len(selected)/len(observed_reference),
                      b=row.fold_enrichment)
    assert np.isclose(a=result.pvalue, b=row.fisher_p, rtol=1e-10, atol=1e-30)
    recovery_p.append(result.pvalue)
assert np.allclose(a=false_discovery_control(ps=recovery_p), b=recovery.bh_q_six_sets,
                    rtol=1e-10, atol=1e-30)
report["reference_tests_checked"] = len(recovery)

chromosomes = pd.read_csv(filepath_or_buffer=BASE / "results/chromosome_tests.tsv", sep="\t")
chromosome_labels = universe.Chromosome.astype(str).str.replace(pat="chr", repl="", regex=False)
chromosome_p = []
for row in chromosomes.itertuples(index=False):
    selected = universe.gene_key.isin(values=sets[row.set_id])
    on = chromosome_labels.eq(other=str(row.chromosome))
    table = [[int((selected & on).sum()), int((selected & ~on).sum())],
             [int((~selected & on).sum()), int((~selected & ~on).sum())]]
    assert sum(sum(values) for values in table) == len(universe)
    assert table == [[row.a, row.b], [row.c, row.d]]
    result = fisher_exact(table=table, alternative="two-sided")
    assert np.isclose(a=result.pvalue, b=row.fisher_p, rtol=1e-10, atol=1e-30)
    assert np.isclose(a=result.statistic, b=row.odds_ratio)
    chromosome_p.append(result.pvalue)
assert np.allclose(a=false_discovery_control(ps=chromosome_p), b=chromosomes.bh_q_all_168,
                    rtol=1e-10, atol=1e-30)
report["chromosome_tests_checked"] = len(chromosomes)

genomic = pd.read_csv(filepath_or_buffer=BASE / "results/genomic_randomisation.tsv", sep="\t")
null_draws = 0
for (set_id, run_name), group in genomic.groupby(by=["set_id", "run_name"]):
    null = pd.read_csv(filepath_or_buffer=BASE / "results/nulls" / set_id / run_name /
                       "complete_null.tsv.gz", sep="\t")
    assert len(null) == 10000 and null.replicate.tolist() == list(range(1, 10001))
    null_draws += len(null)
    eligible = universe if run_name == "primary" else universe.loc[
        universe.recomb_tss_pm_50000_mean.notna()]
    selected = eligible.loc[eligible.gene_key.isin(values=sets[set_id])]
    nn = []
    for _, chromosome in selected.groupby(by="Chromosome"):
        points = np.sort((chromosome.Start.to_numpy()+chromosome.End.to_numpy())/2)
        if len(points) > 1:
            gaps = np.diff(a=points)
            nn.extend(np.minimum(np.r_[np.inf, gaps], np.r_[gaps, np.inf]).tolist())
    for row in group.itertuples(index=False):
        values = null[row.statistic].to_numpy()
        if row.statistic == "median_nearest_neighbour_bp":
            observed = float(np.median(a=nn))
        elif row.statistic == "mean_nearest_neighbour_bp":
            observed = float(np.mean(a=nn))
        else:
            observed = float(np.median(a=selected[row.statistic]))
        assert np.isclose(a=observed, b=row.observed, rtol=1e-12, atol=1e-8)
        assert np.isclose(a=np.median(a=values), b=row.null_median, rtol=1e-12)
        p_low = (1+np.count_nonzero(a=values <= observed))/(len(values)+1)
        p_high = (1+np.count_nonzero(a=values >= observed))/(len(values)+1)
        p_value = p_low if row.alternative == "less" else min(1, 2*min(p_low, p_high))
        assert np.isclose(a=p_value, b=row.empirical_p, rtol=1e-12, atol=1e-30)
for _, group in genomic.groupby(by="test_family"):
    assert np.allclose(a=false_discovery_control(ps=group.empirical_p), b=group.bh_q_family,
                        rtol=1e-10, atol=1e-30)
report["genomic_tests_checked"] = len(genomic)
report["complete_null_draws_checked"] = null_draws
report["significant_feature_tests"] = int(((genomic.test_family == "exploratory_features_40")
                                          & genomic.bh_q_family.lt(other=0.05)).sum())

go = pd.read_csv(filepath_or_buffer=BASE / "results/go_local/all_tests.tsv.gz", sep="\t")
libraries = {}
for namespace, label in [("BP", "Biological_Process"), ("MF", "Molecular_Function"),
                          ("CC", "Cellular_Component")]:
    with gzip.open(filename=BASE / "inputs/go" / f"GO_{label}_2025.gmt.gz", mode="rt") as stream:
        terms = {}
        for line in stream:
            parts = line.rstrip("\n").split("\t")
            match = re.search(pattern=r"GO:\d{7}", string=parts[0])
            assert match is not None
            terms[match.group(0)] = {value.upper().strip() for value in parts[2:] if value.strip()}
    annotated = set().union(*terms.values()) & observed_genes
    libraries[namespace] = (terms, annotated)
go_p = []
for row in go.itertuples(index=False):
    terms, annotated = libraries[row.namespace]
    selected = set(sets[row.set_id]) & annotated
    term = terms[row.go_id] & annotated
    common = selected & term
    assert (len(selected), len(annotated), len(term), len(common)) == (
        row.n_query_annotated, row.n_background_annotated, row.n_term_background, row.overlap)
    assert set(str(row.overlap_genes).split(";")) == common or not common
    p_value = hypergeom.sf(k=len(common)-1, M=len(annotated), n=len(term), N=len(selected))
    assert np.isclose(a=p_value, b=row.p_value, rtol=1e-10, atol=1e-30)
    go_p.append(p_value)
for _, group in go.groupby(by="set_id"):
    assert np.allclose(a=false_discovery_control(ps=group.p_value),
                        b=group.bh_q_all_go_within_query, rtol=1e-10, atol=1e-30)
report["go_tests_checked"] = len(go)
report["significant_go_terms"] = go.loc[go.bh_q_all_go_within_query.lt(other=0.05)].groupby(
    by=["set_id", "namespace"]).size().to_dict()
report["significant_go_terms"] = {"/".join(key): int(value)
                                   for key, value in report["significant_go_terms"].items()}

report["tractability_modality_counts"] = {}
for name, mask in [("core", core), ("strict", strict), ("tractable", tractable),
                    ("additional", additional)]:
    subset = master.loc[mask]
    report["tractability_modality_counts"][name] = {
        column: int(subset[column].sum()) for column in [
            "ot_any_small_molecule_tractable", "ot_any_antibody_tractable",
            "ot_any_protac_tractable", "ot_annotation_recorded", "gencode_id_mapping_available",
            "is_cell_surface_candidate", "is_secreted", "has_transmembrane"]}
report["strict_tractable_enriched"] = int((strict & tractable & enriched).sum())
report["strict_without_testis_5tpm"] = int((strict & master.target_median_tpm.lt(other=5)).sum())
report["core_gene_types"] = master.loc[core, "gene_type"].value_counts().to_dict()
report["non_core_reference_observed"] = len(observed_reference-set(sets["core_candidates"]))
report["rna_only_references"] = len(set(master.loc[rna & ~protein, "gene_key"]) & observed_reference)
report["protein_only_references"] = len(set(master.loc[protein & ~rna, "gene_key"]) & observed_reference)
for tau_cutoff in [0.985, 0.99, 0.995]:
    for log_cutoff in [4, 5, 6]:
        selected = core & master.tau.ge(other=tau_cutoff) & master.log2_fc_target_vs_max_non_target.ge(
            other=log_cutoff)
        report.setdefault("strict_threshold_sensitivity", []).append({
            "tau": tau_cutoff, "log2_ratio": log_cutoff, "genes": int(selected.sum()),
            "overlap_with_current": int((selected & strict).sum())})
report["status"] = "All audited numerical claims match the frozen processed inputs"
(OUT / "independent_checks.json").write_text(data=json.dumps(report, indent=2)+"\n")
print(json.dumps(report, indent=2))
