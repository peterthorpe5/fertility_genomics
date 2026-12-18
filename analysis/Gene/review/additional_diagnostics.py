"""Read-only diagnostics of modality evidence and alternative chromosome backgrounds."""

import argparse
import json
import logging
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control, fisher_exact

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
universe = pd.read_csv(filepath_or_buffer=BASE / "inputs/genomic_universe.tsv.gz",
                       sep="\t", low_memory=False)
universe["gene_key"] = universe.gene_key.astype(str).str.strip().str.upper()
sets = json.loads((BASE / "results/gene_sets.json").read_text())
report = {}
for label, mask in [("tractable", master.in_tractable_candidates),
                     ("additional", master.in_additional_candidates)]:
    selected = master.loc[mask]
    annotations = selected.merge(right=universe[["gene_id", "ot_tractability_summary"]],
                                  on="gene_id", how="left", validate="many_to_one")
    positives = {}
    for value in annotations.ot_tractability_summary.dropna():
        for item in value.split("|"):
            fields = item.split(":")
            if len(fields) >= 3 and fields[-1].lower() in {"true", "1", "yes", "t", "y"}:
                key = ":".join(fields[:-1])
                positives[key] = positives.get(key, 0)+1
    report[label+"_positive_tractability_records"] = positives
    antibody = selected.ot_any_antibody_tractable.astype(bool)
    report[label+"_antibody_and_surface"] = int((antibody & selected.is_cell_surface_candidate).sum())
    report[label+"_antibody_and_secreted"] = int((antibody & selected.is_secreted).sum())

for cutoff in [0.1, 0.5, 1.0]:
    core = (master.sperm_tpm_mean.gt(other=cutoff) & master.public_prot_present_any
            & master.testis_dominant)
    strict = (core & master.tau.ge(other=0.99)
              & master.log2_fc_target_vs_max_non_target.ge(other=5))
    report.setdefault("rna_cutoff_sensitivity", []).append({
        "rna_tpm_above": cutoff, "core": int(core.sum()), "strict": int(strict.sum())})

rows = []
for background_name, background in [("all_gencode", universe),
                                    ("public_observed", universe.loc[
                                        universe.gene_key.isin(values=master.gene_key)])]:
    for key in ["public_proteome", "sperm_rna", "testis_enriched_rna", "strict_candidates",
                "tractable_candidates", "clinvar_high_confidence",
                "clinvar_high_confidence_pathogenic"]:
        selected = background.gene_key.isin(values=sets[key])
        for chromosome in [str(value) for value in range(1, 23)]+["X", "Y"]:
            on = background.Chromosome.astype(str).str.replace(
                pat="chr", repl="", regex=False).eq(other=chromosome)
            result = fisher_exact(table=[
                [int((selected & on).sum()), int((selected & ~on).sum())],
                [int((~selected & on).sum()), int((~selected & ~on).sum())]],
                alternative="two-sided")
            rows.append({"background": background_name, "set_id": key, "chromosome": chromosome,
                         "odds_ratio": result.statistic, "p_value": result.pvalue})
frame = pd.DataFrame(data=rows)
frame["diagnostic_q_168_per_background"] = frame.groupby(by="background").p_value.transform(
    func=lambda values: false_discovery_control(ps=values.to_numpy()))
original = pd.read_csv(filepath_or_buffer=BASE / "results/chromosome_tests.tsv", sep="\t")
assert np.allclose(a=frame.loc[frame.background.eq(other="all_gencode"),
                              "diagnostic_q_168_per_background"],
                    b=original.bh_q_all_168, rtol=1e-10, atol=1e-30)
report["chromosome_background_diagnostic"] = frame.loc[
    frame.set_id.isin(values=["strict_candidates", "tractable_candidates"])
    & frame.diagnostic_q_168_per_background.lt(other=0.05)].to_dict(orient="records")
spacing = pd.read_csv(filepath_or_buffer=BASE / "results/genomic_randomisation.tsv", sep="\t")
spacing = spacing.loc[spacing.test_family.eq(other="primary_median_spacing_5")].copy()
spacing["percent_shorter_than_null_median"] = 100*(1-spacing.observed/spacing.null_median)
report["spacing_effect_sizes"] = spacing[["set_id", "percent_shorter_than_null_median"]].to_dict(
    orient="records")
(OUT / "additional_diagnostics.json").write_text(
    data=json.dumps(report, indent=2)+"\n")
print(json.dumps(report, indent=2))
