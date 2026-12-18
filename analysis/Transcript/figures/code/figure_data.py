"""Check the fixed manuscript candidate snapshot without rescreening."""

from __future__ import annotations

import json
import logging
from pathlib import Path

import numpy as np
import pandas as pd

LOGGER = logging.getLogger(__name__)
CDS_COLOURS = {
    "cds_partial_overlap_change": "#0072B2",
    "candidate_cds_subset_of_reference": "#009E73",
    "candidate_cds_superset_of_reference": "#E69F00",
}


def load_data(*, directory: Path, model_path: Path) -> tuple[pd.DataFrame, list[dict]]:
    """Read compact figure inputs and validate the audited set definitions.

    Args:
        directory: Folder containing the public candidate figure table.
        model_path: GENCODE v47 exon and coding-block vector geometry.

    Returns:
        Candidate table and recovered gene-model geometry.

    Raises:
        ValueError: If IDs, membership or quantitative fields are inconsistent.
    """
    data = pd.read_csv(
        filepath_or_buffer=directory / "candidate_figure_data.tsv", sep="\t"
    )
    models = json.loads(
        model_path.read_text(encoding="utf-8")
    )
    numeric = [
        "integrated_review_score",
        "target_median_tpm",
        "target_median_isoform_usage",
        "log2_target_vs_max_non_target_isoform_usage",
        "log2_target_vs_max_non_target_gene_tpm",
    ]
    if (
        data["gene_id"].duplicated().any()
        or data["transcript_id_with_version"].duplicated().any()
    ):
        raise ValueError("Candidate and gene identifiers must be unique.")
    if not np.isfinite(data[numeric].to_numpy(dtype=float)).all():
        raise ValueError("Quantitative figure inputs must be finite.")
    if not data["target_median_isoform_usage"].between(left=0, right=1).all():
        raise ValueError(
            "Transcript usage must be a fraction between zero and one."
        )
    if not data["target_median_tpm"].gt(0).all():
        raise ValueError(
            "Logarithmic TPM plots require positive expression values."
        )
    counts = summarise_data(data=data)
    if not (0 < counts["review"] <= len(data) and
            counts["distinguishing_matches"] <= counts["peptide_matches"] <= counts["review"]):
        raise ValueError("Inconsistent public review or peptide counts.")
    if {model["gene"] for model in models} != {
        "NDRG3",
        "NXT2",
        "PPP1CC",
        "PRDX4",
    }:
        raise ValueError(
            "The four source gene-model examples must be present."
        )
    LOGGER.info("Checked manuscript figure inputs: %s", counts)
    return data, models


def summarise_data(*, data: pd.DataFrame) -> dict[str, int]:
    """Calculate exact figure counts from candidate-level records.

    Args:
        data: Fixed candidate snapshot.

    Returns:
        Candidate-set and exploratory match counts.
    """
    return {
        "strict": len(data),
        "review": int(data["review_member"].sum()),
        "distinct_cds": int(
            data["biological_review_class"].eq("cds_changing_candidate").sum()
        ),
        "peptide_matches": int(
            data["n_observed_peptides_mapping_candidate"].gt(0).sum()
        ),
        "distinguishing_matches": int(
            data["n_gene_unique_observed_peptides"].gt(0).sum()
        ),
        "same_cds": int(data.biological_review_class.eq("utr_or_non_coding_exon_change_only").sum()),
        "no_comparator": int(data.biological_review_class.eq("no_distinct_comparator").sum()),
        "partial": int(data.cds_change_class.eq("cds_partial_overlap_change").sum()),
        "subset": int(data.cds_change_class.eq("candidate_cds_subset_of_reference").sum()),
        "superset": int(data.cds_change_class.eq("candidate_cds_superset_of_reference").sum()),
        "rank_one": int(data["target_usage_rank_within_gene"].eq(1).sum()),
        "max_tpm_testis": int(data["target_is_max_tpm_tissue"].eq(1).sum()),
    }
