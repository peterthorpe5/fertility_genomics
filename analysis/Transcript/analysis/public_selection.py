"""Rebuild the public gene evidence and scores for the frozen GTEx transcript screen."""

from __future__ import annotations

import logging
from pathlib import Path

import numpy as np
import pandas as pd

LOGGER = logging.getLogger(__name__)
TX = "transcript_id_with_version"
OT = ["ot_any_small_molecule_tractable", "ot_any_antibody_tractable", "ot_any_protac_tractable"]
LOCAL = ["is_cell_surface_candidate", "is_secreted", "is_membrane"]
WEIGHTS = {
    "in_sperm_rna": 3, "in_public_proteome": 4, "fertility_evidence": 3,
    OT[0]: 4, OT[1]: 3, OT[2]: 3, LOCAL[0]: 3, LOCAL[1]: 2, LOCAL[2]: 2,
    "public_protein_and_ot": 5,
}


def read_tsv(*, path: Path) -> pd.DataFrame:
    """Read a tab-delimited input without changing gene symbols or missing-value codes.

    Args:
        path: Source TSV or gzip-compressed TSV.

    Returns:
        Table of literal strings, including empty strings.
    """
    return pd.read_csv(filepath_or_buffer=path, sep="\t", keep_default_na=False, dtype=str)


def flags(*, values: pd.Series) -> pd.Series:
    """Interpret documented binary evidence; reject unexpected encodings.

    Args:
        values: Boolean or text field. Empty entries carry no positive evidence.

    Returns:
        Boolean series in input order.
    """
    labels = values.fillna("").astype(str).str.strip().str.lower()
    positive = {"true", "1", "1.0"}
    negative = {"false", "0", "0.0", ""}
    if not labels.isin(positive | negative).all():
        raise ValueError(f"Unexpected flag in {values.name}: {set(labels) - positive - negative}")
    return labels.isin(positive)


def transcript_scores(*, frame: pd.DataFrame) -> pd.Series:
    """Check strict criteria and reproduce the published transcript-only scoring weights.

    Args:
        frame: GTEx v11 measurements and GENCODE v47 transcript annotations.

    Returns:
        Four-decimal transcript priority scores.

    Raises:
        ValueError: If a representative is duplicated or fails its strict eligibility rule.
    """
    if frame.empty or frame[TX].duplicated().any() or frame.gene_id.duplicated().any():
        raise ValueError("Expected one strict transcript per gene ID.")
    tpm = pd.to_numeric(frame.target_median_tpm)
    use = pd.to_numeric(frame.target_median_isoform_usage)
    contrast = pd.to_numeric(frame.log2_target_vs_max_non_target_isoform_usage)
    gene_contrast = pd.to_numeric(frame.log2_target_vs_max_non_target_gene_tpm)
    detect = pd.to_numeric(frame.target_fraction_samples_tpm_ge_threshold)
    rank = pd.to_numeric(frame.target_usage_rank_within_gene)
    abundance_rank = pd.to_numeric(frame.target_tpm_rank_within_gene)
    coding = frame.gencode_transcript_type.eq("protein_coding") & pd.to_numeric(
        frame.gencode_cds_length_bp).gt(0)
    eligible = (coding & tpm.ge(1) & use.between(0.25, 1) & contrast.ge(1)
                & gene_contrast.le(1) & detect.between(0.2, 1)
                & flags(values=frame.target_is_max_usage_tissue) & rank.isin([1, 2, 3])
                & abundance_rank.ge(1))
    if not eligible.all():
        raise ValueError(f"Strict criteria failed for {frame.loc[~eligible, TX].tolist()}")
    mane = flags(values=frame.is_mane_select).astype(int)
    basic = flags(values=frame.is_basic).astype(int)
    score = (30 + 20 + 15 + 8 * rank.eq(1) + 4 * (1 - mane) + 2 * basic + mane
             + 12 * contrast.clip(0, 8) / 8 + 12 * use + 10 * np.log2(1 + tpm).clip(0, 8) / 8
             + 7 * detect + 5 * (4 - rank) / 3 + 2 / abundance_rank.clip(1, 99))
    return score.round(4)


def match_public_genes(*, strict: pd.DataFrame, public: pd.DataFrame) -> pd.DataFrame:
    """Resolve symbols then unversioned Ensembl identifiers against the molecular background.

    Args:
        strict: One transcript per gene.
        public: Deduplicated public sperm RNA/proteome union.

    Returns:
        Source rows aligned to the strict index, with match method and key.

    Raises:
        ValueError: If an identifier is ambiguous or two matches disagree.
    """
    if public.gene_key.duplicated().any():
        raise ValueError("Public gene symbols must be unique.")
    symbols = public.set_index("gene_key", drop=False)
    identifiers = public.melt(id_vars="gene_key", value_vars=[
        "gene_id_base", "gene_id", "ensembl_gene_id"], value_name="identifier")
    identifiers["identifier"] = identifiers.identifier.str.split(".").str[0]
    identifiers = identifiers.loc[identifiers.identifier.ne(""), ["identifier", "gene_key"]]
    identifiers = identifiers.drop_duplicates()
    if identifiers.identifier.duplicated().any():
        ambiguous = identifiers.loc[identifiers.identifier.duplicated(False), "identifier"]
        if strict.gene_id.isin(ambiguous).any():
            raise ValueError("Ambiguous public Ensembl ID for a strict candidate.")
        identifiers = identifiers.loc[~identifiers.identifier.isin(ambiguous)]
    by_id = strict.gene_id.map(identifiers.set_index("identifier").gene_key)
    by_symbol = strict.gene_symbol.str.upper().map(symbols.gene_key)
    if (by_id.notna() & by_symbol.notna() & by_id.ne(by_symbol)).any():
        raise ValueError("Public symbol and Ensembl ID identify different source rows.")
    keys = by_symbol.fillna(by_id)
    aligned = symbols.reindex(keys).set_axis(strict.index).copy()
    aligned["public_match"] = np.select([by_symbol.notna(), by_id.notna()],
                                        ["gene_symbol", "ensembl_id"], default="unobserved")
    return aligned


def select_candidates(*, inputs: Path) -> pd.DataFrame:
    """Recalculate public gene flags, eligibility and integrated ranks for every strict transcript.

    Args:
        inputs: Directory containing the six documented public selection tables.

    Returns:
        All strict transcripts with individual evidence fields, scores and selection flags.
    """
    frame = read_tsv(path=inputs / "strict_transcripts.tsv").copy()
    frame["priority_score"] = transcript_scores(frame=frame)
    public = match_public_genes(strict=frame, public=read_tsv(
        path=inputs /"public_sperm_genes.tsv.gz"))
    frame["public_gene_key"] = public.gene_key.fillna("")
    frame["public_match"] = public.public_match
    frame["sperm_tpm"] = pd.to_numeric(public.sperm_tpm_mean, errors="coerce")
    frame["uniprot_acc"] = public.uniprot_acc.fillna("")
    frame["localisation_assessed"] = public.public_match.ne("unobserved")
    for name in ["in_sperm_rna", "in_public_proteome", *LOCAL]:
        frame[name] = flags(values=public[name])
    if (frame.in_sperm_rna != frame.sperm_tpm.gt(0.1)).any():
        raise ValueError("RNA call disagrees with the recorded sperm TPM threshold.")
    genome = read_tsv(path=inputs /"open_targets_strict_genes.tsv").set_index("gene_id")
    if not genome.index.is_unique:
        raise ValueError("Open Targets mapping must be unique by Ensembl gene ID.")
    for name in OT:
        fallback = frame.gene_id.map(genome[name])
        frame[name] = flags(values=public[name].fillna(fallback))
    frame["ot_annotation_recorded"] = flags(values=public.ot_annotation_recorded) | (
        public.public_match.eq("unobserved") &
        frame.gene_id.map(genome.ot_tractability_summary).fillna("").ne(""))
    reference = read_tsv(path=inputs /"reproductive_reference.tsv").set_index("gene_key")
    clinvar = read_tsv(path=inputs /"strict_clinvar_flags.tsv").set_index("gene_id")
    if not reference.index.is_unique or not clinvar.index.is_unique:
        raise ValueError("Reproductive evidence keys must be unique.")
    keys = frame.public_gene_key.where(frame.public_gene_key.ne(""), frame.gene_symbol.str.upper())
    frame["hpo_association"] = flags(values=keys.map(reference.hpo))
    frame["selected_literature"] = flags(values=keys.map(reference.literature))
    frame["clinvar_pathogenic"] = (
        flags(values=public.clinvar_best_pathogenic_present.fillna(
            frame.gene_id.map(clinvar.clinvar_pathogenic)))
        | flags(values=public.clinvar_hc_pathogenic_present.fillna(frame.gene_id.map(clinvar.clinvar_high_review_pathogenic))))
    frame["fertility_evidence"] = frame[["hpo_association",
                                         "clinvar_pathogenic", "selected_literature"]].any(axis=1)
    frame["public_sperm_support"] = frame[["in_sperm_rna", "in_public_proteome"]].any(axis=1)
    frame["targetability_or_accessibility"] = frame[[*OT, *LOCAL]].any(axis=1)
    frame["public_protein_and_ot"] = frame.in_public_proteome & frame[OT].any(axis=1)
    frame["review_member"] = frame.public_sperm_support & frame.targetability_or_accessibility
    frame["gene_evidence_score"] = sum(frame[k].astype(int) * v for k, v in WEIGHTS.items())
    frame["integrated_review_score"] = (frame.priority_score + frame.gene_evidence_score).round(4)
    frame = frame.sort_values(["integrated_review_score", "priority_score", "gene_id", TX],
                              ascending=[False, False, True, True], kind="stable").reset_index(drop=True)
    frame["strict_rank"] = np.arange(1, len(frame) +1)
    frame["review_rank"] = pd.Series(pd.NA, index=frame.index, dtype="Int64")
    frame.loc[frame.review_member, "review_rank"] = np.arange(1, frame.review_member.sum() +1)
    LOGGER.info("Strict %d, public sperm support %d, review %d", len(frame),
                frame.public_sperm_support.sum(), frame.review_member.sum())
    return frame
