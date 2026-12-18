#!/usr/bin/env bash
#$ -cwd
#$ -j y
#$ -jc long
#$ -mods l_hard mfree 16G
#$ -adds l_hard h_vmem 16G
#$ -N genes_ot
set -euo pipefail

WORKDIR="/home/pthorpe001/data/2026_sperm_Gates_transcript_level"
SCRIPT_DIR="${WORKDIR}/PT_fertility_genomics_transcript/scripts"
EVIDENCE_DIR="${WORKDIR}/gene_level_evidence"
LOG_DIR="${WORKDIR}/results/06_gene_master_open_targets_annotation/logs"

mkdir -p "${EVIDENCE_DIR}" "${LOG_DIR}"

python "${SCRIPT_DIR}/annotate_genes_master_with_open_targets.py" \
  --input_xlsx "${EVIDENCE_DIR}/SUMMARY_fertility_evidence.biochem.xlsx" \
  --tractability_tsv_zip "${EVIDENCE_DIR}/gene_context_features_universe_plus_tractability.tsv.zip" \
  --output_xlsx "${EVIDENCE_DIR}/SUMMARY_fertility_evidence.biochem.with_open_targets.xlsx" \
  --log_path "${LOG_DIR}/annotate_genes_master_with_open_targets.log" \
  --log_level "INFO"
