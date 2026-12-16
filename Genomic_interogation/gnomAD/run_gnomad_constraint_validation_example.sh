

#!/usr/bin/env bash
set -euo pipefail

GNOMAD_DIR="${HOME}/data/2026_sperm_Gates/gnomAD"
WORKBOOK="SUMMARY_fertility_evidence_gene_lists_only.xlsx"
OUT_DIR="gnomad_validation_results"

# Replace this with your manuscript background universe file.
# One gene symbol per line is simplest.
BACKGROUND_FILE="gene_context_features_universe.tsv"
BACKGROUND_COLUMN="gene_name"

python gnomad_constraint_validation.py \
  --gnomad_constraint "${GNOMAD_DIR}/gnomad.v4.1.1.constraint_metrics.tsv.bgz" \
  --gene_list_workbook "${WORKBOOK}" \
  --gene_list_sheet "Gene_Lists" \
  --gene_sets Strict_final_GOI_insperm druggable_targets Proteomics_any_source_present Sperm_RNAseq_present Testis_high_confidence_final \
  --background_file "${BACKGROUND_FILE}" \
  --background_column "${BACKGROUND_COLUMN}" \
  --gnomad_loeuf_column "lof.oe_ci.upper" \
  --constraint_mode loeuf_cutoff \
  --loeuf_max 0.45 \
  --percentile_file "${GNOMAD_DIR}/gnomad.v4.1.1.loeuf_percentile_thresholds.tsv" \
  --write_per_set_overlap_files \
  --make_figure \
  --out_dir "${OUT_DIR}"