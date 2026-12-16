#!/usr/bin/env bash
set -euo pipefail

BASE_DIR="${HOME}/data/2026_sperm_Gates"
RESULTS_DIR="${BASE_DIR}/results/testis_tau0.95_testisTPM5_presentTPM5_spermTPM0.1"
WORKBOOK="${BASE_DIR}/results/FULL_SUMMARY/SUMMARY_fertility_evidence_gene_lists_only.xlsx"
BACKGROUND_FILE="${BASE_DIR}/genome_resources/gene_context_features_universe.tsv"
OUT_DIR="${BASE_DIR}/results/FULL_SUMMARY/tissue_coexpression_enrichment"

python tissue_coexpression_enrichment.py \
  --tissue_matrix_tsv "${RESULTS_DIR}/01_gtex_specificity/gtex_v11_tissue_medians.tsv" \
  --matrix_gene_column "gene_name" \
  --gene_list_workbook "${WORKBOOK}" \
  --gene_list_sheet "Gene_Lists" \
  --gene_sets Testis_high_confidence_final Sperm_RNAseq_present Strict_final_GOI_insperm druggable_targets \
  --background_file "${BACKGROUND_FILE}" \
  --background_column "gene_name" \
  --exclude_tissues Testis \
  --expression_threshold 1 \
  --permutations 5000 \
  --random_seed 42 \
  --make_figures \
  --out_dir "${OUT_DIR}"



# on laptop as cluster is down:


python /Users/PThorpe001/github_repos/PT_fertility_genomics/tissue_enrichment/tissue_coexpression_enrichment_v2.py \
  --tissue_matrix_tsv /Users/PThorpe001/Library/CloudStorage/OneDrive-UniversityofDundee/2026_Gates_sperm_genomics/results/01_gtex_specificity/gtex_v11_tissue_medians_gene_symbols_renamed.tsv \
  --matrix_gene_column gene_name \
  --gene_list_workbook /Users/PThorpe001/Library/CloudStorage/OneDrive-UniversityofDundee/2026_Gates_sperm_genomics/results/FULL_SUMMARY/SUMMARY_fertility_evidence_gene_lists_only.xlsx \
  --gene_list_sheet Gene_Lists \
  --gene_sets Testis_high_confidence_final Sperm_RNAseq_present Strict_final_GOI_insperm druggable_targets \
  --background_file /Users/PThorpe001/Library/CloudStorage/OneDrive-UniversityofDundee/2026_Gates_sperm_genomics/genome_resources/gene_context_features_universe.tsv \
  --background_column gene_name \
  --exclude_gene_symbol_regex '^(MIR|MIRLET|SNORD|SNORA|SCARNA|RNU|RN7SL|Y_RNA|LINC|LOC)' \
  --exclude_tissues Testis \
  --expression_threshold 1 \
  --permutations 5000 \
  --random_seed 42 \
  --make_figures \
  --out_dir /Users/PThorpe001/Library/CloudStorage/OneDrive-UniversityofDundee/2026_Gates_sperm_genomics/results/tissue_coexpression_enrichment_clean



python /Users/PThorpe001/github_repos/PT_fertility_genomics/tissue_enrichment/collapse_tissue_matrix_to_unique_symbols.py \
  --input_tsv /Users/PThorpe001/Library/CloudStorage/OneDrive-UniversityofDundee/2026_Gates_sperm_genomics/results/01_gtex_specificity/gtex_v11_tissue_medians_gene_symbols_renamed.tsv \
  --gene_column gene_name \
  --output_tsv /Users/PThorpe001/Library/CloudStorage/OneDrive-UniversityofDundee/2026_Gates_sperm_genomics/results/01_gtex_specificity/gtex_v11_tissue_medians_gene_symbols_unique.tsv \
  --summary_tsv /Users/PThorpe001/Library/CloudStorage/OneDrive-UniversityofDundee/2026_Gates_sperm_genomics/results/01_gtex_specificity/gtex_v11_tissue_medians_gene_symbols_unique_summary.tsv \
  --duplicates_tsv /Users/PThorpe001/Library/CloudStorage/OneDrive-UniversityofDundee/2026_Gates_sperm_genomics/results/01_gtex_specificity/gtex_v11_tissue_medians_gene_symbols_duplicate_rows.tsv \
  --aggregation max \
  --drop_blank_gene_symbols \
  --exclude_gene_symbol_regex '^(MIR|MIRLET|SNORD|SNORA|SCARNA|RNU|RN7SL|Y_RNA|LINC|LOC)'



python /Users/PThorpe001/github_repos/PT_fertility_genomics/tissue_enrichment/tissue_coexpression_enrichment_v2.py \
  --tissue_matrix_tsv /Users/PThorpe001/Library/CloudStorage/OneDrive-UniversityofDundee/2026_Gates_sperm_genomics/results/01_gtex_specificity/gtex_v11_tissue_medians_gene_symbols_unique.tsv \
  --matrix_gene_column gene_name \
  --gene_list_workbook /Users/PThorpe001/Library/CloudStorage/OneDrive-UniversityofDundee/2026_Gates_sperm_genomics/results/FULL_SUMMARY/SUMMARY_fertility_evidence_gene_lists_only.xlsx \
  --gene_list_sheet Gene_Lists \
  --gene_sets Testis_high_confidence_final Sperm_RNAseq_present Strict_final_GOI_insperm druggable_targets \
  --background_file /Users/PThorpe001/Library/CloudStorage/OneDrive-UniversityofDundee/2026_Gates_sperm_genomics/genome_resources/gene_context_features_universe.tsv \
  --background_column gene_name \
  --exclude_tissues Testis \
  --expression_threshold 1 \
  --permutations 5000 \
  --random_seed 42 \
  --make_figures \
  --out_dir /Users/PThorpe001/Library/CloudStorage/OneDrive-UniversityofDundee/2026_Gates_sperm_genomics/results/tissue_coexpression_enrichment_unique


  