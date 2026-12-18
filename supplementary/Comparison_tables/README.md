# Supplementary Data S8. Direct comparison, tissue check and peptide searches

Read the TSVs as tab-separated UTF-8 data. Import gene symbols as text. The three larger files are gzip-compressed TSVs. Each fraction is on a 0–1 scale, not a percentage. Abundance is in transcripts per million (TPM). Empty fields usually indicate no comparable record or no assessment. They differ from a measured zero.

## Start with the question of interest

| Question | File | Rows or interpretation |
| --- | --- | --- |
| Which transcripts passed the tissue rules twice in genes peaking elsewhere by both GTEx estimates? | replicated_usage_21.tsv | 21, in gene symbol order |
| Which genes in the transcript panel were detected by both sperm assays and absent from the core? | outside_core.tsv | 65 |
| For how many of these did both gene estimates peak elsewhere? | concordant_49.tsv | 49 |
| Which of the 79 genes with both sperm signals changed sides depending on the gene measure? | discordant_dual.tsv | 19 |
| What about the whole coding panel? | candidates.tsv | 371, one row per Ensembl gene |
| What changes with the RNA cut-off? | sensitivity.tsv | Three strict greater-than thresholds |
| How many transcript criteria were met in HPA? | external_check.tsv | Denominators for stable IDs and matching exon boundaries |
| What was measured in the separate tissue series? | hpa_profiles.tsv.gz | 367 transcripts × 40 tissues |
| Which alternative transcripts account for the RNA at each locus in Figure 6 and the app? | hpa_isoform_usage.tsv.gz | 3,827 transcript forms in 367 genes × 40 tissues, giving 153,080 rows |
| Which genes were used for the gene screen? | gene_screen.tsv.gz | 8,171 |
| What did the whole-reference peptide search find? | peptide_check.tsv | 16 reported sequences, exact and leucine/isoleucine-equivalent matching |
| Do the three highlighted GENCODE sequences match the named RefSeq proteins? | model_checks.tsv | 3 human comparisons |
| What about the mouse studies? | identity.tsv, peptide_locations.tsv, peptide_conservation.tsv | Global identities, peptide positions and mouse segments. Full sequences and alignments accompany the code. |

## Candidate columns

* `gene_id`, `symbol` and `transcript` identify the selected record. Use stable gene identifiers and retain transcript version suffixes for the sequence analyses.
* `gtex_transcript_tpm`, `gtex_share` and `gtex_other_share` describe the chosen transcript. The last field is the largest non-testis tissue median share.
* `gtex_testis`, `gtex_other`, `gtex_other_name`, `gtex_ratio` and `gtex_top` use the GTEx gene matrix. `gtex_le_twofold` asks whether that matrix would retain the selected gene under the original twofold ceiling. `sum_testis`, `sum_other` and `sum_top` describe the alternative estimate based on summed transcript TPM. `comparison` gives their agreement.
* `sperm_tpm`, `pxd037531` and `rna` record the two public assays. `dual` requires both at >0.1 TPM. `in_core` also requires testis to rank first by the gene matrix. `missed` means dual and outside the core. `concordant_missed` also requires a peak outside testis by the summed estimate.
* `reviewed` is the wider selection using either sperm assay and protein features. `cds_class` describes genomic intervals. `peptides` and `within_gene_peptides` count distinct matching sequences and the subset distinguishing one translation within its gene.
* `gene43`, `transcript43`, `chromosome`, `strand` and `identical_exons` support the comparison of GENCODE versions. `hpa_matched` requires matching stable IDs. The expression fields use HPA samples only. `hpa_n_transcripts` counts available transcripts in the denominator. `hpa_rank` refers to median within-gene share in testis, and `hpa_testis_detected_ge1` counts testis samples at ≥1 TPM.
* `hpa_testis_has_max_share`, `hpa_twofold` and `hpa_pass` describe successively more restrictive criteria. `hpa_pass_without_singletons` repeats all four criteria without the two tissues that have only one sample.

The HPA tissue measurements come from the [Human Protein Atlas v26.0](https://www.proteinatlas.org/humanproteome/tissue/data#hpa_tissue_samples_rna), adapted by subsetting, calculating transcript fractions and summarising by tissue under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The other sources are GTEx v11, GSE40181 sample GSM987942, PRIDE PXD037531, GENCODE human v43 and v47, and the cited RefSeq records. See Supplementary Methods for definitions and the primary article for source citations.

## Figure 6 source data

In hpa_isoform_usage.tsv.gz, hpa_transcript_id is the unversioned HPA identifier. The study choice appears in selected_v47_transcript. The is_selected flag marks the corresponding stable transcript within that gene. The table contains all available forms for genes with an HPA match. Their median shares need not sum to one. In CAPZB, compare ENST00000433834 with ENST00000264202 in testis and thymus. The script Explorer/usage_table.py under the analysis code regenerates the table. See candidates.tsv for the v43/v47 boundary check.
