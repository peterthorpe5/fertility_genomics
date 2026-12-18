# Supplementary Data S7. Transcript tables

Tables T1 to T13 correspond to the original filenames Table_S1 to Table_S13. Use the number following the S to locate each table. These names are local to the transcript archive and separate from the main supplementary figures and the eight data files.

The TSV files open in Excel, R or Python. Columns are tab-delimited. The versioned Ensembl transcript ID is the join key across the candidate, interval and peptide tables. Rankings start at one.

| Table | Rows | What it contains |
| --- | ---: | --- |
| S1 | 371 | Full strict tier with expression measurements, evidence flags, component scores, ranks and public review membership. |
| S2 | 198 | Candidates that pass both public review requirements, in rank order. |
| S3 | 198 | The ranked review set with comparator, structural class and peptide counts. |
| S4 | 198 | Candidate and comparator identifiers, coding and exon interval measurements and a flag identifying distinct comparators. |
| S5 | 159 | Review candidates with different annotated coding intervals from a distinct same-gene transcript. |
| S6 | 198 | Translation availability and numbers of matching and within-gene distinguishing peptide strings per candidate, including zeroes. |
| S7 | 1,857 | One row per candidate and matching deposited peptide string. |
| S8 | 16 | Matching peptide strings that distinguish eight candidates from all other annotated translations of their respective genes. Some strings overlap or are nested. |
| S9 | 371 | Public RNA, protein, tractability and localisation calls and the two selection requirements for each strict candidate. |
| S10 | 4 | Strict and review membership for the four gene symbols designated in the original targeted screen. |
| S11 | 50 | Highest-ranked strict candidates, including their scores and rank. |
| S12 | 20 | Four original screening-tier totals and the selection, structural and peptide counts used in the manuscript. |
| S13 | 20 | The highest-ranked candidates with different coding intervals, in the order shown in Supplementary Fig. S12. |

## Reading the evidence

- `target_median_tpm` is median transcript TPM across testis samples. `target_median_isoform_usage` is the median of each sample’s transcript share within its gene. The log₂ contrast compares testis usage with its largest median in the other examined tissues.
- `public_sperm_support` requires public sperm RNA above 0.1 TPM or a public PXD037531 protein call. `targetability_or_accessibility` requires at least one explicit Open Targets modality or corrected protein localisation flag. `review_member` requires both. In the review set, 54 genes had RNA only, 66 protein only and 78 both.
- `localisation_assessed` shows whether a gene could be checked in the public sperm master. An unassessed localisation field earns zero points. An empty review rank means the gene was outside the 198 selected for review.
- `priority_score` uses transcript and annotation features. `gene_evidence_score` uses the individual public gene indicators. `integrated_review_score` is their sum. Table S13 is drawn from genes with a distinct comparator and a coding-interval difference. The peptide counts contribute no points to the rank.
- In S4, `final_reference_transcript_id` identifies the comparator after the fallback rule. ERICH6B returned the candidate itself. Its between-transcript difference and overlap estimates are blank, and its `distinct_comparator` flag is false. The 197 valid comparisons comprise 159 coding-interval differences and 38 exon or UTR differences with identical coding intervals.
- S6–S8 count matches to reported peptide sequences. `peptide_unique_within_gene` compares a peptide with the other annotated translations of the same gene in GENCODE v47. A zero indicates no matching deposited sequence. The 16 distinguishing candidate–peptide records span eight genes and can include overlapping sequences.
- `figure_data/` contains the 371-row plotting table, the 371 transcript midpoints used in Supplementary Fig. S10, and counts for each of the 24 plotted chromosomes. Structural and peptide fields are blank outside the review set. The circular rings show nested memberships. Each transcript appears once on the chromosome tracks below them.

`summary.json` gives the principal counts, the 20 ranked coding-interval candidates and the eight genes with within-gene distinguishing sequence matches.
