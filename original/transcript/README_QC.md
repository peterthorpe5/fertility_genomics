# Quality checks for the earlier transcript workflow

Four scripts under [scripts](scripts/) document the original checks. Each has a corresponding wrapper under [shells](shells/). The [current analysis](../../analysis/README.md#transcript-selection-and-review) uses a fixed set of 371 strict representatives and rebuilds the public evidence for them.

| Script | What to inspect |
| --- | --- |
| [audit_isoform_evidence_integration_consistency.py](scripts/audit_isoform_evidence_integration_consistency.py) | Duplicate keys, unexpected tiers and changes in protein-coding status after a join. |
| [rebuild_strict_integrated_isoform_tables.py](scripts/rebuild_strict_integrated_isoform_tables.py) | The original tier, GENCODE coding annotation and coding sequence requirements. |
| [classify_candidate_isoform_cds_consequences.py](scripts/classify_candidate_isoform_cds_consequences.py) | Which transcript was chosen for comparison and how the annotated coding intervals differ. |
| [map_sperm_proteomics_peptides_to_candidate_isoforms.py](scripts/map_sperm_proteomics_peptides_to_candidate_isoforms.py) | Mapping peptide strings to candidate translations and other translations from the same gene. |

The current [review table](../../supplementary/Transcript_tables/Table_S3_review_with_structure_and_peptides.tsv) contains 198 candidates. For 197 there is a distinct transcript from the same gene to compare with the selected transcript. For *ERICH6B* the comparator was the selected transcript itself, so a structural comparison was unavailable. See [Data S7](../../supplementary/Transcript_tables/README.md) for the complete classification.

The study uses PXD037531 for the peptide measurements. [Data S8](../../supplementary/Comparison_tables/README.md) reports the additional search across all GENCODE v47 protein translations. Identifying a peptide string in a reference sequence does not establish the quality of the original spectral assignment.
