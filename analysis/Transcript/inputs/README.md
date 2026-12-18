# Public data used in the transcript analysis

Versioned Ensembl transcript IDs connect the GTEx, interval and peptide tables. The stable Ensembl gene ID identifies each strict representative. Input tables preserve the release used in the paper.

| File | Source and interpretation |
| --- | --- |
| `strict_transcripts.tsv` | GTEx v11 tissue medians, detection, usage, ranks and contrasts, with GENCODE v47 transcript labels, coordinates and annotation tags for the 371 strict representatives. Only upstream measurements are supplied. |
| `screen_tiers.tsv` | Counts retained at the original GTEx/GENCODE screening stage, before sperm or target evidence was added. One representative was selected per Ensembl gene ID. |
| `public_sperm_genes.tsv.gz` | Named fields from the companion public master for 8,171 genes. The sperm RNA library is GSM987942 in GSE40181. The sperm protein source is PXD037531. The table also contains the corrected UniProt localisation indicators, Open Targets modality flags and ClinVar annotations used for observed genes. |
| `open_targets_strict_genes.tsv` | Open Targets modality flags and the underlying summary from the companion genomic background, matched to strict candidates by stable Ensembl gene ID. These records provide the fallback for genes outside the public sperm master. |
| `reproductive_reference.tsv` | Companion HPO, selected ClinVar and published-literature reference membership. The expression study uses HPO and literature membership plus the separate pathogenic/likely pathogenic ClinVar call for its score. |
| `strict_clinvar_flags.tsv` | Pathogenic/likely pathogenic and higher-review ClinVar flags recorded for the strict loci. These public annotations are used when the companion sperm master has no row for a gene. |
| `gencode_interval_measurements.tsv` | Candidate and same-gene comparator IDs and genomic exon/CDS interval lengths from the GENCODE v47 comparison, restricted to the independently selected public review genes. The original selected comparator is retained even when it is the candidate itself. |
| `gencode_protein_lookup.tsv` | GENCODE v47 protein identifiers and translation availability for every public review candidate, including candidates with no matching peptide. |
| `pxd037531_peptide_matches.tsv.gz` | Public PXD037531 MaxQuant peptide strings previously matched exactly to candidate translations, with the list of same-gene translations containing each string. Includes only public review members. |
| `GRCh38_primary_chromosome_lengths.tsv` | Primary chromosome sizes from UCSC hg38, used for the circular plot and aligned chromosome tracks. |
| `gene_model_geometry.json` | GENCODE v47 exon and coding-block drawing coordinates for NDRG3, NXT2, PPP1CC and PRDX4, retained from the study’s vector models. |
| `figure_theme.pptx` | Blank PowerPoint theme used for editable exports. |

The GTEx inputs were `GTEx_Analysis_2025-08-22_v11_RSEMv1.3.3_transcripts_tpm.txt.gz`, `GTEx_Analysis_2025-08-22_v11_RNASeQCv2.4.3_gene_tpm.gct.gz` and `GTEx_Analysis_v11_Annotations_SampleAttributesDS.txt`. GENCODE inputs were `gencode.v47.primary_assembly.annotation.gtf.gz` and `gencode.v47.pc_translations.fa.gz`. [GTEx downloads](https://www.gtexportal.org/home/downloads/adult-gtex/overview) · [GENCODE human release 47](https://www.gencodegenes.org/human/release_47.html)

The sperm RNA series and donor library are identified separately so the expression measurements can be traced to the sample actually used. The public proteome and the deposited search outputs are from Greither et al. (2023). [GSE40181](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE40181) · [GSM987942 / SRX178610](https://www.ncbi.nlm.nih.gov/sra/SRX178610) · [PXD037531](https://www.ebi.ac.uk/pride/archive/projects/PXD037531) · [Greither et al.](https://doi.org/10.1111/andr.13431)

Open Targets, UniProt, HPO and ClinVar flags are the frozen, gene-level annotations used by the companion public study. Upstream genomic coordinates use GRCh38.p14. [Open Targets](https://platform.opentargets.org/) · [UniProt](https://www.uniprot.org/) · [HPO](https://hpo.jax.org/) · [ClinVar](https://www.ncbi.nlm.nih.gov/clinvar/) · [UCSC chromosome sizes](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.chrom.sizes)
