# Sources and scope of the comparison

The subdirectory `inputs` contains all measurements needed for an offline run of `analyse.py`. Gzip files are tab-separated. The included SHA256SUMS manifest is checked before analysis. The original file digests, including the large files from which smaller snapshots were extracted, are recorded in `inputs/sources.tsv`.

* `genes.tsv.gz` is a column subset of `../Gene/results/public_genes_master.tsv.gz`. Protein detections derive exclusively from [PXD037531](https://www.ebi.ac.uk/pride/archive/projects/PXD037531). Sperm RNA comes from the [NCBI-generated TPM matrix](https://www.ncbi.nlm.nih.gov/geo/info/rnaseqcounts.html) for [GSE40181](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE40181). Only GSM987942 is present in that matrix.
* `transcripts.tsv` and `review.tsv` contain the required fields from the public transcript analysis T1 and T3. The stable gene ID drives the match. The unversioned transcript ID is used only with its parent gene.
* `medians.tsv.gz` is the matched subset of the 68-category tissue median matrix supplied by the authors, derived from [GTEx v11](https://www.gtexportal.org/home/downloads/adult-gtex/overview). TPM in the gene matrix and the sum of transcript estimates are different quantities. The latter is summed within a sample before taking a tissue median.
* `hpa_tpm.tsv.gz` contains all available transcripts of the selected genes from [Human Protein Atlas v26.0](https://www.proteinatlas.org/humanproteome/tissue/data#hpa_tissue_samples_rna), HPA tissue sample series only. `samples.tsv` identifies the 186 columns and their 40 tissue groups. Sources are [transcript RNA](https://www.proteinatlas.org/download/tsv/transcript_rna_tissue.tsv.zip) and [HPA sample descriptions](https://www.proteinatlas.org/download/tsv/rna_tissue_hpa_samples.tsv.zip). Adapted with attribution under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The files have been subset and per-sample fractions and tissue summaries calculated. See [Uhlén et al.](https://doi.org/10.1126/science.1260419). The data provider has not endorsed this application.
* `models43.tsv` and `models47.tsv` are exon signatures extracted from GENCODE primary assembly GTF files. See [release 43](https://www.gencodegenes.org/human/release_43.html) and [release 47](https://www.gencodegenes.org/human/release_47.html). `chromosomes.tsv` supplies the 24 primary chromosome lengths used in the study.
* `reference/gencode.v47.pc_translations.fa.gz` is the public [GENCODE v47 protein file](https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_47/gencode.v47.pc_translations.fa.gz). The 16 strings originate in transcript table T8. Protein mappings refer to this release. No spectral confidence is inferred.
* `reference/NM_001282162.1.gb` and `reference/NM_001282162.2.gb` are [archived](https://www.ncbi.nlm.nih.gov/nuccore/NM_001282162.1) and [updated](https://www.ncbi.nlm.nih.gov/nuccore/NM_001282162.2) RefSeq records for CAPZB variant 4. Both encode NP_001269091.1. See [Soda et al. 2017](https://doi.org/10.1093/humrep/dew353). Other protein identifiers and sources are recorded under `../Sequence_check/data/sources.tsv`.

## Optional re-extraction

For re-extraction only, place copies of `public_genes_master.tsv.gz`, `Table_S1_strict_candidates.tsv`, `Table_S3_review_with_structure_and_peptides.tsv` and the authors’ original `gtex_v11_tissue_medians.tsv.zip` in a fresh folder. Then run the following commands from Comparison.

```bash
python3 prepare.py --source /path/to/source --output prepared --fetch
python3 analyse.py --inputs prepared --output recomputed
```

The complete project-wide GTEx median archive is unnecessary for ordinary use and is not redistributed here. The script checks byte hashes and will stop if a live HPA download has changed. The included snapshot preserves the data needed to rerun the paper. Always use a new directory for the re-extraction.

