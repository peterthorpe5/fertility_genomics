> **Earlier workflow.** These instructions describe the original project layout. See the [combined study](../../README.md) for current results and the [archive guide](../README.md) for paths.

# Sperm genomics

We identified **770 genes** with both RNA and protein evidence in human sperm and their highest median expression in the testis. The **Target explorer** lets you examine the evidence for each gene and rank candidates for studies of male infertility or non-hormonal contraception.

**[Download Sperm_Genomics.html](./Sperm_Genomics.html)** and open the saved file in a browser on macOS, Windows or Linux. It works offline. You only need the HTML file.

If GitHub displays a preview, open the [file page](./Sperm_Genomics.html) and select **Download raw file**.

## Explore a gene

1. In **Genes**, start with the 770 **Core candidates** or choose **All sperm genes** to search all 8,171 genes.
2. Search for a gene symbol such as `CATSPERZ`. Select a point or a row, then choose **View all 68 tissues** to see its expression profile. **Evidence** shows the annotations and **Score breakdown** shows how each contributed to the ranking.
3. Use **Filters** to set a minimum testis expression or tissue specificity, or choose a sperm RNA cut-off. **Heatmap** compares the first ten matching genes in the current table order.
4. Select **Export Excel** to save all matching rows, including those on other pages. The workbook contains the ranking, your settings, the points awarded for each component and the expression measurements.

**Filters change which rows you see and export. The sliders change the ranking.** Ranks always refer to the full candidate set you selected.

## How much should protein localisation count?

A researcher looking for an antibody that binds to intact sperm might prioritise proteins exposed on the cell surface. Someone studying intracellular enzymes involved in sperm motility might give more weight to tissue specificity.

**A transmembrane annotation is optional.** Of the 770 core genes, 115 encode proteins with an explicit UniProt transmembrane (TM) feature. The broader membrane annotation covers 264, including those 115. Neither annotation alone establishes that an antibody can reach the protein on an intact sperm cell.

To see how these choices affect the ranking, start with **Genes → Core candidates** and clear any filters.

- Switch off **Use localisation** and choose **Rank changes** above the plot. All 770 genes remain in the comparison. Removing location points changes 283 scores, and 13 of the original top 20 genes remain in the top 20. Protein class and Open Targets weights still apply.
- To use an explicit TM feature as the only evidence of localisation, switch localisation back on. Set **Cell surface**, **Secreted** and **Membrane** to zero, then increase **Extra points for a TM feature**. This extra weight starts at zero.
- Select **Reset** to restore the study weights. A positive **Rank gain** means the gene moved closer to first place. Tied gene scores are ordered by gene symbol.

## How the gene sets were defined

The public sperm RNA and protein datasets contained 4,306 and 5,893 genes respectively. They shared 2,028 genes, giving 8,171 distinct genes in total. **All sperm protein detections and peptide evidence in the two studies and the explorer come from the public proteome [PXD037531](https://www.ebi.ac.uk/pride/archive/projects/PXD037531).**

| Gene set | Genes | Selection criteria |
| --- | ---: | --- |
| Core candidates | 770 | Both RNA and protein detected in sperm, with the highest median tissue expression in the testis |
| Strict candidates | 199 | Core genes with tissue specificity (τ) ≥ 0.99 and a log₂ ratio of testis expression to the highest other tissue ≥ 5 |
| Tractable candidates | 609 | Core genes with an Open Targets flag for small molecules, antibodies or targeted protein degradation |
| Strict and tractable | 106 | Genes meeting both criteria |
| Testis-enriched RNA | 901 | Sperm RNA detected, highest expression in testis, τ ≥ 0.95 and median testis expression ≥ 5 TPM, regardless of protein detection |
| Additional candidates | 90 | Genes meeting the strict, tractable and testis-enriched RNA criteria that fell outside the reproductive reference |

The reproductive reference combines the Human Phenotype Ontology (HPO), ClinVar and selected publications. We used it to assess how often the candidate sets recovered known reproductive associations. Some genes outside the reference already have published evidence of a role in reproduction.

### Expression data

- **[GTEx v11](https://www.gtexportal.org/home/downloads/adult-gtex/overview)** supplies the median gene expression values for all 68 tissue categories. Higher values of τ indicate expression concentrated in fewer tissues.
- **[GSE40181](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE40181)** supplies the processed sperm RNA measurements from a single donor library, [GSM987942](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM987942). We counted RNA as detected when its abundance exceeded 0.1 transcripts per million (TPM). Within the core set, 304 genes exceed 0.5 TPM and 177 exceed 1 TPM.

### Transcript view

A gene expressed in several tissues may produce a different mix of transcripts in the testis. The **Transcripts** view contains 371 testis-preferred protein-coding transcripts, one per gene. Of these genes, 207 had sperm RNA or protein evidence and 198 also had a qualifying tractability or localisation annotation.

Choose **Any sperm evidence** and switch off **Use localisation** to explore all 207 without using localisation to select or rank them. Transcript usage is the fraction of a gene's RNA accounted for by that transcript. The transcript view shows the leading tissues and testis for each measure. Sperm detection of the parent gene alone cannot tell us which protein isoform is present.

## Data, code and reproducibility

| Where to look | What you will find |
| --- | --- |
| [Gene table](./sperm-targets/data/genes.tsv) · [Transcript table](./sperm-targets/data/transcripts.tsv) | Measurements, annotations, candidate membership and original scores |
| [Gene expression matrix](./sperm-targets/data/gene_medians.tsv.gz) · [Source checksums](./sperm-targets/data/sources.tsv) | Gene medians by tissue and SHA-256 checksums of the study inputs |
| [Explorer guide](./sperm-targets/README.md) · [Scoring code](./sperm-targets/src/model.js) · [Tests](./sperm-targets/tests/) | Full scoring rules, tie handling, build instructions and checks against the study results |
| [RNA analysis](./RNAseq/) · [Phenotype and variant analysis](./find_male_phenotypic_disease/) · [Genomic analysis](./Genomic_interogation/) · [Figures](./figures/) | Earlier project scripts retained for reference |

To reproduce the gene-level paper's full analyses and figures, use the accompanying **version 2.0.0 reproducibility package**. The earlier project scripts have different inputs and defaults. The commands below rebuild the explorer from the supplied study tables.

### Rebuild and test the explorer

From the repository root, use Python 3.10 or later for the build and Python tests. The JavaScript tests use Node.js 20 or later. Neither step requires additional packages.

```sh
cd sperm-targets
python3 build.py
python3 -m unittest discover -s tests -v
node --test tests/model.test.cjs
```

The build writes `sperm-targets/index.html`. After checking a new build, copy it to `Sperm_Genomics.html` in the repository root to update the standalone download.

## Licence

See the [MIT licence](./LICENSE) for the code and the [SIL Open Font Licence](./sperm-targets/assets/OFL.txt) for DM Sans. The source datasets retain their respective terms of use.
