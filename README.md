# Fertility genomics

**[Open the Sperm multi-omics explorer](https://peterthorpe5.github.io/fertility_genomics/)** · [Download the offline explorer (ZIP, 5.9 MB)](https://github.com/peterthorpe5/fertility_genomics/raw/refs/heads/main/Fertility_explorer.zip)

A gene can be active in many tissues while one of its transcripts is used preferentially in the testis. Which candidates would we miss if we looked only at total gene expression? This repository brings together the gene and transcript screens, the comparison between them and an independent check using tissue RNA sequencing from the Human Protein Atlas.

## Open the explorer

The explorer runs in your browser without registration or installation. Start with **Genes** to see where a gene is expressed, or **Transcripts** to compare the forms of RNA it produces. Adjust the score weights to suit your experiment and export your shortlist to Excel.

### Offline use

1. Save the ZIP file. It contains a single file named `index.html`, with the data for both the gene and transcript analyses.
2. On a **Mac**, double-click the ZIP if Safari has not already unpacked it. On **Windows**, right-click the ZIP and choose **Extract All**. On **Linux**, choose **Extract Here**.
3. Open the extracted `index.html` in a current web browser. You should see **Sperm multi-omics** and the **Genes** tab. You can move the HTML file anywhere and use it offline. No installation is needed.

**Seeing a page of code or random characters?** Close that tab. Your browser is displaying the file contents. Use the ZIP link above, then open the extracted file from your computer. If it opens in a text editor, right-click it and choose **Open With** and your browser.

If the small download is blocked, use **Code → Download ZIP** at the top of the repository or [download the full project](https://github.com/peterthorpe5/fertility_genomics/archive/refs/heads/main.zip). Unzip it and open `index.html` directly inside `fertility_genomics-main`.

[Browse the results](supplementary/) · [Reproduce the analyses](analysis/README.md) · [Find an original script](original/README.md)

## Try it with CAPZB

Choose **CAPZB** from **Try an example**, then select **Isoforms**. In GTEx the gene’s median expression is highest in whole blood. Compare the selected transcript with the other forms of the same gene. In the independent tissue series, it accounts for 27.0% of *CAPZB* RNA in testis and 2.9% in thymus, the next highest tissue. The transcript with the largest share of *CAPZB* RNA is a different one. A transcript can therefore be particularly favoured in testis even when another transcript is more abundant there.

![The CAPZB isoform view, with exon diagrams, transcript abundance and the proportion of the gene’s RNA in testis and thymus](analysis/Explorer/Isoforms.png)

- **Genes** shows expression across 68 GTEx tissue categories for the 8,171 genes detected in either sperm dataset. Start with the 770 core candidates or search the full list.
- **Transcripts** shows the 371 selected coding transcripts. Look up *PPP1CC* to inspect its coding intervals and peptide matches.
- **Compare evidence** lets you keep the sperm evidence requirement the same, vary the sperm RNA threshold and examine the independent tissue measurements.
- **Genome** highlights the selected gene on a circular chromosome plot. Zoom in to see nearby genes, select a neighbour or export the graphic as SVG and the intervals as TSV.
- **Isoforms** compares annotated transcript structures with their shares of the gene’s RNA. The [explorer guide](explorer/README.md) explains the two annotation releases and how missing measurements are displayed.

### Choose the evidence that matters for your experiment

A researcher studying intracellular enzymes may care little about whether a protein is on the sperm surface. Choose **Score weights** in Genes or Transcripts and switch off **Use localisation** to see how the ranking changes. For an antibody study, try giving more weight to cell-surface annotations. A transmembrane feature is optional. Select **?** beside any weight to see how the points are calculated. **Export Excel** saves the filtered results and settings. **Reset** restores the study weights.

The two rankings have separate controls. Moving the sliders leaves the published groups unchanged. A protein annotation alone cannot show that an antibody can reach the protein on intact sperm.

Rank 1 has the highest score. Look at the strip above the table to check
which end of the list is showing. **Show top hit** restores rank order.
**Compare scores** shows why two candidates differ, feature by feature.

To select genes by expression, try **Tissue weights only** under **Genes**.
For a minimum fold difference or a maximum level in other tissues, use
**Set cut-offs**. See the [ACR and NUDC example](explorer/README.md#try-acr-and-nudc)
for the effect of each slider.

## What did the transcript screen add?

We detected 4,306 genes in the processed sperm RNA library and 5,893 in the public sperm proteome. The 2,028 detected in both included **770** whose median expression was highest in testis. Of these core genes, 199 met the stricter tissue criteria, 609 carried an Open Targets tractability flag and 106 met both conditions.

We selected **371** testis-preferred coding transcripts, one per gene, before considering sperm evidence. Of their parent genes, 207 had RNA or protein evidence in sperm. Of those, 198 also had a qualifying tractability or localisation annotation. This is the review set used for structural and peptide comparisons. A gene-level protein detection alone cannot identify the transcript that produced it.

For a direct comparison with the core gene set, we required **both** sperm measurements. Of the 79 transcript candidates that met this requirement, 14 were already in the core and [65 fell outside it](supplementary/Comparison_tables/outside_core.tsv). For [49 of these genes](supplementary/Comparison_tables/concordant_49.tsv), peak expression lay outside testis whichever gene estimate we used, the GTEx gene matrix or the sum of a gene’s transcript abundances.

We could match 46 of the 49 selected transcripts in the **Human Protein Atlas (HPA)** tissue RNA series. For 43, the transcript’s share of its gene’s RNA was highest in testis. **[Twenty-one met all four criteria again](supplementary/Comparison_tables/replicated_usage_21.tsv)**. In testis their median abundance was at least 1 transcript per million (TPM), their median share was at least 25%, that share was at least twice the highest median in any other tissue, and they ranked among the three most used transcripts of their gene.

HPA contributed **186 RNA samples from 40 tissues, including 10 testis samples**. The only sperm proteome used for the study, peptide searches and explorer is [PXD037531](https://www.ebi.ac.uk/pride/archive/projects/PXD037531). The sperm RNA analysis uses one processed [GSE40181 library, GSM987942](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM987942). Changing its cut-off from >0.1 to >0.5 or >1 TPM reduces the core set from 770 to 304 or 177 genes, respectively. See the [sensitivity results](supplementary/Comparison_tables/sensitivity.tsv).

## Where to find the code and data

| Question | Start here |
| --- | --- |
| How were the gene sets, enrichment tests and chromosome plots produced? | [Gene analysis](analysis/Gene/) · [Data S1–S6, six Excel workbooks](supplementary/Gene_tables/) |
| How were transcripts selected, scored and compared with other transcripts of the same gene? | [Transcript analysis](analysis/Transcript/) · [Data S7, tables T1–T13](supplementary/Transcript_tables/README.md) |
| How was the comparison made and which transcripts met the criteria in HPA? | [Comparison code](analysis/Comparison/) · [Data S8, results and column definitions](supplementary/Comparison_tables/README.md) · [Sample list](analysis/Comparison/inputs/samples.tsv) |
| How were the human and mouse sequences compared? | [PPP1CC and PRDX4](analysis/Sequence_check/README.md) · [Reference sequences and peptide checks](analysis/Comparison/reference/) |
| Where are the methods and figures? | [Methods](supplementary/Supplementary_methods.pdf) · [Supplementary figures](supplementary/Supplementary_figures.pdf) · [Figure numbering and regeneration](analysis/README.md#figure-numbering-and-editing) |
| How does the explorer work? | [Build and tests](explorer/README.md) · [Gene scoring](explorer/genes/src/model.js) · [Transcript scoring](explorer/tx/src/model.js) · [Genome and isoform views](explorer/atlas.js) |
| Where are the earlier repositories’ scripts? | [Original gene workflow](original/gene/) · [Original transcript workflow](original/transcript/) · [File-by-file inventory](original/SCRIPTS.tsv) |
| Which sources should I cite? | [Dataset provenance](analysis/Comparison/SOURCES.md) · [Zotero RIS](refs/Fertility_references.ris) · [Citation notes](refs/Citation_checks.tsv) |

## Reproduce the combined study

Use [analysis/](analysis/README.md) for the paper. The supplied inputs start at the processed measurements. You can rebuild the public candidate lists, rankings, comparisons, tissue profiles and figures offline from those files. The original genome-wide GTEx screen requires full sample matrices. The peptide checks start from reported sequences and do not repeat the mass-spectrometry search.

For a quick check, run these commands from the repository root with Python 3.12. The first command checks the release files, script inventory and study counts using the standard library. To test the checker itself, run `python3 -m unittest discover -s tools`. The last two commands rebuild the explorer and the comparison into a separate folder.

```bash
python3 tools/check_release.py
mkdir -p rerun
python3 explorer/build.py --output rerun/index.html
python3 analysis/Comparison/analyse.py --inputs analysis/Comparison/inputs --output rerun/comparison
```

For the complete analyses, dependencies, tests and 18 publication PDFs, follow the [analysis guide](analysis/README.md). The [explorer guide](explorer/README.md) covers browser tests and rebuilding the genome and transcript diagrams.

### Moving from the two earlier repositories

All 83 scripts and workflow files from `fertility_genomics` and all 45 from `PT_fertility_genomics_transcript` are preserved in [original/](original/README.md). They include the cluster jobs, annotation and plotting tools, scoring code, launchers and tests. Their paths relative to each project are unchanged. The [inventory](original/SCRIPTS.tsv) records each source commit, path, file mode and SHA-256 digest.

Use the archive to inspect the upstream methods. Earlier runs used different inputs, thresholds and selection rules. Their summary exports have been superseded by the [public study tables](supplementary/). The older `RUN_ALL.sh` is a cluster workflow and cannot reproduce the combined paper from this download. The files `Sperm_Genomics.html` and `index.html` are identical. Either opens the combined explorer once saved locally.

## Data reuse and attribution

See the [MIT licence](LICENSE), the [original transcript licence](original/transcript/LICENSE) and the [DM Sans font licence](explorer/genes/assets/OFL.txt). Please cite the primary datasets and respect their terms of use. The [HPA v26.0 tissue RNA series](https://www.proteinatlas.org/humanproteome/tissue/data#hpa_tissue_samples_rna) was adapted under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). We selected the relevant genes, calculated each transcript’s share within each sample and summarised the measurements by tissue. [Source records and checksums](analysis/Comparison/inputs/sources.tsv) identify the versions used.
