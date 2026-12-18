# Explore human sperm genes and testis transcripts

**[Download the offline explorer (ZIP, 5.9 MB)](https://github.com/peterthorpe5/fertility_genomics/raw/refs/heads/main/Fertility_explorer.zip)** and extract it. Open the extracted `index.html` in a current browser on macOS, Windows or Linux. It contains the data, scripts, fonts and workbook templates. No Python installation or server is needed. Only links to external references need a connection.

If you see code or a long string of characters, the browser is displaying the source. Close the tab and open the extracted HTML from your computer. You can also [download the whole project](https://github.com/peterthorpe5/fertility_genomics/archive/refs/heads/main.zip), unzip it and open the top-level `index.html`. See the [Mac and Windows instructions](../README.md#open-the-explorer).

## Start with CAPZB

From the menu at the top, choose **Try an example → CAPZB**, then **Genome → Isoforms**. Whole-gene expression peaks in blood in GTEx. In the HPA RNA series, the selected transcript accounts for 27.0% of CAPZB RNA in testis and 2.9% in thymus. The next row shows the transcript that actually predominates in both tissues. Try changing the second tissue, expanding all 15 rows and switching to the study models.

**Score weights** is the amber control in both rankings. On the Genes tab it takes you to the sliders. On the Transcripts tab it opens a panel with presets and sliders. Select a question mark for a definition and point calculation. Changing a weight immediately updates the order and displays **Edited**. Turn off **Use localisation** if membrane and surface evidence are irrelevant to your experiment. **Reset** restores the original weights within that ranking. Use **Export Excel** to keep the scores and settings.

## A short tour

1. **Genes** contains the 8,171 sperm-detected genes. Begin with the 770 core genes or use the broader list. Open a row to explore the GTEx tissue profile. Try reducing the importance of surface or membrane evidence, then export the recalculated ranking as an Excel workbook.
2. **Transcripts** covers the 371 selected coding representatives. Look up PPP1CC to see a transcript chosen by its share of the gene’s RNA. Use Score weights and the question marks to see how the ranking works. The versioned IDs, model comparison, peptides and rankings can be exported.
3. **Comparison** uses fixed study groups. Start with the 49 genes whose expression peaks outside testis by both measures. Of the 46 with HPA profiles, 21 meet all four transcript criteria again. Filter for these 21, then look at CAPZB. Select a tissue, inspect the two GTEx estimates, change the RNA threshold or switch to the same gene in either of the other tabs. The comparison and HPA profile downloads are tab-separated files.

4. **Genome** links the chromosome circle to a zoomable linear window for the selected gene. Search by symbol, stable Ensembl gene ID or a panel transcript ID. Click a coloured mark or chromosome, drag the local region, use the + and − controls, or scroll over the plots. The outer track shows the 770 core genes, the inner track the 371 transcript loci. Wide windows show counts of gene midpoints. Zoom in for arrows, labels and clickable neighbours. Download the circle or region as SVG or export the visible genes to TSV.
5. **Isoforms** shows exon and coding structures for all 371 selected transcripts. For 367 with an HPA match, compare testis with any of 39 other tissues and export median abundance and usage. The default comparison is the non-testis tissue with the highest share for the selected transcript. Where several tissues tie, the first is shown. The 197 distinct study comparators appear in the v47 view. Unassessed measurements are labelled. In the HPA view a stable ID can have an updated version in v47. The two cases with different exon boundaries carry a warning.

A 30% testis share and a 10% share in the next-highest tissue give a threefold usage contrast. This describes how RNA is divided among transcripts. The gene can be much more abundant in another tissue.

The two scoring panels explore different priorities. A high score does not establish drug response. The comparison uses measured thresholds and remains separate from those scores. The explorer filters the supplied panel. It cannot discover transcripts outside the selected 371 by relaxing a cut-off. The gene assay and transcript assays are matched at gene level. A peptide string by itself cannot verify the full protein or establish that the spectrum was assigned correctly.

## Rebuild and test

The packaged app can be used as it stands. For development, run from this directory. Use Python 3.12. The build uses the standard library.

```bash
python3 build.py --output index.html
python3 -m pip install playwright
python3 -m playwright install chromium
python3 test_explorer.py
python3 test_atlas.py
```

To point at an existing installation use `python3 test_explorer.py --browser /absolute/path/to/chromium`. For additional component tests, build the component files locally first. The combined page is the user-facing edition.

```bash
cd genes
python3 build.py --output index.html
python3 -m unittest discover -s tests
node --test tests/model.test.cjs
cd ../tx
python3 build.py --output Transcript_Isoforms.html
python3 -m unittest discover -s tests
node --test tests/model.test.cjs
```

The source folders contain packaged datasets with checksums. The comparison inputs in `data/` are derived from the research pipeline. To update the study, regenerate the measurements and check the explicit denominator guards before rebuilding. Do not serve the full research archive as a single web page. Only the root HTML is required for viewing.

### Updating the download

When publishing a new explorer, update both top-level HTML copies. From the repository root, run `python3 -m zipfile -c Fertility_explorer.zip index.html` to package the current file. Extract the ZIP into an empty directory and check that it contains only `index.html`. Test that copy offline and refresh the affected entries in `SHA256SUMS` before publishing.

## Rebuilding the genome and isoform snapshot

The offline rebuild reads data/atlas.json.gz directly. For a fresh extraction, obtain the two primary assembly GTFs using the exact URLs and digests in [the comparison source manifest](../analysis/Comparison/inputs/sources.tsv). Run from the explorer source folder with Python 3.12.

    python3 prepare_atlas.py --research ../analysis --gtf43 /path/to/gencode.v43.primary_assembly.annotation.gtf.gz --gtf47 /path/to/gencode.v47.primary_assembly.annotation.gtf.gz --output rebuilt/atlas.json.gz

The preparation script verifies both GTF digests and all 14,680 candidate-by-tissue medians. Compare the decompressed JSON with the released snapshot and check the checksum in build.py before replacing an input. The viewer uses 1-based inclusive GRCh38 coordinates. It adds one to the v49 zero-based start positions. In the genome view the 76,558 v49 features are supplemented for display by 64 otherwise unplaced nuclear loci from v47 and a separate set of 37 mitochondrial features. These additions have no role in the chromosome tests. The nuclear window shows the v49 background and the selected feature. An older gene model can overlap its successor. Linkage is by stable identifier. We do not infer identity from a shared symbol.

The HPA data contain 3,846 transcript rows across 370 of the 371 genes. The explorer displays the 3,827 forms from the 367 genes for which the selected transcript is also present. Every abundance estimate enters the denominator for its own gene. Fractions are calculated within each sample, then summarised as a median across tissue samples. Median fractions need not sum to 100%. Zero total expression contributes zero share under the study convention. Exon coordinates come from GENCODE, not from read alignments. Diagram widths are schematic when long introns are shortened.

## Data and attribution

The gene and transcript resources use GTEx v11, GENCODE, GSE40181 (GSM987942), the **public PXD037531 proteome only**, Open Targets, UniProt, HPO and ClinVar. The sample-level profile comparison derives from the [Human Protein Atlas v26.0 tissue series](https://www.proteinatlas.org/humanproteome/tissue/data#hpa_tissue_samples_rna). It is adapted under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) by subsetting, calculating within-gene fractions and summarising by tissue. The fonts have accompanying licences. See the input provenance and article bibliography for dataset versions. This research explorer does not provide diagnostic or treatment advice.
