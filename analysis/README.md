# Reproduce the study

Run the release checks in the [repository guide](../README.md) before changing the inputs. Work in a separate copy for a full figure rebuild. The `--rebuild` option also regenerates source plots in the analysis folders. PDF metadata and generated drawing identifiers can change even when the underlying results agree.

Run these commands from this directory, using Python 3.12. The three data analyses are in separate directories so each retains the identifiers used in its underlying tables. All commands use named options. There is no need to provide data to a web service. Use the frozen inputs for an exact comparison.

```bash
python3 -m venv .venv
source .venv/bin/activate
python3 -m pip install -r requirements.txt
python3 assemble_figures.py --rebuild --tiff --output ../redrawn
python3 -m unittest test_assemble_figures test_explorer_figure
```

The combined command redraws 17 plots from numeric tables, assembles Figure 6 from the two saved screenshots and creates six LZW-compressed RGB TIFFs. Without `--rebuild` it copies the archived PDFs under the paper’s numbering. For consistent fonts install Liberation Sans and DejaVu Sans. Each plotting module also exports SVG or PNG copies. The PowerPoint sources are convenience material. The standard build uses the saved PNGs. A browser is needed only to capture new screenshots.

## Figure 6 and the isoform measurements in Supplementary Data S8

The screenshots belong to the same HTML build as the article. To recapture them, install Playwright with the other Python requirements and install its Chromium browser. These commands use the combined [offline explorer](../index.html) at the repository root. An existing Chromium path can be supplied with --browser. The optional capture command overwrites the local copies of both PNGs and the Figure 6 PDF, so use a working copy.

    python3 -m playwright install chromium
    python3 Explorer/capture_figure.py --app ../index.html --output Explorer
    python3 assemble_figures.py --tiff --output ../redrawn
    python3 Explorer/usage_table.py --comparison Comparison --output ../redrawn/hpa_isoform_usage.tsv.gz

Both screenshot panels come directly from the page with networking disabled. The script checks the selected gene, a neighbouring gene, the selected transcript identifier and the displayed percentages. Browser versions and installed fonts can slightly alter rasterisation. The plotted expressions are tissue medians from the HPA sample series. See Comparison/SOURCES.md for provenance and the explorer guide for regeneration of the models. The app uses eight significant digits for the compact copy of the extra tissue summaries. The supplemental table retains the full computed precision.

## Gene analysis

```bash
cd Gene
python3 public_analysis.py --input-dir inputs --output-dir rerun_results --n-permutations 10000 --seed 20261106
python3 local_go.py --input-dir inputs --results-dir rerun_results
python3 extended_results.py --input-dir inputs --results-dir rerun_results --download-dir string_downloads
python3 sensitivity_analyses.py --analysis-dir . --output-dir rerun_sensitivity
python3 make_figures.py --input-dir inputs --results-dir rerun_results --output-dir rerun_figures
python3 -m unittest discover -s tests
cd ..
```

Use a fresh output directory when changing a seed or input. The randomisation step can resume completed strata. There are five lists, two sampling universes per list and 10,000 draws per universe. The optional STRING rebuild in `extended_results.py` downloads the two large public STRING files and refreshes the small derived STRING inputs. To work offline use the supplied STRING and result tables. The sensitivity command takes the frozen analysis directory and rechecks the primary chromosome results before changing the background.

## Transcript selection and review

```bash
cd Transcript
python3 analysis/rebuild.py --inputs inputs --supplementary rebuilt
python3 figures/code/make_figures.py --inputs inputs --data-directory rebuilt/figure_data --output fresh_plots
python3 -m unittest discover -s tests
cd ..
```

The entry point uses the archived tiers and 371 representative records, checks the conditions for all 371, rebuilds the public evidence, rankings and 198-member review, and reclassifies the measured intervals and previously mapped peptide strings. The earlier whole-transcriptome search across all GTEx samples and the search engine analysis of mass spectra are upstream. Neither is run by this package. See `Transcript/inputs/README.md` for the input specifications. The [original GTEx screen](../original/transcript/scripts/gtex_transcriptome_isoform_screen.py) and its [cluster instructions](../original/transcript/README_transcriptome_wide.md) are preserved here. The screen, annotation and prioritisation scripts match the earlier 2bcf2a6 revision. Use the commands above for the paper’s public evidence and ranking calculations.

## Comparison and sequence searches

```bash
cd Comparison
python3 analyse.py --inputs inputs --output rerun
python3 peptides.py --inputs reference --output recomputed_peptides.tsv
python3 compare_models.py --source reference --output recomputed_models.tsv
python3 figures.py --results rerun --output rerun_plots
python3 -m unittest discover -s tests
cd ../Sequence_check
python3 compare_isoforms.py --gencode-fasta ../Comparison/reference/gencode.v47.pc_translations.fa.gz --output-dir confirmed
python3 -m unittest discover -s tests
cd ..
```

`Comparison/SOURCES.md` gives provenance and optional input extraction. The 16 GENCODE matches are checked against the complete v47 translation set, with and without treating leucine and isoleucine as equivalent. The separate RefSeq comparison explains why uniqueness within a release need not imply uniqueness across reference collections. The human–mouse script outputs all aligned sequences and identity denominators.

## Figure numbering and editing

| Paper | Renderer and source number | PowerPoint and slide |
| --- | --- | --- |
| 1 | Gene 3 | Gene, 4 |
| 2 | Gene 5 | Gene, 6–7 |
| 3 | Comparison 3 | Comparison, 1 |
| 4 | Comparison 4 | Comparison, 2 |
| 5 | Transcript 6 | Transcript, 6 and details 9–12 |
| 6 | Explorer screenshots | Explorer, 1–3 |
| S1 | Gene 1 | Gene, 1 |
| S2 | Gene 2 | Gene, 2–3 |
| S3 | Gene 4 | Gene, 5 |
| S4 | Gene 7 | Gene, 10–11 |
| S5 | Gene 6 | Gene, 8–9 |
| S6 | Transcript 1 | Transcript, 1 |
| S7 | Transcript 2 | Transcript, 2 |
| S8 | Transcript 3 | Transcript, 3 |
| S9 | Transcript 7 | Transcript, 7 |
| S10 | Transcript 8 | Transcript, 8 |
| S11 | Transcript 4 | Transcript, 4 |
| S12 | Transcript 5 | Transcript, 5 |

The slide numbers refer to the separate editable figure pack supplied to the authors. The analysis here produces the publication PDFs. The gene and transcript decks use editable text and drawing objects. The comparison deck uses native PowerPoint charts with embedded numeric worksheets. It uses grouped columns in place of the Fig. 4B dot display and simplified guides for the scatter plots. The figures for publication are the PDFs and TIFFs. The native charts round plotting coordinates to nine decimal places. Use the full TSV precision for analysis. The numbered entries in `assemble_figures.py` are the authoritative mapping between the original renderers and the merged paper.
