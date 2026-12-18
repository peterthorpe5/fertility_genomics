# Testis-preferred transcripts in human fertility research

**Download [Transcript_Isoforms.html](../Transcript_Isoforms.html) and open it in a current desktop browser.** On GitHub, use the download button on the file page. You can share just the HTML. It contains the study data, plots, guide, fonts and Excel export. All calculations run on the reader’s computer. Only the optional source links need internet access.

This explorer accompanies the transcript-level paper. It opens on *PPP1CC*, one of 371 genes with a testis-preferred coding transcript. The companion file `Sperm_Genomics.html` covers the gene-level study and provides an overview of both papers. Neither file depends on the other.

Open **Score weights** and select the **?** beside a slider. The explanation shows the original and current settings and how many points the selected transcript earns. Move the slider to see the points change. Press Escape or select the question mark again to close it. The same explanations are available on the **Score** tab.

For example, **Testis usage** measures the transcript’s share of its gene’s RNA in testis. **Usage contrast** compares that share with its highest value in another tissue. A transcript that accounts for 40% of its gene’s RNA in testis and at most 10% elsewhere has a fourfold contrast. At the study weights that earns 3 contrast points, in addition to 4.8 points for the share in testis.

## First visit

1. Select **Compare tissues** for *PPP1CC*. The chosen transcript accounts for 59.2% of this gene’s RNA in testis. Its largest median share elsewhere is 6.6%. The bars compare within-gene usage and transcript abundance separately. The two measures can favour different tissues.
2. Open **Structure** to compare this transcript with the MANE Select transcript from the same gene. The two use 943 of the same genomic bases for coding. Examine the full model or save it as an SVG.
3. Choose **Peptides**. The sequence `VASGLNPSIQK` distinguishes the selected translation among annotated *PPP1CC* translations in GENCODE v47. A peptide can also occur in another gene or an unannotated form. Read the *PRDX4* example in **Guide** to see how this affects interpretation.
4. Open **Score** to trace the calculation for the selected transcript. Use **Score weights** to adjust it, then **View rank changes** to compare the new order with the original one. The study ranking is restored with **Reset**.

## Is a membrane annotation needed?

No. The transcript screen uses RNA expression and transcript annotation. The gene-level evidence is added afterwards. A transmembrane feature earns zero extra points by default. The study score separately rewards broader membrane, cell-surface and secretion annotations.

To remove localisation from both the choice of genes with sperm support and their scoring, select **Sperm evidence** and switch off **Use localisation** under **Score weights**. This keeps all 207 genes with public sperm RNA or protein evidence. Select **All strict** to keep all 371. Choosing **Review set** keeps the paper’s 198 candidates, even if you turn the localisation points off.

To repeat the sensitivity comparison, choose **Figure 5** and the **No localisation points** preset. Among the 159 candidates with changed coding intervals, 18 of the original top 20 remain in the top 20. Stars identify the original 20. Use the preset to avoid carrying over changes made to other weights.

## Which results can I explore?

| Set | Count | Inclusion |
| --- | ---: | --- |
| All strict | 371 | One testis-preferred coding transcript per gene from the strict tier |
| Sperm evidence | 207 | Gene detected in sperm RNA or the public sperm proteome |
| Review set | 198 | Sperm evidence plus at least one qualifying Open Targets or localisation flag |
| Different CDS | 159 | Review candidates whose coding intervals differ from a distinct comparator |
| Peptide matches | 143 | Review candidates with at least one public peptide matching their predicted translation |
| Distinguishing | 8 | At least one peptide distinguishes the candidate among annotated translations of its own gene |

The structural and peptide comparisons are separate analyses of the review set. Of 198 candidates, 197 had a distinct comparator. The coding intervals differed for 159 and were identical for 38. For *ERICH6B* the same transcript was selected twice. The explorer identifies it separately.

The public peptide results comprise 1,857 candidate–peptide matches. Sixteen matches distinguish eight candidates within their respective genes. Fifty-five review candidates had no match. A dash indicates an unassessed comparison. The study did not reassess raw spectra or identification confidence. Sperm RNA and protein detection flags refer to the gene.

## Adjust the ranking and save results

- **Score weights** offers study, no localisation, transcript-only and gene-only presets. The sliders also allow individual adjustments. The transcript multiplier applies to the full transcript subtotal. The protein plus Open Targets bonus is independent of the individual modality weights. The guide lists the formula and all study defaults. Neither coding differences nor peptide counts contribute points.
- **Filters** narrow the displayed and exported results. Search accepts symbols, accessions, IDs or peptide substrings. Multiple search terms match any term. Separate filters must all be met. Switching candidate sets clears the search and filters and retains the weights.
- Within each set, scores are ordered from highest to lowest. Ties use the weighted transcript subtotal, then the gene and transcript identifiers in ascending order. Rank gain equals the original rank in the set minus the new rank. Filtering and sorting leave these ranks intact.
- **Export Excel** saves all matching rows across all pages in the selected order. The six sheets contain the ranking, settings, score contributions, expression summaries, structural comparisons and peptide matches. The workbook records the active configuration. To try new weights, change them in the explorer and export again.
- **TSV** saves the ranking as tab-separated text. Individual peptide tables also support TSV. The download icon beside a plot saves an editable SVG. The four full gene diagrams are available for *PPP1CC*, *PRDX4*, *NDRG3* and *NXT2*.

## Inputs and scope

The 25 November 2026 public transcript supplement supplies the strict tier of the 4,458-gene screen. This file reorders and filters those 371 representatives. It cannot recover other tiers, select another transcript per gene or recompute the original GTEx screen. Each tissue view shows the five leading tissues for that measure and testis if it falls outside the five. A missing tissue need not have zero expression.

| File in `data/` | Source and purpose |
| --- | --- |
| `Table_S1_*.tsv` | GTEx v11 tissue expression and usage, GENCODE v47 annotation, public gene evidence, original ranks and scores |
| `Table_S4_*.tsv` | Same-gene coding and exon comparisons in GRCh38 genomic coordinates |
| `Table_S6_*.tsv` through `Table_S8_*.tsv` | Candidate counts, matched sequences and within-gene distinguishing peptides |
| `Table_S13_*.tsv` | Original Figure 5 order for the top 20 |
| `gene_annotations.tsv` | Matched public companion gene annotations including names and explicit UniProt TM flags |
| `gene_model_geometry.json` | Drawing coordinates for the four Figure 6 examples. Use S4 for exact interval totals |
| `checksums.tsv` | SHA-256 fingerprints for all eight source files |

Sperm RNA comes from one processed donor library, [GSM987942](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM987942) in GSE40181. The study applied a strict greater-than threshold of 0.1 TPM. [PXD037531](https://www.ebi.ac.uk/pride/archive/projects/PXD037531) is the sole source of sperm protein and peptide evidence. The in-app **Guide → Sources and terms** gives further details. Scores express a choice of priorities and have no probabilistic interpretation.

## Add to the existing GitHub repository

Copy the `transcript-explorer` directory alongside the existing files. Keep the original repository README and gene explorer in place. A relative link from the repository README is `[Transcript explorer](transcript-explorer/Transcript_Isoforms.html)`. The same path works on a static site that serves HTML. For a single-file release, upload only `Transcript_Isoforms.html` wherever readers should find it.

## Rebuild and verify

The builder uses Python 3.10 or later and only the standard library. Run these commands from this directory. The JavaScript tests use Node.js 20 or later without npm dependencies.

```sh
python3 build.py --output Transcript_Isoforms.html
python3 -m unittest discover -s tests -v
node --test tests/model.test.cjs
```

The optional browser tests require the Python Playwright package and Chromium. Set `SPERM_CHROMIUM` to the path of a local Chromium executable if you prefer to use one already installed.

```sh
python3 -m pip install playwright
python3 -m playwright install chromium
python3 tests/browser_check.py
```

The builder checks source fingerprints and transcript identities before assembling the file. The app checks the original scores, 371 strict ranks, 198 review ranks and Figure 5 top 20 at startup. Browser tests run offline and also check downloads. All application and plot code is in `src/`. The workbook uses the included `assets/template.xlsx`. DM Sans is distributed with its licence in `assets/OFL.txt`.
