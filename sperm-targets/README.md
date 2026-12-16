# Sperm genomics · Target explorer

**Open `index.html` in a desktop browser.** The file contains the data, charts, scoring code, fonts and Excel templates. You can send just that file to a colleague. Download it first if a mail client, cloud drive or repository preview shows the source. No Python, Streamlit, server or network connection is needed to use it.

Select the **?** beside any slider or in **Score breakdown** to see what the weight means, its study and current settings, and how many points the selected candidate earns. Move the slider with the explanation open to see the points update. Press Escape or select the question mark again to close it. Both **Genes** and **Transcripts** have their own explanations.

## An example for a group meeting

Start in **Genes → Core candidates**. Click **Use localisation** to switch it off, then select **Rank changes** above the plot. The 770 genes stay in the comparison. This removes the cell-surface, secreted and membrane terms, as well as any extra transmembrane (TM) points. Protein class and Open Targets weights remain active. Click **Reset** to restore the study weights.

Under the default weights 115 of the 770 genes have an explicit TM feature and 264 have a broader membrane annotation. The latter group includes all 115. The study never required a TM feature. With localisation switched off, 283 scores change and 13 of the original top 20 remain in the top 20. Ties are common, so read the scores alongside the ranks.

To give **only explicit TM evidence** a localisation bonus, switch localisation on, set Cell surface, Secreted and Membrane to zero and raise **Extra points for a TM feature**. This optional term starts at zero. Leaving other location terms active can reward overlapping evidence. A TM annotation alone cannot establish surface exposure on a sperm cell.

In **Transcripts**, the 198 review candidates were selected using sperm evidence plus a tractability or localisation annotation. To explore the question without using localisation for selection, choose **Any sperm evidence** (207) and switch off localisation. Choose **All strict transcripts** (371) to include genes without a sperm detection call.

## Exploring and exporting

- Move a slider or type a weight and press Enter. Genes and transcripts keep separate settings for the current session. Reloading the page restores both views.
- Hover over a point for values or select a point or row. **Score breakdown** shows the original and current positions and every contribution. **Evidence** shows identifiers and source annotations. **Find** takes you to the selected row.
- Search within the chosen set. Terms separated by spaces, commas or semicolons match any substring, ignoring case. Click a column heading to sort. **Filters** limits the display and download while preserving ranks in the full candidate set.
- **View all 68 tissues** opens the gene profile. **Heatmap** compares the first ten matching genes in the current order. Their colours share a log₁₀(TPM + 1) scale. The numbers are TPM. The small download button saves a PNG of the scatter plot.
- Transcript TPM measures the abundance of a particular transcript. Usage measures the fraction of the gene's RNA attributed to it. The transcript panel shows the leading five tissues reported for the selected measure, plus testis when needed. The 68-tissue file measures whole genes and cannot supply missing transcript measurements.
- **Export Excel** saves all matching rows across all pages in the displayed order. The four worksheets contain the ranking, settings, point contributions and expression. Numeric cells retain source precision. The contributions sheet sums the components with a formula. The ranking is a snapshot. Change weights in the app and export again to create a new ranking.

## Data and interpretation

The supplied TSV files are the complete inputs needed to regenerate this app. They contain public-source measurements and study-derived annotations. The only sperm protein detection calls and peptide evidence used here are from **PXD037531**. No individual GTEx samples are included.

| Input | Contents |
| --- | --- |
| `data/genes.tsv` | Selected columns from the gene study's public master table, release 2.0.0. One representative Ensembl ID per gene key. |
| `data/gene_medians.tsv.gz` | GTEx v11 gene medians for the 8,171 matching Ensembl IDs and 68 tissue categories. |
| `data/tissues.tsv` | The study's seven example profiles and tissue order, used for independent checks. |
| `data/transcripts.tsv` | Public transcript tables S1 and S3, 25 November 2026. The matched public gene record supplies the protein class, name and explicit TM feature. |
| `data/sources.tsv` | SHA-256 digests of the original study inputs before column or row selection. |

The sperm RNA calls use **more than 0.1 TPM** in the processed GSE40181 library GSM987942. The single donor limits how far these observations generalise. The gene screen contains 4,306 RNA detections and 5,893 protein detections, with 2,028 in both. Of these shared genes, 770 had their highest expression in testis and a positive testis log₂ contrast. Applying the RNA filters above 0.5 and 1 TPM within this core set retains 304 and 177 genes respectively.

**Strict** requires core membership, tissue specificity τ ≥ 0.99 and testis log₂ contrast ≥ 5. **Tractable** requires a core gene with at least one of three positive Open Targets flags. **Testis-enriched RNA** requires RNA detection, testis dominance, τ ≥ 0.95 and testis median ≥ 5 TPM. **Additional** is the intersection of all three sets outside the reproductive reference compiled from HPO, ClinVar and selected publications. The 90 additional genes may have other published reproductive evidence.

The transcript study used GTEx v11 and GENCODE v47. Sperm RNA and protein detection and localisation are gene-level evidence. A distinguishing peptide refers to other annotated translations of that gene in the reference. Peptide matches and coding interval comparisons are descriptive and carry no score. ERICH6B has no distinct comparator. Outside the public sperm table, localisation is unassessed. Missing evidence scores zero. A lack of detection or annotation does not demonstrate biological absence. Scores are for experimental prioritisation and have no calibrated probability interpretation.

## How the weights work

The app holds cohort membership fixed so that the same genes can be compared before and after reweighting. Rank gain is the position under the original weights minus the current position. The baseline is calculated separately within the chosen set, before filters. Positive values mean movement towards rank 1.

**Genes.** The default awards 1 point each for sperm RNA and protein, 4 for small molecules, 2 for antibodies and 2 for targeted degradation. The following two terms are each multiplied by 3/8.

- The first supported location in order of cell surface (5), secreted (4) and membrane (2). This order still applies if a weight is zero.
- The protein class term for a channel, GPCR, transporter or receptor (3), or enzyme (2).

Optional full-point weights start at zero for explicit TM annotation, τ and the testis log₂ contrast divided by 5. The two expression factors are bounded to [0, 1]. The source values for τ are retained, including numerical round-off near 1. Gene ties are resolved by gene key in ascending order.

**Transcripts.** The study's transcript-only priority score is multiplied by a slider that defaults to 1. This score combines GTEx usage, expression and GENCODE annotations. Gene evidence contributes 3 points for RNA, 4 for protein and 3 for reproductive evidence under the transcript study's criteria. The three Open Targets modalities contribute 4, 3 and 3 in the same order as above. Gene-level cell surface, secretion and membrane evidence contribute 3, 2 and 2 independently. Joint protein detection and any positive Open Targets modality add 5. That bonus has its own slider, so setting one modality weight to zero leaves the joint rule in force. The optional TM term starts at zero. Ties use the original transcript-only score in descending order and then ascending Ensembl gene and transcript IDs.

Contributions are rounded to six decimal places before summation. The two studies use different scoring scales. Compare ranks within one set.

## Hosting on GitHub

Put the **contents** of this directory at the repository root, including `index.html`, `.nojekyll` and the hidden `.github` folder if you want the Windows build. To serve the app, select **Settings → Pages → Deploy from a branch** and choose the branch containing the files and its root folder. Share the resulting Pages address. A public repository or Pages deployment makes the bundled research data downloadable. The standalone HTML works without hosting.

[GitHub Pages instructions](https://docs.github.com/en/pages/getting-started-with-github-pages/configuring-a-publishing-source-for-your-github-pages-site)

## Rebuilding and testing

The checked-in `index.html` is ready to use. The Python builder requires Python 3.10 or later and only the standard library. Run the commands below in this directory. The JavaScript tests use Node.js 20 or later with no npm installation.

```sh
python3 build.py
python3 -m unittest discover -s tests -v
node --test tests/model.test.cjs
```

To check the original GTEx output, supply its unpacked TSV or a gzip-compressed TSV. The builder matches Ensembl identifiers after removing version suffixes. It checks completeness, duplicate records, the 68 tissue names, finite non-negative values, testis medians and the highest non-testis median and tissue. It keeps only study genes. Use a separate output name to compare against the bundled file.

```sh
python3 build.py --tissue-medians /path/to/gtex_v11_tissue_medians.tsv --output check.html
```

For optional end-to-end checks, install Python Playwright and its Chromium browser in a development environment. Set `SPERM_CHROMIUM` if using an existing Chromium executable.

```sh
python3 -m pip install playwright
python3 -m playwright install chromium
python3 tests/browser_check.py -v
```

The front end lives in `src/`. The two small Excel files in `assets/` provide the worksheet layouts and styles. The browser populates the workbook locally. DM Sans is included with its SIL Open Font Licence in `assets/OFL.txt`. The original data resources retain their respective terms.

## Optional Windows launcher

The HTML is the simplest distribution for Mac and Windows. A Windows executable can be built from this repository if local policy permits. It is unsigned, contains the same HTML and opens the local page in the default browser. It runs no server and needs no Python on the recipient's machine.

Once the workflow is on the default branch, select **Actions → Build Windows launcher → Run workflow** on GitHub. Download the **SpermGenomics-Windows** artefact after a successful run and extract `SpermGenomics.exe`. The workflow is manual. It runs the data and scoring tests, builds the launcher and checks the extracted HTML against the original twice. It does not publish a release.

Alternatively run `.\\windows\\build.ps1` in Windows PowerShell on a machine with the .NET Framework C# compiler. Output goes to `dist\\SpermGenomics.exe`. The launcher stores its local copy under `%LOCALAPPDATA%\\SpermGenomics\\<SHA256>\\index.html` and checks the hash before opening. Use the HTML directly if your organisation blocks executables.

[Running a workflow manually](https://docs.github.com/en/actions/how-tos/manage-workflow-runs/manually-run-a-workflow)
