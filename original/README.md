# Original gene and transcript workflows

This directory preserves the code behind the two earlier projects. Use [the combined study](../README.md) for results and [the analysis guide](../analysis/README.md) to reproduce them. The original scripts remain here so readers can inspect how the upstream measurements were made and developers can find each tool under its familiar name.

The [script inventory](SCRIPTS.tsv) records the original repository, commit, relative path, archived path, Git file mode and SHA-256 digest. All 128 entries are byte-for-byte copies of the corresponding Git blobs. The count includes tests, helper modules and the Windows workflow. HTML templates, stylesheets, fonts, workbook templates and both earlier offline apps are also retained.

| Original repository | Revision | Location here | Script and workflow files |
| --- | --- | --- | ---: |
| `peterthorpe5/fertility_genomics` | `ff38d80` | [gene](gene/) | 83 |
| `peterthorpe5/PT_fertility_genomics_transcript` | `c79360d` | [transcript](transcript/) | 45 |

## Finding the right entry point

| Earlier task | Archived source | Equivalent work in the combined study |
| --- | --- | --- |
| Run the original gene jobs | [RUN_ALL.sh](gene/RUN_ALL.sh) and [RNAseq](gene/RNAseq/) | [Public gene measurements and selection](../analysis/Gene/public_analysis.py) |
| Map identifiers and annotate genes | [Name conversion](gene/convert_names/), [HPO and ClinVar](gene/find_male_phenotypic_disease/), [Open Targets](gene/annotate_genes_master_with_open_targets/) and [reference scripts](gene/data/) | [Frozen inputs](../analysis/Gene/inputs/) and [annotation checks](../analysis/Gene/annotation_repair.py) |
| Examine gene positions, tissue enrichment and function | [Genomic analysis](gene/Genomic_interogation/), [coexpression](gene/tissue_enrichment/) and [g:Profiler](gene/gprofiler/) | [Matched sampling](../analysis/Gene/matched_statistics.py), [local GO tests](../analysis/Gene/local_go.py) and [sensitivity](../analysis/Gene/sensitivity_analyses.py) |
| Summarise genes, rank targets or draw the circular plot | [Summaries](gene/final_summary/) and [plotting scripts](gene/figures/) | [Study figures](../analysis/assemble_figures.py) and [interactive plots](../explorer/) |
| Scan all GTEx transcripts | [Screen](transcript/scripts/gtex_transcriptome_isoform_screen.py), [cluster wrapper](transcript/shells/run_gtex_transcriptome_isoform_screen.sh) and [settings](transcript/README_transcriptome_wide.md) | [Archived tier totals](../analysis/Transcript/inputs/screen_tiers.tsv) and [selected records](../analysis/Transcript/inputs/strict_transcripts.tsv) |
| Annotate and prioritise transcripts | [GENCODE annotation](transcript/scripts/annotate_gtex_isoform_screen_with_gencode.py) and [prioritisation](transcript/shells/gtex_isoform_prioritisation/) | [Strict criteria and public selection](../analysis/Transcript/analysis/public_selection.py) |
| Check joins, coding intervals and peptides | [Scripts](transcript/scripts/), [cluster jobs](transcript/shells/) and [guide](transcript/README_QC.md) | [Public rebuild](../analysis/Transcript/analysis/rebuild.py), [peptide checks](../analysis/Comparison/peptides.py) and [comparison data](../supplementary/Comparison_tables/) |
| Build the earlier apps | [Gene explorer source](gene/sperm-targets/) and [transcript explorer source](transcript/transcript-explorer/) | [Single offline app](../index.html) and [build instructions](../explorer/README.md) |

## Before running an earlier script

The original scripts retain their file names, options and assumptions. Some wrappers use cluster paths, batch queues or project-specific input files. Read the wrapper before running it and adapt a working copy to your own paths. The transcript jobs expect a directory named `PT_fertility_genomics_transcript`. Here that directory is `original/transcript`. The two projects are included directly, so a separate Git checkout or submodule is unnecessary.

Some earlier code can combine several sources of protein evidence or apply different defaults. The combined study uses **PXD037531 alone** for sperm protein detection and peptide evidence. The current workflows do not read the earlier summary workbooks or the earlier enrichment output. Those exports and an outdated reference list have been left out. [The current 283-gene reference](../analysis/Gene/inputs/reproductive_reference.tsv) and [study workbooks](../supplementary/Gene_tables/) replace them. The small text files in [gene_lists](transcript/gene_lists/) are plotting examples for the old jobs. Do not use them to determine membership of a study group.

The top-level guides in each archive carry a pointer back to the current methods. The earlier transcript quality-control note has been updated to remove superseded results. Generated caches, desktop metadata and a duplicate build of each standalone app are omitted. The original downloads remain available as [Sperm_Genomics.html](gene/Sperm_Genomics.html) and [Transcript_Isoforms.html](transcript/Transcript_Isoforms.html). The Windows workflow is stored inside the archive and is inactive at the repository root.

## Checks

Run `python3 tools/check_release.py` from the repository root to check the archived scripts against their inventory. To run the original unit tests, use the appropriate project directory so the module imports resolve correctly. The original transcript tests require the scientific Python environment described in the [analysis guide](../analysis/README.md).

```bash
(cd original/transcript && python3 -m unittest discover -s tests)
(cd original/transcript/shells/gtex_isoform_prioritisation && python3 -m unittest discover -s tests)
(cd original/gene/annotate_genes_master_with_open_targets && python3 -m unittest discover -s tests)
```

For each original explorer, run `python3 build.py` in its source folder before running `python3 -m unittest discover -s tests` and `node --test tests/model.test.cjs`. These component tests exercise the earlier implementations. Use the [combined browser tests](../explorer/README.md#rebuild-and-test) for the application supplied with the paper.
