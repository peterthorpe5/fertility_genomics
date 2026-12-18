# Annotate Genes_Master with Open Targets tractability data

This mini-workflow updates the gene-level biochemical evidence workbook:

`SUMMARY_fertility_evidence.biochem.xlsx`

It preserves all existing sheets and adds Open Targets tractability columns to the
`Genes_Master` worksheet using:

`gene_context_features_universe_plus_tractability.tsv.zip`

The script is gene-level only. It does not merge transcript-level isoform data.

## Default added columns

By default, these Open Targets columns are added or updated in `Genes_Master`:

- `ot_any_small_molecule_tractable`
- `ot_any_antibody_tractable`
- `ot_any_protac_tractable`
- `ot_tractability_summary`
- `ot_approved_symbol`

It also adds merge QC columns:

- `ot_annotation_match_status`
- `ot_annotation_match_key`
- `ot_annotation_match_column`

Genes without Open Targets rows are left blank for the added Open Targets fields.

## Install into the project repo

```bash
WORKDIR="/home/pthorpe001/data/2026_sperm_Gates_transcript_level"
SCRIPT_DIR="${WORKDIR}/PT_fertility_genomics_transcript/scripts"
SHELL_DIR="${WORKDIR}/PT_fertility_genomics_transcript/shells"

mkdir -p "${SCRIPT_DIR}" "${SHELL_DIR}"

cp scripts/annotate_genes_master_with_open_targets.py "${SCRIPT_DIR}/"
cp shells/run_annotate_genes_master_with_open_targets.sh "${SHELL_DIR}/"
```

## Expected input paths

```bash
EVIDENCE_DIR="/home/pthorpe001/data/2026_sperm_Gates_transcript_level/gene_level_evidence"

${EVIDENCE_DIR}/SUMMARY_fertility_evidence.biochem.xlsx
${EVIDENCE_DIR}/gene_context_features_universe_plus_tractability.tsv.zip
```

## Run

```bash
qsub "${SHELL_DIR}/run_annotate_genes_master_with_open_targets.sh"
```

or interactively:

```bash
bash "${SHELL_DIR}/run_annotate_genes_master_with_open_targets.sh"
```

## Output

```bash
/home/pthorpe001/data/2026_sperm_Gates_transcript_level/gene_level_evidence/
SUMMARY_fertility_evidence.biochem.with_open_targets.xlsx
```

## Unit tests

From the unpacked bundle:

```bash
python -m unittest discover -s tests -v
```
