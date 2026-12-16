"""Unit tests for annotate_genes_master_with_open_targets.py."""

from __future__ import annotations

import tempfile
import unittest
import zipfile
from pathlib import Path

import pandas as pd
from openpyxl import Workbook, load_workbook

import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

import annotate_genes_master_with_open_targets as annotator


class TestAnnotateGenesMasterWithOpenTargets(unittest.TestCase):
    """Tests for Open Targets workbook annotation helpers."""

    def test_normalise_gene_key(self) -> None:
        """Gene keys should be stripped and uppercased."""
        self.assertEqual(annotator.normalise_gene_key(value=" spata20 "), "SPATA20")
        self.assertEqual(annotator.normalise_gene_key(value=None), "")
        self.assertEqual(annotator.normalise_gene_key(value="nan"), "")

    def test_choose_available_columns_defaults_to_open_targets(self) -> None:
        """Default transfer columns should retain available Open Targets fields."""
        dataframe = pd.DataFrame(
            {
                "gene_key": ["A"],
                "ot_any_small_molecule_tractable": [True],
                "ot_any_antibody_tractable": [False],
                "other_context": [123],
            }
        )
        columns = annotator.choose_available_columns(
            dataframe=dataframe,
            requested_columns=(
                "ot_any_small_molecule_tractable",
                "ot_any_antibody_tractable",
                "missing_ot_col",
            ),
            include_context_columns=False,
        )
        self.assertEqual(
            columns,
            ["ot_any_small_molecule_tractable", "ot_any_antibody_tractable"],
        )

    def test_build_tractability_lookup_uses_alias_keys(self) -> None:
        """Lookup should use all configured gene-symbol key columns."""
        dataframe = pd.DataFrame(
            {
                "gene_key": ["SPATA20"],
                "gene_name": ["SPATA20_ALIAS"],
                "ot_any_antibody_tractable": [True],
            }
        )
        logger = annotator.setup_logging(log_level="CRITICAL", log_path=None)
        lookup, duplicates = annotator.build_tractability_lookup(
            dataframe=dataframe,
            key_columns=("gene_key", "gene_name"),
            transfer_columns=("ot_any_antibody_tractable",),
            logger=logger,
        )
        self.assertTrue(lookup["SPATA20"]["ot_any_antibody_tractable"])
        self.assertTrue(lookup["SPATA20_ALIAS"]["ot_any_antibody_tractable"])
        self.assertTrue(duplicates.empty)

    def test_update_workbook_preserves_tabs_and_adds_open_targets(self) -> None:
        """Genes_Master should be updated while other tabs are preserved."""
        with tempfile.TemporaryDirectory() as tmp_dir_name:
            tmp_dir = Path(tmp_dir_name)
            input_xlsx = tmp_dir / "input.xlsx"
            output_xlsx = tmp_dir / "output.xlsx"
            tractability_zip = tmp_dir / "tractability.tsv.zip"

            workbook = Workbook()
            genes_sheet = workbook.active
            genes_sheet.title = "Genes_Master"
            genes_sheet.append(["gene_key", "existing_evidence"])
            genes_sheet.append(["SPATA20", "keep_me"])
            genes_sheet.append(["MISSING", "keep_blank"])
            readme = workbook.create_sheet(title="README")
            readme.append(["field", "value"])
            readme.append(["test", "preserved"])
            workbook.save(input_xlsx)

            tractability = pd.DataFrame(
                {
                    "gene_key": ["SPATA20"],
                    "gene_name": ["SPATA20"],
                    "ot_any_small_molecule_tractable": [False],
                    "ot_any_antibody_tractable": [True],
                    "ot_any_protac_tractable": [True],
                    "ot_tractability_summary": ["AB:GO CC high conf:True"],
                    "ot_approved_symbol": ["SPATA20"],
                }
            )
            tsv_path = tmp_dir / "tractability.tsv"
            tractability.to_csv(tsv_path, sep="\t", index=False)
            with zipfile.ZipFile(tractability_zip, mode="w") as archive:
                archive.write(tsv_path, arcname="tractability.tsv")

            config = annotator.Config(
                input_xlsx=input_xlsx,
                tractability_tsv_zip=tractability_zip,
                output_xlsx=output_xlsx,
                genes_sheet=None,
                workbook_key_columns=("gene_key",),
                tractability_key_columns=("gene_key", "gene_name"),
                open_targets_columns=annotator.DEFAULT_OPEN_TARGETS_COLUMNS,
                include_context_columns=False,
                write_qc_sheet=True,
                overwrite_existing=True,
                log_path=None,
                log_level="CRITICAL",
            )
            logger = annotator.setup_logging(log_level="CRITICAL", log_path=None)
            annotator.run(config=config, logger=logger)

            output_workbook = load_workbook(output_xlsx)
            self.assertIn("Genes_Master", output_workbook.sheetnames)
            self.assertIn("README", output_workbook.sheetnames)
            self.assertIn("OpenTargets_QC", output_workbook.sheetnames)

            output_sheet = output_workbook["Genes_Master"]
            headers = [cell.value for cell in output_sheet[1]]
            antibody_col = headers.index("ot_any_antibody_tractable") + 1
            protac_col = headers.index("ot_any_protac_tractable") + 1
            status_col = headers.index("ot_annotation_match_status") + 1

            self.assertEqual(output_sheet.cell(row=2, column=antibody_col).value, True)
            self.assertEqual(output_sheet.cell(row=2, column=protac_col).value, True)
            self.assertEqual(output_sheet.cell(row=2, column=status_col).value, "matched")
            self.assertIsNone(output_sheet.cell(row=3, column=antibody_col).value)
            self.assertIsNone(output_sheet.cell(row=3, column=status_col).value)
            self.assertEqual(output_workbook["README"].cell(row=2, column=2).value, "preserved")

    def test_existing_open_targets_column_is_updated_not_duplicated(self) -> None:
        """Existing Open Targets columns should be updated without duplicates."""
        workbook = Workbook()
        worksheet = workbook.active
        worksheet.title = "Genes_Master"
        worksheet.append(["gene_key", "ot_any_antibody_tractable"])
        worksheet.append(["A", False])

        lookup = {"A": {"ot_any_antibody_tractable": True}}
        logger = annotator.setup_logging(log_level="CRITICAL", log_path=None)
        annotator.update_genes_master_sheet(
            worksheet=worksheet,
            tractability_lookup=lookup,
            workbook_key_columns=("gene_key",),
            transfer_columns=("ot_any_antibody_tractable",),
            overwrite_existing=True,
            logger=logger,
        )
        headers = [cell.value for cell in worksheet[1]]
        self.assertEqual(headers.count("ot_any_antibody_tractable"), 1)
        antibody_col = headers.index("ot_any_antibody_tractable") + 1
        self.assertEqual(worksheet.cell(row=2, column=antibody_col).value, True)


if __name__ == "__main__":
    unittest.main()
