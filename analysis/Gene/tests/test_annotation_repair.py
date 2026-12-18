"""Regression tests for frozen annotation correction."""

from pathlib import Path
import tempfile
import unittest

import numpy as np
import pandas as pd

from annotation_repair import (
    accessibility_score, clean_text, feature_present, main, repair_annotations,
)


class AnnotationTests(unittest.TestCase):
    """Protect missing-value, topology and explicit-score semantics."""

    def test_missing_values_and_negative_annotations(self):
        """Missing values and negative text must not become positive features."""
        for value in [None, np.nan, pd.NA, "nan", "NaN", "NA", "N/A", "<NA>", ""]:
            with self.subTest(value=str(value)):
                self.assertEqual(clean_text(value=value), "")
                self.assertFalse(feature_present(value=value, feature="signal_peptide"))
                self.assertFalse(feature_present(value=value, feature="transmembrane"))
        self.assertFalse(feature_present(value="No signal peptide", feature="signal_peptide"))
        with self.assertRaises(TypeError):
            clean_text(value=["SIGNAL"])
        with self.assertRaises(ValueError):
            feature_present(value="SIGNAL", feature="unknown")

    def test_positive_features_and_score(self):
        """Positive feature text is retained and the heuristic has an explicit upper bound."""
        self.assertTrue(feature_present(value="SIGNAL 1..20", feature="signal_peptide"))
        self.assertTrue(feature_present(value="TRANSMEM 20..40", feature="transmembrane"))
        self.assertTrue(feature_present(value=True, feature="signal_peptide"))
        flags = {"is_cell_surface_candidate": True, "is_secreted": False, "is_membrane": True}
        self.assertEqual(accessibility_score(flags=flags, target_class="ion_channel"), 8)
        flags["is_cell_surface_candidate"] = False
        self.assertEqual(accessibility_score(flags=flags, target_class="enzyme"), 4)
        flags["is_secreted"] = True
        self.assertEqual(accessibility_score(flags=flags, target_class="unknown"), 4)

    def test_repair_preserves_rows_and_distinguishes_er_from_surface(self):
        """General membrane annotations must not imply plasma-membrane localisation."""
        frame = pd.DataFrame([
            {"gene_key": "NUCLEAR", "uniprot_signal_peptide_raw": "nan",
             "uniprot_transmembrane_raw": "nan", "uniprot_subcellular_location": "Nucleus",
             "uniprot_keywords": "Nucleus; enzyme", "uniprot_go_cc": "nucleus",
             "predicted_target_class": "enzyme", "has_signal_peptide": True,
             "has_transmembrane": True, "biochemical_accessibility_score": 4},
            {"gene_key": "ER", "uniprot_signal_peptide_raw": pd.NA,
             "uniprot_transmembrane_raw": "TRANSMEM 1..20",
             "uniprot_subcellular_location": "Endoplasmic reticulum membrane",
             "uniprot_keywords": "Membrane", "uniprot_go_cc": "endoplasmic reticulum",
             "predicted_target_class": "enzyme", "biochemical_accessibility_score": 4},
            {"gene_key": "SURFACE", "uniprot_signal_peptide_raw": "SIGNAL 1..20",
             "uniprot_transmembrane_raw": "TRANSMEM 40..60",
             "uniprot_subcellular_location": "Cell membrane; extracellular domain",
             "uniprot_keywords": "Membrane", "uniprot_go_cc": "cell surface",
             "predicted_target_class": "receptor", "biochemical_accessibility_score": 8},
        ])
        original = frame.copy(deep=True)
        corrected, changes = repair_annotations(master=frame)
        pd.testing.assert_frame_equal(frame, original)
        self.assertEqual(corrected["gene_key"].tolist(), original["gene_key"].tolist())
        self.assertFalse(corrected.loc[0, "has_transmembrane"])
        self.assertEqual(corrected.loc[0, "biochemical_accessibility_score"], 2)
        self.assertFalse(corrected.loc[1, "is_plasma_membrane"])
        self.assertTrue(corrected.loc[1, "is_membrane"])
        self.assertTrue(corrected.loc[2, "is_cell_surface_candidate"])
        self.assertEqual(corrected.loc[2, "biochemical_accessibility_score_norm"], 1.0)
        self.assertGreater(len(changes), 0)
        self.assertEqual(changes.columns[0], "source_row_number")
        with self.assertRaises(ValueError):
            repair_annotations(master=frame.drop(columns="gene_key"))

    def test_cli(self):
        """The CLI writes only a new directory and retains the source table."""
        with tempfile.TemporaryDirectory() as directory:
            source = Path(directory) / "master.tsv"
            frame = pd.DataFrame({
                "gene_key": ["G"], "uniprot_signal_peptide_raw": ["nan"],
                "uniprot_transmembrane_raw": ["nan"], "uniprot_subcellular_location": ["Nucleus"],
                "uniprot_keywords": [""], "uniprot_go_cc": [""],
                "predicted_target_class": ["unknown"],
            })
            frame.to_csv(source, sep="\t", index=False)
            before = source.read_bytes()
            output = Path(directory) / "new"
            arguments = ["--master-tsv", str(source), "--output-dir", str(output)]
            self.assertEqual(main(argv=arguments), 0)
            self.assertTrue((output / "master_annotations_corrected.tsv.gz").is_file())
            self.assertEqual(source.read_bytes(), before)
            with self.assertRaises(FileExistsError):
                main(argv=arguments)


if __name__ == "__main__":
    unittest.main()
