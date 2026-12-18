"""Validate the restored public expression, exact intersections and STRING analyses."""

import gzip
import io
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
import openpyxl
import pandas as pd

from extended_results import (ILLUSTRATIVE_GENES, build_string_network, download_public_file,
                               exact_membership_patterns, extract_tissue_medians, main,
                               extended_workbook_payload)
from restored_figures import (OVERLAP_KEYS, expanded_overlap_scene, functional_scene,
                              selected_tissue_matrix)


class ExtendedResultTests(unittest.TestCase):
    """Check complete inputs, exact mapping and figure values without a live service."""

    @classmethod
    def setUpClass(cls):
        """Load immutable public results used for all restored panels."""
        cls.root = Path(__file__).resolve().parents[1]
        cls.master = pd.read_csv(filepath_or_buffer=cls.root / "results/public_genes_master.tsv.gz",
                                 sep="\t", low_memory=False)
        cls.sets = json.loads((cls.root / "results/gene_sets.json").read_text())
        cls.medians = pd.read_csv(filepath_or_buffer=cls.root / "inputs/illustrative_tissue_medians.tsv",
                                  sep="\t")

    def test_download_integrity_and_atomic_failure(self):
        """A complete gzip is accepted; invalid or short transfers leave no destination."""
        compressed = gzip.compress(data=b"public annotation\n"*20, mtime=0)
        with tempfile.TemporaryDirectory() as directory:
            destination = Path(directory) / "public.txt.gz"
            with patch("extended_results.urllib.request.urlopen", return_value=io.BytesIO(compressed)):
                result = download_public_file(url="https://example.org/public.txt.gz",
                                               destination=destination, minimum_bytes=10)
            self.assertEqual(result["bytes"], len(compressed))
            self.assertEqual(len(result["sha256"]), 64)
            self.assertTrue(destination.is_file())
            destination.unlink()
            with patch("extended_results.urllib.request.urlopen", return_value=io.BytesIO(b"bad gzip")):
                with self.assertRaises(OSError):
                    download_public_file(url="https://example.org/public.txt.gz",
                                          destination=destination, minimum_bytes=2)
            self.assertFalse(destination.exists())
            self.assertFalse(destination.with_suffix(suffix=".gz.partial").exists())
            with self.assertRaises(ValueError):
                download_public_file(url="http://example.org/", destination=destination, minimum_bytes=1)

    def test_expression_extraction_and_frozen_consistency(self):
        """Only the seven selected public expression rows leave the source workbook."""
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            source = root / "source.xlsx"
            book = openpyxl.Workbook()
            sheet = book.active
            sheet.title = "GTEx_Tissue_Medians"
            sheet.append(["Name", "Testis", *[f"Tissue_{number}" for number in range(67)]])
            master = pd.DataFrame(data={"gene_key": ILLUSTRATIVE_GENES,
                                        "ensembl_gene_id": [f"ENSG{number}" for number in range(7)]})
            for number in range(8):
                sheet.append([f"ENSG{number}.1", 100+number, *([1.0]*67)])
            book.save(filename=source)
            result = extract_tissue_medians(source_workbook=source, master=master,
                                            output_file=root / "expression.tsv")
            self.assertEqual(result.shape, (7, 70))
            self.assertEqual(result.gene_key.tolist(), list(ILLUSTRATIVE_GENES))
            self.assertNotIn("ENSG7", result.ensembl_gene_id.tolist())
            with self.assertRaises(ValueError):
                extract_tissue_medians(source_workbook=source, master=master.iloc[1:],
                                       output_file=root / "bad.tsv")
        expected = self.master.set_index(keys="gene_key").loc[list(ILLUSTRATIVE_GENES)]
        observed = self.medians.set_index(keys="gene_key").loc[list(ILLUSTRATIVE_GENES)]
        np.testing.assert_allclose(actual=observed.Testis, desired=expected.target_median_tpm,
                                    rtol=1e-12, atol=1e-12)
        np.testing.assert_allclose(
            actual=observed.drop(columns=["ensembl_gene_id", "Testis"]).max(axis=1),
            desired=expected.max_non_target_median_tpm, rtol=1e-12, atol=1e-12)

    def test_complete_exact_patterns(self):
        """Every public gene contributes once and every set marginal is recovered exactly."""
        patterns = exact_membership_patterns(sets=self.sets,
                                             universe=self.master.gene_key.tolist(), keys=OVERLAP_KEYS)
        self.assertEqual(int(patterns.genes.sum()), 8171)
        for key in OVERLAP_KEYS:
            actual = int((patterns[key]*patterns.genes).sum())
            expected = len(set(self.sets[key]) & set(self.master.gene_key))
            self.assertEqual(actual, expected)
        self.assertEqual(int((patterns.reproductive_reference*patterns.genes).sum()), 208)
        with self.assertRaises(ValueError):
            exact_membership_patterns(sets=self.sets, universe=["A", "A"], keys=OVERLAP_KEYS)

    def test_network_mapping_duplicates_and_isolates(self):
        """Mirrored edges are counted once and unavailable mappings remain explicit."""
        info = pd.DataFrame(data={"#string_protein_id": ["p1", "p2", "p3", "p4", "p5"],
                                   "preferred_name": ["A", "B", "C", "D", "D"]})
        links = pd.DataFrame(data={"protein1": ["p1", "p2", "p1", "p2"],
                                    "protein2": ["p2", "p1", "p1", "p3"],
                                    "combined_score": [800, 850, 999, 699]})
        mapping, edges, summary = build_string_network(
            protein_info=info, associations=links, genes=["A", "B", "C", "D", "E"])
        self.assertEqual(summary["mapped_genes"], 3)
        self.assertEqual(summary["ambiguous_genes"], 1)
        self.assertEqual(summary["unmapped_genes"], 1)
        self.assertEqual(summary["isolated_mapped_genes"], 1)
        self.assertEqual(summary["largest_component_genes"], ["A", "B"])
        self.assertEqual(edges.to_dict(orient="records"),
                         [{"gene_a": "A", "gene_b": "B", "combined_score": 850}])
        self.assertEqual(mapping.loc[mapping.gene_key.eq(other="D"), "mapping_status"].iloc[0],
                         "ambiguous")
        with self.assertRaises(ValueError):
            build_string_network(protein_info=info, associations=links, genes=["A", "A"])

    def test_frozen_network_is_reproducible(self):
        """All recorded network counts are reconstructed from frozen public edge data."""
        mapping, edges, summary = build_string_network(
            protein_info=pd.read_csv(filepath_or_buffer=self.root /
                                      "inputs/string/strict_candidate_protein_info.tsv.gz", sep="\t"),
            associations=pd.read_csv(filepath_or_buffer=self.root /
                                      "inputs/string/strict_candidate_associations_all_scores.tsv.gz", sep="\t"),
            genes=self.sets["strict_candidates"])
        self.assertEqual(summary, json.loads((self.root / "results/string/summary.json").read_text()))
        self.assertEqual(len(mapping), 199)
        self.assertEqual(len(edges), 33)
        self.assertEqual(summary["mapped_genes"], 184)
        self.assertEqual(summary["genes_with_edges"], 44)
        self.assertEqual(summary["isolated_mapped_genes"], 140)
        self.assertEqual(len(summary["largest_component_genes"]), 11)

    def test_cli_without_network_access(self):
        """Named CLI arguments reproduce network files using mocked public downloads."""
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            inputs, results, downloads = root / "inputs", root / "results", root / "downloads"
            for folder in [inputs, results, downloads]:
                folder.mkdir()
            (results / "gene_sets.json").write_text(data=json.dumps({"strict_candidates": ["A", "B"]}))
            pd.DataFrame(data={"gene_key": ["A", "B"]}).to_csv(
                path_or_buf=results / "public_genes_master.tsv.gz", sep="\t", index=False)
            info = pd.DataFrame(data={"#string_protein_id": ["p1", "p2"], "preferred_name": ["A", "B"]})
            info.to_csv(path_or_buf=downloads / "9606.protein.info.v12.0.txt.gz", sep="\t", index=False)
            pd.DataFrame(data={"protein1": ["p1"], "protein2": ["p2"], "combined_score": [800]}).to_csv(
                path_or_buf=downloads / "9606.protein.links.v12.0.txt.gz", sep=" ", index=False)
            with patch("extended_results.download_public_file", side_effect=[
                    {"file_name": "9606.protein.info.v12.0.txt.gz"},
                    {"file_name": "9606.protein.links.v12.0.txt.gz"}]):
                self.assertEqual(main(argv=["--input-dir", str(inputs), "--results-dir", str(results),
                                            "--download-dir", str(downloads)]), 0)
            self.assertEqual(json.loads((results / "string/summary.json").read_text())["unique_edges"], 1)

    def test_native_figure_bounds_and_tissue_selection(self):
        """The restored panels are native, complete, finite and geometrically contained."""
        matrix = selected_tissue_matrix(medians=self.medians)
        self.assertEqual(matrix.shape, (11, 7))
        self.assertEqual(matrix.index[-1], "Testis")
        invalid = self.medians.copy()
        invalid.loc[0, "Testis"] = -1
        with self.assertRaises(ValueError):
            selected_tissue_matrix(medians=invalid)
        mapping = pd.read_csv(filepath_or_buffer=self.root / "results/string/input_mapping.tsv", sep="\t")
        edges = pd.read_csv(filepath_or_buffer=self.root /
                            "results/string/functional_associations_score700.tsv", sep="\t")
        summary = json.loads((self.root / "results/string/summary.json").read_text())
        with tempfile.TemporaryDirectory() as directory:
            scenes = [expanded_overlap_scene(sets=self.sets, universe=self.master.gene_key.tolist(),
                                              output_dir=Path(directory)),
                      functional_scene(medians=self.medians, master=self.master, mapping=mapping,
                                        edges=edges, summary=summary, output_dir=Path(directory))]
            for scene in scenes:
                for item in scene["elements"]:
                    self.assertIn(item["kind"], ["text", "rectangle", "line", "ellipse", "path"])
                    self.assertGreaterEqual(item["x"], 0)
                    self.assertGreaterEqual(item["y"], 0)
                    self.assertLessEqual(item["x"]+item["width"], scene["width"]+.1)
                    self.assertLessEqual(item["y"]+item["height"], scene["height"]+.1)
            self.assertTrue((Path(directory) / "Figure_2_exact_patterns.tsv").is_file())
            self.assertTrue((Path(directory) / "Figure_7_tissue_medians.tsv").is_file())

    def test_complete_supplementary_payload(self):
        """The added supplement contains all genes, tissue medians, outcomes and edges."""
        payload = extended_workbook_payload(input_dir=self.root / "inputs",
                                            results_dir=self.root / "results",
                                            figure_dir=self.root / "figures")
        sheets = {sheet["name"]: sheet for sheet in payload["sheets"]}
        self.assertEqual(len(sheets["Tissue_medians"]["data"]), 7)
        self.assertEqual(len(sheets["Tissue_medians"]["columns"]), 70)
        self.assertEqual(len(sheets["STRING_mapping"]["data"]), 199)
        self.assertEqual(len(sheets["STRING_edges"]["data"]), 33)
        self.assertEqual(sum(row[1] for row in sheets["Protein_classes"]["data"]), 609)


if __name__ == "__main__":
    unittest.main()
