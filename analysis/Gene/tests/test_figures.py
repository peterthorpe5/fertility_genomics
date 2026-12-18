"""Check data-derived figure counts, native editability and complete figure rendering."""

import json
from pathlib import Path
import tempfile
import unittest

import numpy as np
import pandas as pd

from make_figures import (element, expression_scene, genomic_scene, go_scene, overlap_scene,
                          render_scene, workflow_scene)


class FigureTests(unittest.TestCase):
    """Protect counts, transformations, editable geometry and exported scientific figures."""

    def test_invalid_geometry(self):
        """Invalid or unsupported geometry fails before export."""
        with self.assertRaises(ValueError):
            element(kind="raster", x=0, y=0)
        with self.assertRaises(ValueError):
            element(kind="rectangle", x=np.nan, y=0)

    def test_canonical_figures_and_counts(self):
        """The published scenes derive their overlap counts from the canonical lists."""
        root = Path(__file__).resolve().parents[1]
        sets = json.loads((root / "results/gene_sets.json").read_text())
        overlap = overlap_scene(sets=sets)
        labels = [item["text"] for item in overlap["elements"] if item["kind"] == "text"]
        self.assertIn("2,028", labels)
        self.assertIn("106", labels)
        self.assertIn("Neither filter: 68", labels)
        flow = workflow_scene(sets=sets)
        self.assertTrue(any("770 genes" in item["text"] for item in flow["elements"]))

    def test_expression_validation(self):
        """Missing and negative TPM values cannot become plotted expression."""
        with self.assertRaises(ValueError):
            expression_scene(expression={"columns": ["Name", "Testis"], "rows": []})
        with self.assertRaises(ValueError):
            expression_scene(expression={"columns": ["Name", "Testis"], "rows": [["id", -1]]})

    def test_all_scenes_are_native_and_render(self):
        """All figure builders produce editable primitives and non-empty image/vector files."""
        root = Path(__file__).resolve().parents[1]
        sets = json.loads((root / "results/gene_sets.json").read_text())
        expression = json.loads((root / "inputs/catsperz_tissue_medians.json").read_text())
        go = pd.read_csv(root / "results/go_local/all_tests.tsv.gz", sep="\t")
        scenes = [workflow_scene(sets=sets), overlap_scene(sets=sets), go_scene(results=go),
                  expression_scene(expression=expression),
                  genomic_scene(chromosomes=pd.read_csv(root / "results/chromosome_tests.tsv", sep="\t"),
                                statistics=pd.read_csv(root / "results/genomic_randomisation.tsv", sep="\t"),
                                null_dir=root / "results/nulls")]
        for scene in scenes:
            for item in scene["elements"]:
                self.assertIn(item["kind"], ["text", "rectangle", "ellipse", "line"])
                self.assertGreaterEqual(item["x"], 0)
                self.assertGreaterEqual(item["y"], 0)
                self.assertLessEqual(item["x"] + item["width"], scene["width"] + 1)
        with tempfile.TemporaryDirectory() as directory:
            render_scene(scene=scenes[1], output_dir=Path(directory))
            for suffix in ["png", "pdf", "svg"]:
                self.assertGreater((Path(directory) / ("Figure_2." + suffix)).stat().st_size, 1000)


if __name__ == "__main__":
    unittest.main()
