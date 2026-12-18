"""Test restored genome geometry against exact frozen public candidate coordinates."""

import json
from pathlib import Path
import tempfile
import unittest

import numpy as np
import pandas as pd

from genome_plot import (CHROMOSOMES, NEUTRAL, chromosome_effect, genome_scene,
                         prepare_genome_data, recover_chromosome_lengths, ring_sector)
from make_figures import path_element, render_scene


class GenomePlotTests(unittest.TestCase):
    """Protect chromosome scale, candidate membership and corrected significance."""

    @classmethod
    def setUpClass(cls):
        """Load the frozen public-only inputs once for independent geometry checks."""
        cls.root = Path(__file__).resolve().parents[1]
        cls.universe = pd.read_csv(filepath_or_buffer=cls.root / "inputs/genomic_universe.tsv.gz",
                                   sep="\t", low_memory=False)
        cls.sets = json.loads((cls.root / "results/gene_sets.json").read_text())
        cls.tests = pd.read_csv(filepath_or_buffer=cls.root / "results/chromosome_tests.tsv",
                               sep="\t")
        cls.data = prepare_genome_data(universe=cls.universe, sets=cls.sets)
        cls.scene = genome_scene(data=cls.data, chromosomes=cls.tests)

    def test_reference_lengths_and_complete_bins(self):
        """Lengths recover GRCh38 exactly and every gene TSS contributes once."""
        lengths = recover_chromosome_lengths(universe=self.universe)
        self.assertEqual(tuple(lengths), CHROMOSOMES)
        self.assertEqual(lengths["1"], 248956422)
        self.assertEqual(lengths["X"], 156040895)
        self.assertEqual(lengths["Y"], 57227415)
        self.assertEqual(int(self.data["bins"].gene_count.sum()), len(self.universe))
        for chromosome, length in lengths.items():
            bins = self.data["bins"].loc[self.data["bins"].chromosome.eq(chromosome)]
            self.assertEqual(int(bins.iloc[0].start_0based), 0)
            self.assertEqual(int(bins.iloc[-1].end_exclusive), length)
            self.assertEqual(bins.end_exclusive.iloc[:-1].tolist(),
                             bins.start_0based.iloc[1:].tolist())
        broken = self.universe.copy()
        row = broken.loc[broken.dist_to_chr_end_bp.lt(broken.tss_0based)].index[0]
        broken.loc[row, "dist_to_chr_end_bp"] += 1
        with self.assertRaises(ValueError):
            recover_chromosome_lengths(universe=broken)

    def test_exact_candidate_tss_marks(self):
        """Every tick maps one canonical public candidate to its true chromosome TSS."""
        ticks = [item for item in self.scene["elements"] if item.get("role") == "candidate_tss"]
        self.assertEqual(len(ticks), 609)
        self.assertEqual({item["gene_key"] for item in ticks},
                         set(self.sets["tractable_candidates"]))
        expected = self.data["positions"].set_index(keys="gene_key")
        for item in ticks:
            row = expected.loc[item["gene_key"]]
            self.assertEqual(item["chromosome"], row.chromosome)
            self.assertEqual(item["tss_0based"], int(row.tss_0based))
            self.assertAlmostEqual(item["x"], 77+row.tss_0based*880/250_000_000)
        self.assertEqual(self.data["mapped_counts"],
                         {"strict_candidates": 199, "testis_enriched_rna": 864,
                          "tractable_candidates": 609})

    def test_significant_direction_matches_global_tests(self):
        """Track highlights show corrected enrichment and depletion, with distinct colours."""
        tracks = [item for item in self.scene["elements"]
                  if item.get("role") == "chromosome_track"]
        self.assertEqual({item["chromosome"] for item in tracks if item["direction"] == "enriched"},
                         {"17", "19"})
        self.assertEqual({item["chromosome"] for item in tracks if item["direction"] == "depleted"},
                         {"8", "X"})
        marks = [item for item in self.scene["elements"]
                 if item.get("role") == "chromosome_effect"]
        self.assertEqual(len(marks), 72)
        self.assertTrue(all(item["fill"] == NEUTRAL for item in marks
                            if item["direction"] == "not significant"))
        with self.assertRaises(ValueError):
            genome_scene(data=self.data,
                         chromosomes=self.tests.drop(index=self.tests.loc[
                             self.tests.set_id.eq("strict_candidates")].index[0]))
        for invalid in [-1, np.nan, 2]:
            with self.assertRaises(ValueError):
                chromosome_effect(record=pd.Series(data={"bh_q_all_168": invalid, "odds_ratio": 1}))

    def test_paths_and_exports(self):
        """Native paths have finite contained coordinates and render in all three formats."""
        for invalid in [[], [[1, 1]], [[-1, 1], [1, 2]], [[np.nan, 1], [1, 2]]]:
            with self.assertRaises(ValueError):
                path_element(points=invalid)
        with self.assertRaises(ValueError):
            ring_sector(start=1, end=0, inner=1, outer=2, fill="#FFFFFF")
        for item in self.scene["elements"]:
            self.assertGreaterEqual(item["x"], 0)
            self.assertGreaterEqual(item["y"], 0)
            self.assertLessEqual(item["x"]+item["width"], self.scene["width"])
            self.assertLessEqual(item["y"]+item["height"], self.scene["height"])
            if item["kind"] == "path":
                coordinates = np.asarray(a=item["points"])
                self.assertTrue(np.isfinite(coordinates).all())
                self.assertTrue((coordinates >= 0).all())
        with tempfile.TemporaryDirectory() as directory:
            render_scene(scene=self.scene, output_dir=Path(directory))
            for suffix in ["png", "pdf", "svg"]:
                self.assertGreater((Path(directory) / f"Figure_5.{suffix}").stat().st_size, 10_000)

    def test_invalid_or_ambiguous_context(self):
        """Bad bins and repeated source features fail instead of duplicating marks."""
        with self.assertRaises(ValueError):
            prepare_genome_data(universe=self.universe, sets=self.sets, bin_bp=0)
        with self.assertRaises(ValueError):
            prepare_genome_data(universe=pd.concat(objs=[self.universe, self.universe.iloc[:1]]),
                                sets=self.sets)


if __name__ == "__main__":
    unittest.main()
