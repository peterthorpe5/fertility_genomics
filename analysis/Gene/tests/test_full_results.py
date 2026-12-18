"""Cross-check every published list and denominator against the frozen complete results."""

import json
from pathlib import Path
import unittest

import numpy as np
import pandas as pd

from matched_statistics import adjust_bh


class CompleteResultTests(unittest.TestCase):
    """Check full-data scientific identities independently of rendering and export."""

    def test_canonical_set_identities(self):
        """Public assay and candidate intersections reproduce every main reported count."""
        root = Path(__file__).resolve().parents[1]
        lists = json.loads((root / "results/gene_sets.json").read_text())
        sets = {key: set(value) for key, value in lists.items()}
        expected = {"public_proteome": 5893, "sperm_rna": 4306, "testis_enriched_rna": 901,
                    "core_candidates": 770, "strict_candidates": 199,
                    "tractable_candidates": 609, "additional_candidates": 90,
                    "reproductive_reference": 283}
        for key, count in expected.items():
            self.assertEqual(len(sets[key]), count)
            self.assertEqual(len(lists[key]), count)
        self.assertEqual(len(sets["public_proteome"] | sets["sperm_rna"]), 8171)
        self.assertEqual(len(sets["public_proteome"] & sets["sperm_rna"]), 2028)
        self.assertEqual(len(sets["strict_candidates"] & sets["tractable_candidates"]), 106)
        self.assertEqual(sets["additional_candidates"], sets["strict_candidates"] &
                         sets["tractable_candidates"] & sets["testis_enriched_rna"] -
                         sets["reproductive_reference"])

    def test_genomic_and_chromosome_mapping_agree(self):
        """Both genomic analyses must use exactly the same symbol mapping and counts."""
        root = Path(__file__).resolve().parents[1]
        chromosome = pd.read_csv(root / "results/chromosome_tests.tsv", sep="\t")
        statistics = pd.read_csv(root / "results/genomic_randomisation.tsv", sep="\t")
        main = statistics.loc[statistics.test_family.eq("primary_median_spacing_5")]
        self.assertEqual(len(chromosome), 168)
        for row in main.itertuples(index=False):
            self.assertTrue(chromosome.loc[chromosome.set_id.eq(row.set_id),
                                           "n_mapped_symbols"].eq(row.n_targets).all())
        self.assertTrue(chromosome[["a", "b", "c", "d"]].sum(axis=1).eq(76558).all())

    def test_complete_nulls_and_multiplicity(self):
        """All 100,000 draws are retained and the primary BH family reproduces."""
        root = Path(__file__).resolve().parents[1]
        statistics = pd.read_csv(root / "results/genomic_randomisation.tsv", sep="\t")
        self.assertEqual(statistics.test_family.value_counts().to_dict(),
                         {"exploratory_features_40": 40, "primary_median_spacing_5": 5,
                          "secondary_mean_spacing_5": 5})
        self.assertTrue(statistics.n_finite_null.eq(10000).all())
        for family, frame in statistics.groupby("test_family"):
            np.testing.assert_allclose(actual=frame.bh_q_family,
                                       desired=adjust_bh(p_values=frame.empirical_p))
        null_files = list((root / "results/nulls").rglob("complete_null.tsv.gz"))
        self.assertEqual(len(null_files), 10)
        for path in null_files:
            null = pd.read_csv(path, sep="\t")
            self.assertEqual(len(null), 10000)
            self.assertEqual(null.replicate.nunique(), 10000)

    def test_public_master_has_no_private_protein_fields(self):
        """The distributable source and master contain only approved public protein fields."""
        root = Path(__file__).resolve().parents[1]
        for path in [root / "inputs/public_observations.tsv.gz",
                      root / "results/public_genes_master.tsv.gz"]:
            frame = pd.read_csv(path, sep="\t", low_memory=False)
            forbidden = [c for c in frame if "internal" in c.lower() or c.startswith("prot_")
                         or "any_source" in c.lower() or c == "proteomics_evidence_level"]
            self.assertEqual(forbidden, [])


if __name__ == "__main__":
    unittest.main()
