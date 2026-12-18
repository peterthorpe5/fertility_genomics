"""Regression and synthetic signal tests for conditional matched randomisation."""

from pathlib import Path
import tempfile
import unittest

import numpy as np
import pandas as pd

from matched_statistics import (
    adjust_bh, compile_pools, draw_sample, empirical_p, main, nearest_distances,
    prepare_universe, quantile_bins, run_random_sets,
)


class MatchedTests(unittest.TestCase):
    """Validate exact matching, failure modes and removal of the fixed-target null defect."""

    def test_quantile_bins(self):
        """Constant values and missing covariates have explicit strata."""
        values = pd.Series([5.0, 5.0, np.nan])
        np.testing.assert_array_equal(quantile_bins(values=values, n_bins=10), [0, 0, -1])
        self.assertEqual(len(quantile_bins(values=pd.Series(range(20)), n_bins=4)), 20)
        with self.assertRaises(ValueError):
            quantile_bins(values=values, n_bins=0)

    def test_strata_and_no_replacement(self):
        """Every sampled set retains exact stratum counts and distinct indices."""
        frame = pd.DataFrame({"match_key": ["A"] * 4 + ["B"] * 3,
                              "is_target": [True, True, False, False, True, False, False]})
        pools = compile_pools(universe=frame)
        rng = np.random.default_rng(10)
        for _ in range(100):
            indices = draw_sample(pools=pools, rng=rng)
            self.assertEqual(len(indices), 3)
            self.assertEqual(len(np.unique(indices)), 3)
            self.assertEqual(frame.iloc[indices]["match_key"].value_counts().to_dict(),
                             {"A": 2, "B": 1})
        # The old code silently returned [same_control, same_control] in this case.
        with self.assertRaises(ValueError):
            draw_sample(pools=[(np.array([2]), 2)], rng=rng)
        with self.assertRaises(ValueError):
            draw_sample(pools=[(np.array([2]), 1), (np.array([2]), 1)], rng=rng)
        with self.assertRaises(ValueError):
            compile_pools(universe=frame.assign(is_target=False))

    def test_nearest_distances_and_p_values(self):
        """Distances use the nearest other gene and P values retain ties and plus one."""
        chromosome = np.array(["1", "1", "1", "2"])
        midpoint = np.array([0.0, 10.0, 35.0, 999.0])
        np.testing.assert_array_equal(
            nearest_distances(chromosome=chromosome, midpoint=midpoint), [10, 10, 25])
        null = np.array([1.0, 2.0, 3.0, np.nan])
        self.assertEqual(empirical_p(observed=0.0, null=null, alternative="less"), 0.25)
        self.assertEqual(empirical_p(observed=0.0, null=null, alternative="two-sided"), 0.5)
        self.assertEqual(empirical_p(observed=2.0, null=null, alternative="two-sided"), 1.0)
        with self.assertRaises(ValueError):
            empirical_p(observed=0.0, null=null, alternative="invalid")
        with self.assertRaises(ValueError):
            nearest_distances(chromosome=chromosome, midpoint=np.array([np.nan]))

    def test_bh(self):
        """BH adjustment agrees with a hand-calculated example and preserves missingness."""
        result = adjust_bh(p_values=[0.01, 0.04, np.nan, 0.03])
        np.testing.assert_allclose(result[[0, 1, 3]], [0.03, 0.04, 0.04])
        self.assertTrue(np.isnan(result[2]))
        with self.assertRaises(ValueError):
            adjust_bh(p_values=[1.1])

    def test_signal_detection_reproducibility_and_cli(self):
        """A genuine target shift must be compared to random sets without retaining that shift."""
        frame = pd.DataFrame({
            "gene_key": ["G" + str(index) for index in range(100)],
            "Chromosome": ["chr1"] * 100, "Start": np.arange(100) * 1000,
            "End": np.arange(100) * 1000 + 100, "gene_length_bp": [100] * 100,
            "gc_gene_body_pct": [50.0] * 100, "example_feature": [1000.0] * 10 + [0.0] * 90,
        })
        targets = frame.loc[:9, "gene_key"].tolist()
        universe = prepare_universe(frame=frame, target_genes=targets, n_length_bins=10,
                                    n_gc_bins=10, match_on_gc=True)
        summary, null = run_random_sets(universe=universe, features=["example_feature"],
                                       n_permutations=499, seed=42)
        feature = summary.set_index("statistic").loc["example_feature"]
        self.assertEqual(feature["observed"], 1000)
        self.assertEqual(feature["null_median"], 0)
        self.assertLessEqual(feature["empirical_p"], 0.02)
        self.assertEqual(len(null), 499)
        again, null_again = run_random_sets(universe=universe, features=["example_feature"],
                                           n_permutations=499, seed=42)
        pd.testing.assert_frame_equal(summary, again)
        pd.testing.assert_frame_equal(null, null_again)
        incomplete = universe.copy()
        incomplete.loc[99, "example_feature"] = np.nan
        with self.assertRaises(ValueError):
            run_random_sets(universe=incomplete, features=["example_feature"],
                            n_permutations=9, seed=42)
        with self.assertRaises(ValueError):
            prepare_universe(frame=pd.concat([frame, frame.iloc[:1]]), target_genes=targets,
                             n_length_bins=10, n_gc_bins=10, match_on_gc=True)
        with self.assertRaises(ValueError):
            prepare_universe(frame=frame, target_genes=["NOT_A_GENE"], n_length_bins=10,
                             n_gc_bins=10, match_on_gc=True)
        with tempfile.TemporaryDirectory() as directory:
            base = Path(directory)
            frame.to_csv(base / "features.tsv", sep="\t", index=False)
            pd.DataFrame({"gene_key": targets}).to_csv(base / "genes.tsv", sep="\t", index=False)
            output = base / "run"
            result = main(argv=[
                "--features-tsv", str(base / "features.tsv"),
                "--gene-list-tsv", str(base / "genes.tsv"), "--output-dir", str(output),
                "--n-permutations", "29", "--feature", "example_feature", "--match-on-gc",
            ])
            self.assertEqual(result, 0)
            self.assertTrue((output / "matched_null_complete.tsv.gz").is_file())
            self.assertTrue((output / "matching_strata.tsv").is_file())


if __name__ == "__main__":
    unittest.main()
