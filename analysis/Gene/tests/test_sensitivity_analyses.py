"""Check sensitivity analyses at threshold boundaries and against the frozen results."""

import json
from pathlib import Path
import sys
import tempfile
import unittest

import pandas as pd

ANALYSIS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ANALYSIS))

from public_analysis import MAIN_GENOMIC_SETS, chromosome_tests
from sensitivity_analyses import (
    SUPPLEMENT,
    chromosome_background_counts,
    main,
    rna_threshold_counts,
    workbook_payload,
)


class SensitivityTests(unittest.TestCase):
    """Exercise the fixed eligibility rules, alternative universe and saved tables."""

    def test_strictly_greater_than_cutoffs(self):
        """TPM at a cut-off is excluded and non-candidates are never added."""
        master = pd.DataFrame(data={
            "sperm_tpm_mean": [0.1, 0.5, 1.0, 1.01, None, 1.5],
            "in_core_candidates": [False, True, True, True, False, False],
            "in_strict_candidates": [False, False, True, True, False, False],
        })
        counts = rna_threshold_counts(master=master)
        self.assertEqual(counts.core_candidates.tolist(), [3, 2, 1])
        self.assertEqual(counts.strict_candidates.tolist(), [2, 2, 1])
        master.loc[0, "in_core_candidates"] = True
        with self.assertRaisesRegex(ValueError, "starting filter"):
            rna_threshold_counts(master=master)

    def test_background_excludes_unobserved_targets_and_non_targets(self):
        """Counts and correction use only eligible genomic features in each background."""
        universe = pd.DataFrame(data={
            "gene_key": ["a", "B", "C", "D", "E", "F"],
            "gene_id": [str(index) for index in range(6)],
            "Chromosome": ["chr1", "chr2", "chr1", "chr2", "chr1", "chr2"],
        })
        master = pd.DataFrame(data={"gene_key": [" A ", "B", "c", "D", "UNMAPPED"]})
        keys = (*MAIN_GENOMIC_SETS, "clinvar_high_confidence",
                "clinvar_high_confidence_pathogenic")
        sets = {key: ["A", "B", "E"] for key in keys}
        primary = chromosome_tests(sets=sets, universe=universe)
        tests = chromosome_background_counts(
            master=master, universe=universe, sets=sets, primary=primary.iloc[::-1],
        )
        self.assertEqual(tests.groupby("background").size().tolist(), [168, 168])
        observed = tests.loc[tests.background.eq("Publicly observed genes")]
        self.assertEqual(observed.n_mapped_symbols.unique().tolist(), [2])
        self.assertEqual(observed.n_universe.unique().tolist(), [4])
        self.assertEqual(observed.iloc[0][["a", "b", "c", "d"]].tolist(), [1, 1, 1, 1])
        with self.assertRaisesRegex(ValueError, "No public molecular genes"):
            chromosome_background_counts(master=master.iloc[[-1]], universe=universe,
                                         sets=sets, primary=primary)

    def test_workbook_preserves_very_small_probabilities(self):
        """Numeric values retain precision and infinite/undefined odds have labels."""
        rna = pd.DataFrame(data={"sperm_rna_tpm_above": [0.1], "core_candidates": [3],
                                "strict_candidates": [2]})
        chromosome = pd.DataFrame(data={"set_id": ["example", "example"],
                                       "odds_ratio": [float("inf"), None],
                                       "fisher_p": [1e-80, 1.0]})
        payload = workbook_payload(rna=rna, chromosomes=chromosome)
        self.assertEqual(payload["filename"], SUPPLEMENT)
        self.assertEqual(payload["sheets"][1]["data"], [[0.1, 3, 2]])
        self.assertEqual(payload["sheets"][2]["columns"], ["Odds ratio", "Fisher P"])
        self.assertEqual(payload["sheets"][2]["data"], [["Inf", 1e-80], [None, 1.0]])
        json.dumps(payload, allow_nan=False)

    def test_frozen_outputs_reproduce_reported_results(self):
        """The released data reproduce each stated count and chromosome conclusion."""
        with tempfile.TemporaryDirectory() as directory:
            out = Path(directory)
            self.assertEqual(main(argv=[
                "--analysis-dir", str(ANALYSIS), "--output-dir", directory,
            ]), 0)
            rna = pd.read_csv(filepath_or_buffer=out / "rna_threshold_sensitivity.tsv",
                             sep="\t")
            self.assertEqual(rna.core_candidates.tolist(), [770, 304, 177])
            self.assertEqual(rna.strict_candidates.tolist(), [199, 104, 73])
            tests = pd.read_csv(filepath_or_buffer=out / "chromosome_background_sensitivity.tsv",
                               sep="\t")
            self.assertEqual(tests.groupby("background").size().tolist(), [168, 168])
            self.assertTrue(tests[["a", "b", "c", "d"]].sum(axis=1).eq(tests.n_universe).all())
            candidates = tests.loc[
                tests.set_id.isin(["strict_candidates", "tractable_candidates"])
                & tests.bh_q_all_168.lt(0.05) & tests.odds_ratio.gt(1)
            ]
            self.assertEqual(candidates[["background", "set_id", "chromosome"]].values.tolist(),
                             [["All GENCODE features", "strict_candidates", "9"],
                              ["All GENCODE features", "strict_candidates", "X"],
                              ["All GENCODE features", "tractable_candidates", "17"],
                              ["All GENCODE features", "tractable_candidates", "19"],
                              ["Publicly observed genes", "strict_candidates", "X"]])


if __name__ == "__main__":
    unittest.main()
