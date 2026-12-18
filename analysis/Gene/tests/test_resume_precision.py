"""Regression check for the saved Monte Carlo strata used by a resumed run."""

import shutil
import tempfile
import unittest
from pathlib import Path

import pandas as pd
from public_analysis import MAIN_GENOMIC_SETS, genomic_randomisation


class ResumePrecisionTests(unittest.TestCase):
    """Rebuild the combined test families without repeating the draws."""

    def test_saved_strata_reproduce_the_published_table(self):
        """Reload all ten summaries and compare the full-precision TSV byte for byte."""
        results = Path(__file__).resolve().parents[1] / "results"
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary)
            for group in MAIN_GENOMIC_SETS:
                for run in ("primary", "recombination"):
                    relative = Path("nulls") / group / run / "summary.tsv"
                    (output / relative).parent.mkdir(parents=True, exist_ok=True)
                    shutil.copyfile(src=results / relative, dst=output / relative)
            combined = genomic_randomisation(
                sets={},
                universe=pd.DataFrame(data={"recomb_tss_pm_50000_mean": []}),
                output_dir=output,
                n_permutations=10000,
                seed=20261106,
            )
            observed = combined.to_csv(sep="\t", index=False, lineterminator="\n")
            expected = (results / "genomic_randomisation.tsv").read_text(
                encoding="utf-8"
            )
            self.assertEqual(observed, expected)


if __name__ == "__main__":
    unittest.main()
