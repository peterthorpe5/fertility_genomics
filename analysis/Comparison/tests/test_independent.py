"""Recalculate reported findings independently from public input tables with pandas."""

import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import compare_models  # noqa: E402
import figures  # noqa: E402
from peptides import sequences  # noqa: E402


class IndependentAudit(unittest.TestCase):
    """Compare separate column-wise calculations with the row-wise release code."""

    def test_gene_matrix(self):
        """Recheck the 68-category medians, tau and each RNA threshold."""
        frame = pd.read_table(ROOT / "inputs/medians.tsv.gz", index_col="Name")
        frame.index = frame.index.str.split(".").str[0]
        obs = pd.read_table(ROOT / "inputs/genes.tsv.gz", index_col="gene_id_base")
        self.assertTrue(obs.index.is_unique)
        med = frame.reindex(obs.index)
        self.assertEqual(med.shape, (8171, 68))
        self.assertEqual(med.isna().sum().sum(), 0)
        other = med.drop(columns="Testis").max(axis=1)
        tau = (1 - med.div(med.max(axis=1), axis=0)).sum(axis=1, min_count=1) / 67
        ref = pd.read_table(ROOT / "results/sensitivity.tsv")
        panel = pd.read_table(ROOT / "inputs/transcripts.tsv", index_col="gene_id")
        panel.index = panel.index.str.split(".").str[0]
        summed = panel.target_gene_median_tpm.gt(panel.max_non_target_gene_median_tpm)
        for row in ref.itertuples():
            dual = obs.in_public_proteome & (obs.sperm_tpm_mean > row.sperm_tpm_gt)
            core = dual & med.Testis.gt(other)
            restricted = core & tau.ge(0.99) & ((med.Testis + 1e-8) / (other + 1e-8)).ge(32)
            extra = (dual & ~core).reindex(panel.index, fill_value=False)
            both = extra & ~summed
            self.assertEqual(
                (dual.sum(), core.sum(), restricted.sum(), extra.sum(), both.sum()),
                (row.dual_genes, row.core, row.restricted, row.outside_core, row.both_elsewhere),
            )
        self.assertEqual(tuple(ref.both_elsewhere), (49, 19, 6))

    def test_hpa(self):
        """Regroup HPA samples independently, using RNA from all available isoforms."""
        data = pd.read_table(ROOT / "inputs/hpa_tpm.tsv.gz", index_col=["ensgid", "enstid"])
        samples = pd.read_table(ROOT / "inputs/samples.tsv")
        ti = samples.set_index("sample").tissue
        indexed = pd.MultiIndex.from_arrays(
            [data.columns.str.split(".").str[-1].astype(int).map(ti), data.columns]
        )
        data.columns = indexed
        scaled = data / (data.groupby(level=0).transform("sum") + 1e-8)
        med = scaled.T.groupby(level=0).median().T
        self.assertEqual(med.shape[1], 40)
        tpm = data.loc[:, "testis"].median(axis=1)
        others = med.drop(columns="testis").max(axis=1)
        rank = med.testis.groupby(level=0).rank(method="min", ascending=False)
        check = (
            (tpm >= 1)
            & (med.testis >= 0.25)
            & (med.testis + 1e-8 >= 2 * (others + 1e-8))
            & (rank <= 3)
        )
        full = pd.read_table(ROOT / "results/candidates.tsv")
        full["tx"] = full.transcript.str.split(".").str[0]
        full = full.set_index(["gene_id", "tx"])
        fixed = full[full.hpa_matched]
        self.assertEqual(full.index.isin(data.index).sum(), 367)
        np.testing.assert_allclose(others.loc[fixed.index], fixed.hpa_other_max_share, atol=1e-12)
        np.testing.assert_allclose(
            med.testis.loc[fixed.index], fixed.hpa_testis_share, atol=1e-12
        )
        np.testing.assert_array_equal(check.loc[fixed.index], fixed.hpa_pass)
        passing = fixed[check.loc[fixed.index]]
        self.assertEqual(len(passing), 132)
        selected = passing[passing.concordant_missed]
        self.assertEqual(len(selected), 21)
        self.assertEqual(selected.cds_class.eq("cds_changing_candidate").sum(), 17)
        self.assertEqual(
            list(selected.loc[selected.within_gene_peptides.gt(0), "symbol"]), ["CAPZB"]
        )
        self.assertEqual(
            set(full.loc[full.dual & full.within_gene_peptides.gt(0), "symbol"]),
            {"CAPZB", "C2orf74"},
        )

    def test_figures(self):
        """Exercise both plots using the released denominators and saved PDF output."""
        with tempfile.TemporaryDirectory() as folder:
            figures.draw(folder=ROOT / "results", output=Path(folder))
            for n in (3, 4):
                contents = (Path(folder) / f"Figure_{n}.pdf").read_bytes()
                self.assertTrue(contents.startswith(b"%PDF"))
                self.assertGreater(len(contents), 10000)

    def test_models(self):
        """Test full sequence concordance and reject a wrong RefSeq identifier."""
        with tempfile.TemporaryDirectory() as tmp:
            output = Path(tmp) / "checks.tsv"
            compare_models.compare(source=ROOT / "reference", output=output)
            self.assertEqual(
                output.read_bytes(), (ROOT / "reference/model_checks.tsv").read_bytes()
            )
            (Path(tmp) / "NM_001282162.1.gb").write_text("wrong record")
            with self.assertRaises(ValueError):
                compare_models.capzb(source=Path(tmp))

    def test_sequence_extension(self):
        """Check whether GENCODE v47 models match the archived human predictions."""
        reference = (ROOT / "reference/reference_proteins.fasta").read_text()
        refs = {
            item.split()[0]: "".join(item.splitlines()[1:])
            for item in reference.split(">")
            if item.strip()
        }
        expected = {
            "ENST00000379349.5": refs["XP_005274495.1"][:185],
            "ENST00000340766.9": refs["NP_001231903.1"],
        }
        hits = {
            t: s
            for p, t, g, s in sequences(path=ROOT / "reference/gencode.v47.pc_translations.fa.gz")
            if t in expected
        }
        self.assertEqual(hits, expected)
        self.assertEqual(len(hits["ENST00000379349.5"]), 185)


if __name__ == "__main__":
    unittest.main()
