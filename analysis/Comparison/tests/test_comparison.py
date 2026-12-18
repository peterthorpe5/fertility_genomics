"""Verify all public comparison functions using malformed records and the fixed release."""

import copy
import gzip
import sys
import tempfile
import unittest
import zipfile
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import analyse
import external
import peptides
import prepare
import records as rec
from records import ROOT


class ComparisonTests(unittest.TestCase):
    """Exercise original inputs, boundary cases and complete publication results."""

    def test_data_checks(self):
        """Reject invalid numeric, key and flag encodings."""
        for item in ["", "-1", "NaN", "inf", "1.2"]:
            with self.assertRaises(ValueError):
                rec.number(value=item, upper=1)
        with self.assertRaises(ValueError):
            rec.key_by(rows=[{"a": 1}] * 2, key="a")
        with self.assertRaises(ValueError):
            rec.flag(value="no")
        with self.assertRaises(ValueError):
            rec.stable(identifier="ENSG1.v1")
        self.assertEqual(rec.stable(identifier="ENSG1.2"), "ENSG1")
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            path = folder / "in.tsv"
            rec.write(path=path, rows=[dict(a=1)])
            rec.manifest(folder=folder)
            rec.manifest(folder=folder, verify=True)
            path.write_text("X\tX\nx\ty\n")
            with self.assertRaises(ValueError):
                rec.manifest(folder=folder, verify=True)
            with self.assertRaises(ValueError):
                rec.table(path=path)
            with self.assertRaises(ValueError):
                rec.write(path=path, rows=[dict(a="x\ty")])
            with self.assertRaises(ValueError):
                prepare.check_sources(source=folder, fetch=False)

    def test_selection(self):
        """Measure share in samples before taking the median, and handle zero expression."""
        tissues = {"testis": ["a", "b", "c"], "other": ["d", "e"]}
        matrix = {"tx": dict(a=1, b=1, c=10, d=0, e=0), "other": dict(a=0, b=3, c=30, d=0, e=1)}
        result, profile = external.measure(tx="tx", matrix=matrix, tissues=tissues)
        self.assertAlmostEqual(result["hpa_testis_share"], 0.25)
        self.assertFalse(result["hpa_pass"])
        self.assertEqual(profile[-1]["zero_gene_samples"], 1)
        self.assertIsNone(
            external.measure(tx="no", matrix=matrix, tissues=tissues)[0]["hpa_pass"]
        )
        self.assertFalse(external.preferred(tpm=1, usage=0.25, other=0.125, rank=3))
        self.assertTrue(external.preferred(tpm=1, usage=0.25, other=0.1249, rank=3))
        self.assertFalse(external.preferred(tpm=20, usage=0.3, other=0, rank=4))
        data = {str(k): "0" for k in range(67)}
        data["Testis"] = "0"
        self.assertIsNone(analyse.gene_summary(row=data)["tau"])
        data["Testis"] = "1"
        self.assertEqual(analyse.gene_summary(row=data)["tau"], 1)
        data["1"] = "1"
        self.assertFalse(analyse.gene_summary(row=data)["gtex_top"])

    def test_release(self):
        """Recompute every output and cross-check all threshold counts."""
        with tempfile.TemporaryDirectory() as temp:
            out = Path(temp) / "results"
            analyse.run(inputs=ROOT / "inputs", output=out)
            for p in (ROOT / "results").glob("*.tsv*"):
                self.assertEqual(rec.table(path=out / p.name), rec.table(path=p))
            with self.assertRaises(ValueError):
                analyse.run(inputs=ROOT / "inputs", output=out)
            rows = rec.table(path=out / "sensitivity.tsv")
            self.assertEqual(
                [
                    [
                        int(r[k])
                        for k in (
                            "core",
                            "dual_panel",
                            "in_core",
                            "outside_core",
                            "both_elsewhere",
                        )
                    ]
                    for r in rows
                ],
                [[770, 79, 14, 65, 49], [304, 30, 7, 23, 19], [177, 8, 2, 6, 6]],
            )
            candidates = rec.table(path=out / "candidates.tsv")
            self.assertEqual(sum(r["hpa_pass"] == "True" for r in candidates), 132)
            self.assertEqual(sum(r["comparison"] == "unavailable" for r in candidates), 1)
            self.assertEqual(
                sum(r["concordant_missed"] == r["hpa_pass"] == "True" for r in candidates), 21
            )
            self.assertEqual(sum(r["hpa_matched"] == "True" for r in candidates), 367)
            self.assertEqual(
                sum(r["dual"] == "True" and r["gtex_le_twofold"] == "True" for r in candidates),
                78,
            )
            cap = next(r for r in candidates if r["symbol"] == "CAPZB")
            self.assertAlmostEqual(float(cap["hpa_testis_share"]), 0.2699901643)
            self.assertEqual(cap["within_gene_peptides"], "2")

    def test_assay_and_rna_boundaries(self):
        """Reject an unlinked mismatch and enforce strict greater than in the main screen."""
        rows = rec.table(path=ROOT / "inputs/transcripts.tsv")
        row = copy.deepcopy(rows[0])
        with self.assertRaises(ValueError):
            analyse.match(tx=row, review={}, genes={}, medians={})
        genes = [
            dict(pxd037531=True, sperm_tpm=v, core=True, restricted=True)
            for v in [0.1, 0.5, 1, 2]
        ]
        sizes, _ = analyse.summaries(genes=genes, rows=[])
        self.assertEqual([r["core"] for r in sizes], [3, 2, 1])

    def test_proteins(self):
        """Check a collapsed I/L collision and reproduce all reference hits."""
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            path = root / "f.gz"
            with gzip.open(path, "wt") as stream:
                stream.write(">p|t|g|x|x|x|x|3\nAIL\n>q|u|h|x|x|x|x|3\nALL\n")
            data = peptides.scan(
                path=path,
                queries=[
                    dict(
                        clean_peptide_sequence="AIL",
                        transcript_id_with_version="t",
                        gene_symbol="G",
                        candidate_protein_id="p",
                    )
                ],
            )
            self.assertEqual((data[0]["exact_genes"], data[0]["il_genes"]), (1, 2))
            peptides.check(inputs=ROOT / "reference", output=root / "report.tsv")
            self.assertEqual(
                (root / "report.tsv").read_bytes(), (ROOT / "reference/check.tsv").read_bytes()
            )
            with gzip.open(path, "wt") as stream:
                stream.write(">p|t|g|x|x|x|x|10\nAIL\n")
            with self.assertRaises(ValueError):
                list(peptides.sequences(path=path))

    def test_prepare(self):
        """Exercise extraction of all same-gene TPMs plus GTF, checksums and sample IDs."""
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            gtf = 'chr1\tA\texon\t3\t9\t.\t+\t.\tgene_id "ENSG1.4"; transcript_id "ENST1.1";\n'
            for v in (43, 47):
                with gzip.open(root / f"gencode.v{v}.gtf.gz", "wt") as stream:
                    stream.write(gtf)
            with zipfile.ZipFile(root / "hpa.zip", "w") as z:
                z.writestr(
                    "h.tsv", "ensgid\tenstid\tTPM.testis.1\tnTPM.testis.1\nENSG1\tENST1\t2\t1\n"
                )
            with zipfile.ZipFile(root / "hpa_samples.zip", "w") as z:
                z.writestr("s.tsv", "Tissue\tHPA sample id\ntestis\t1\n")
            with zipfile.ZipFile(root / prepare.GT, "w") as z:
                z.writestr("g.tsv", "Name\tTestis\nENSG1.2\t1\n")
            for name, file in [
                (prepare.MASTER, "genes.tsv.gz"),
                (prepare.S1, "transcripts.tsv"),
                (prepare.S3, "review.tsv"),
            ]:
                item = rec.table(path=ROOT / "inputs" / file)[0]
                if "gene_id" in item:
                    item.update(gene_id="ENSG1", transcript_id_with_version="ENST1.1")
                rec.write(path=root / name, rows=[item])
            with patch.object(
                prepare, "HASHES", {p.name: rec.checksum(path=p) for p in root.iterdir()}
            ):
                prepare.prepare(source=root, out=root / "out", fetch=False)
            self.assertEqual(rec.table(path=root / "out/models43.tsv")[0]["exons"], "3-9")
            self.assertNotIn("nTPM.testis.1", rec.table(path=root / "out/hpa_tpm.tsv.gz")[0])
