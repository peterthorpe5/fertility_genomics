"""Check the manuscript's screenshots, reported shares and peptide intervals."""

import csv
import gzip
import tempfile
import unittest
from pathlib import Path

import pymupdf as fitz
from Explorer import capture_figure, usage_table

BASE = Path(__file__).resolve().parent


class TestExplorerFigure(unittest.TestCase):
    """Exercise the figure script with the saved screenshots and frozen HPA inputs."""

    def test_art(self):
        """Require two independent screenshots and a readable, labelled plate."""
        with tempfile.TemporaryDirectory() as temp:
            work = Path(temp)
            with self.assertRaises(ValueError):
                capture_figure.capture(app=work / "missing.html", output=work)
            with self.assertRaises(ValueError):
                capture_figure.assemble(directory=work, output=work / "test.png")
            with self.assertRaises(FileNotFoundError):
                capture_figure.assemble(directory=work, output=work / "test.pdf")
            capture_figure.assemble(
                directory=BASE / "Explorer", output=work / "paper.pdf"
            )
            with fitz.open(work / "paper.pdf") as doc:
                self.assertEqual(len(doc), 1)
                self.assertEqual(len(doc[0].get_images()), 2)
                self.assertIn("thymus", doc[0].get_text())
                self.assertTrue(all(item[2] >= 4200 for item in doc[0].get_images()))

    def test_usage(self):
        """Verify printed shares and the full per-gene context in S8."""
        with tempfile.TemporaryDirectory() as temp:
            file = Path(temp) / "result.tsv.gz"
            with self.assertRaises(ValueError):
                usage_table.export(base=BASE, output=Path(temp) / "result.gz")
            self.assertEqual(
                usage_table.export(base=BASE / "Comparison", output=file), 153080
            )
            with gzip.open(file, "rt") as stream:
                rows = [
                    r
                    for r in csv.DictReader(stream, delimiter="\t")
                    if r["symbol"] == "CAPZB"
                ]
            self.assertEqual(len(rows), 600)
            shares = {
                (r["hpa_transcript_id"], r["tissue"]): 100 * float(r["median_share"])
                for r in rows
            }
            key = "ENST00000433834"
            alt = "ENST00000264202"
            for k, t, expected in (
                (key, "testis", 27.0),
                (key, "thymus", 2.9),
                (alt, "testis", 61.8),
                (alt, "thymus", 94.3),
            ):
                self.assertEqual(round(shares[k, t], 1), expected)
            self.assertEqual(
                max(
                    (v, t) for (k, t), v in shares.items() if k == key and t != "testis"
                )[1],
                "thymus",
            )

    def test_first_exon(self):
        """Check the peptide junction against the archived human RefSeq record."""
        record = (BASE / "Comparison/reference/NM_001282162.1.gb").read_text()
        self.assertIn("exon            1..518", record)
        self.assertIn("CDS             429..1334", record)
        protein_end = (518 - 429 + 1) // 3
        self.assertEqual(protein_end, 30)
        with (
            BASE
            / "Transcript/supplementary/Table_S8_distinguishing_peptides_within_gene.tsv"
        ).open() as stream:
            rows = [line.strip() for line in stream if line.startswith("CAPZB\t")]
        self.assertEqual(len(rows), 2)
        sequence = "".join(record.split('/translation="')[1].split('"')[0].split())
        self.assertEqual(len(sequence), 301)
        peptides = [r.split("\t")[3] for r in rows]
        coords = sorted(
            (sequence.index(pep) + 1, sequence.index(pep) + len(pep))
            for pep in peptides
        )
        self.assertEqual(coords, [(7, 18), (19, 43)])
        self.assertTrue(
            coords[0][1] <= protein_end and coords[1][0] <= protein_end < coords[1][1]
        )


if __name__ == "__main__":
    unittest.main()
