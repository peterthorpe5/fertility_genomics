"""Check parsing, the study totals, profile alignment and offline assembly."""

import csv
import json
import tempfile
import unittest
from pathlib import Path

from build import (
    ROOT,
    build,
    catalogue,
    read_profiles,
    read_table,
    safe_json,
    typed_value,
)


class BuildTests(unittest.TestCase):
    """Exercise both release inputs and malformed substitutes."""

    def test_types(self) -> None:
        """Preserve missing values, identifiers and true negative measurements."""
        for key in ("sperm", "tm", "review_rank", "unique", "peptides"):
            self.assertIsNone(typed_value(field=key, text=""))
        self.assertIs(typed_value(field="basic", text="0"), False)
        self.assertIs(typed_value(field="rna", text="True"), True)
        self.assertEqual(typed_value(field="id", text="001"), "001")
        self.assertEqual(typed_value(field="log2", text="-2.5"), -2.5)
        self.assertEqual(typed_value(field="sperm", text="0"), 0)

    def test_invalid_types(self) -> None:
        """Reject implausible observations before building an app."""
        cases = (
            ("rna", "maybe"), ("tau", "1.01"), ("testis", "-2"), ("usage", "NaN"),
            ("sperm", "inf"), ("other", ""), ("protein", ""),
        )
        for key, value in cases:
            with self.subTest(key=key, value=value), self.assertRaises(ValueError):
                typed_value(field=key, text=value)

    def test_bad_tables(self) -> None:
        """Reject invalid headers, duplicate keys, missing keys and short rows."""
        cases = (
            "", "x\ny\nz\n", "id\tid\na\tb\n", "id\nx\nx\n",
            "id\tname\n\tone\nb\ttwo\n", "id\tname\nx\ny\n",
        )
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "input.tsv"
            for table in cases:
                path.write_text(table, encoding="utf-8")
                with self.subTest(table=table), self.assertRaises(ValueError):
                    read_table(path=path, expected=2)
            path.write_text("id\textra\nA\t1\nB\t2\n", encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "Unexpected or missing"):
                read_table(path=path, expected=2, allowed=frozenset({"id"}))

    def test_profiles(self) -> None:
        """Match every gene and independently compare the seven figure profiles."""
        data = catalogue()
        self.assertEqual(len(data["genes"]["rows"]), 8171)
        self.assertEqual(len(data["transcripts"]["rows"]), 371)
        profiles = data["profiles"]
        self.assertEqual(len(profiles["labels"]), 68)
        self.assertEqual(len(profiles["values"]), 8171)
        with (ROOT / "data/tissues.tsv").open(encoding="utf-8") as handle:
            examples = list(csv.DictReader(handle, delimiter="\t"))
        self.assertEqual(len(examples), 7)
        for example in examples:
            observed = profiles["values"][example["ensembl_gene_id"]]
            for index, label in enumerate(profiles["labels"]):
                self.assertAlmostEqual(observed[index], float(example[label]), places=6)

    def test_profile_checks(self) -> None:
        """Check reversed columns, ID versions, duplicates and missing data."""
        with (ROOT / "data/tissues.tsv").open(encoding="utf-8") as handle:
            labels = next(csv.reader(handle, delimiter="\t"))[2:][::-1]
        header = "Name\t" + "\t".join(labels) + "\n"
        row = "ENSG1.2\t" + "\t".join(
            "4" if label == "Testis" else "2" for label in labels
        ) + "\n"
        genes = {"fields": ["id", "testis", "other"], "rows": [["ENSG1", 4, 2]]}
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "matrix.tsv"
            path.write_text(header + row, encoding="utf-8")
            result = read_profiles(path=path, genes=genes)
            self.assertEqual(result["values"]["ENSG1"].count(4), 1)
            for bad in (
                header + row * 2,
                header + row.replace("ENSG1", "ENSG2"),
                header + row.replace("\t4", "\t3"),
                header + row.replace("\t2", "\t-1"),
                header + row.replace("\t2", "\tNaN"),
                header + "ENSG1\t1\n",
                header.replace("Testis", "Other") + row,
            ):
                path.write_text(bad, encoding="utf-8")
                with self.assertRaises(ValueError):
                    read_profiles(path=path, genes=genes)

    def test_embedded_data(self) -> None:
        """Retain literal markup as JSON without terminating the data block."""
        data = {"text": "</script><img>&τ"}
        encoded = safe_json(data=data)
        self.assertNotIn("<", encoded)
        self.assertNotIn("&", encoded)
        self.assertEqual(json.loads(encoded), data)
        with self.assertRaises(ValueError):
            safe_json(data=float("nan"))

    def test_build(self) -> None:
        """Check a clean, offline rebuild against the supplied release."""
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "app.html"
            with self.assertRaises(ValueError):
                build(destination=path.with_suffix(".tsv"))
            build(destination=path)
            html = path.read_text(encoding="utf-8")
            self.assertEqual(html, (ROOT / "index.html").read_text(encoding="utf-8"))
            self.assertNotIn("<script src=", html)
            self.assertNotIn("fetch(", html)
            self.assertNotIn("@@CATALOGUE@@", html)
            self.assertIn("PXD037531", html)
            self.assertIn("GSM987942", html)
            self.assertEqual(html.count("data:font/ttf;base64,"), 2)
