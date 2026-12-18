"""Validate typed scientific supplement payloads before workbook export."""

from pathlib import Path
import unittest

import numpy as np
import pandas as pd

from prepare_workbooks import sheet_payload, workbook_payloads


class WorkbookPayloadTests(unittest.TestCase):
    """Check complete record counts, missing-value semantics and data separation."""

    def test_typed_missing_values(self):
        """Missing observations remain null rather than becoming fabricated zero values."""
        result = sheet_payload(name="Test", frame=pd.DataFrame({"value": [1., np.nan]}))
        self.assertEqual(result["data"], [[1.0], [None]])
        tiny = sheet_payload(name="Probabilities", frame=pd.DataFrame({"p": [1.49749e-18]}))
        self.assertEqual(tiny["data"][0][0], 1.49749e-18)
        self.assertGreater(tiny["data"][0][0], 0)
        with self.assertRaises(ValueError):
            sheet_payload(name="a" * 32, frame=pd.DataFrame({"a": [1]}))
        with self.assertRaises(ValueError):
            sheet_payload(name="Test", frame=pd.DataFrame([[1, 2]], columns=["a", "a"]))

    def test_complete_public_supplements(self):
        """All public observations and every retained statistical test reach the supplements."""
        root = Path(__file__).resolve().parents[1]
        books = workbook_payloads(input_dir=root / "inputs", results_dir=root / "results")
        self.assertEqual(len(books), 4)
        self.assertEqual(len(books[0]["sheets"][0]["data"]), 8171)
        functional = {sheet["name"]: sheet for sheet in books[1]["sheets"]}
        self.assertEqual(len(functional["Reproductive_reference"]["data"]), 283)
        self.assertEqual(len(functional["GO_all_tests"]["data"]), 20100)
        self.assertEqual(len(books[2]["sheets"][0]["data"]), 168)
        self.assertEqual(len(books[3]["sheets"][0]["data"]), 50)
        self.assertFalse(any("internal" in column.lower()
                             for book in books for sheet in book["sheets"]
                             for column in sheet["columns"]))


if __name__ == "__main__":
    unittest.main()
