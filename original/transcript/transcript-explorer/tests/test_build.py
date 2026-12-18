"""Regression tests for the published inputs and offline HTML builder."""

import json
import re
import shutil
import tempfile
import unittest
from pathlib import Path

import build


class InputTests(unittest.TestCase):
    """Check integrity, provenance and field parsing."""

    def test_records(self):
        """Distinguish an unavailable result from zero matches."""
        study = build.catalogue()
        entries = study["items"]
        self.assertEqual(len(entries), 371)
        self.assertEqual(len({x["id"] for x in entries}), 371)
        self.assertEqual(sum(x["review"] for x in entries), 198)
        self.assertEqual(sum(x["sperm"] for x in entries), 207)
        self.assertEqual(sum(x["peptides"] is None for x in entries), 173)
        self.assertEqual(sum(x["peptides"] == [] for x in entries), 55)
        self.assertEqual(sum(len(x["peptides"] or []) for x in entries), 1857)
        self.assertEqual(sum(x["unique"] or 0 for x in entries), 16)
        self.assertEqual(len(study["models"]), 4)

    def test_inputs(self):
        """Reject non-finite values, invalid flags and malformed tissue lists."""
        self.assertTrue(build.flag(raw="1"))
        self.assertFalse(build.flag(raw="False"))
        self.assertEqual(build.number(raw="-0.2", signed=True), -0.2)
        for bad in ("NaN", "inf", "-1", ""):
            with self.assertRaises(ValueError):
                build.number(raw=bad)
        for bad in ("", "0.1", "unknown"):
            with self.assertRaises(ValueError):
                build.flag(raw=bad)
        self.assertEqual(build.tissue_values(raw="A:1;B:2;C:3;D:4;E:5")[-1], ["E", 5])
        for bad in ("", "A:1", "A:1;A:1;C:1;D:1;E:1"):
            with self.assertRaises(ValueError):
                build.tissue_values(raw=bad)

    def test_table_validation(self):
        """Reject duplicate headers and missing or surplus fields."""
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "rows.tsv"
            for line in ("A\tA\n1\t2", "A\tB\n1", "A\n1\t2", "A\n1\n2"):
                path.write_text(line, encoding="utf-8")
                with self.assertRaises(ValueError):
                    build.rows(path=path, count=1)

    def test_joins(self):
        """Reject inconsistent annotations, RNA support and candidate identity."""
        row = build.rows(path=next(build.DATA.glob("Table_S1_*.tsv")), count=371)[0]
        extras = build.rows(path=build.DATA / "gene_annotations.tsv", count=371)
        extra = next(x for x in extras if x["transcript"] == row[build.TX])
        item = build.candidate(source=row, extra=extra)
        self.assertEqual(item["tx"], row[build.TX])
        with self.assertRaises(ValueError):
            build.candidate(source=row, extra={**extra, "id": "wrong"})
        for key, value in (("target_median_tpm", "0"), ("in_sperm_rna", str(not item["rna"])),
                           ("gencode_transcript_type", "noncoding")):
            with self.assertRaises(ValueError):
                build.candidate(source={**row, key: value}, extra=extra)

    def test_comparisons(self):
        """Reject spurious alternate transcripts and impossible interval sums."""
        table = build.rows(path=next(build.DATA.glob("Table_S4_*.tsv")), count=198)
        self.assertEqual(sum(build.comparison(source=x)["distinct"] for x in table), 197)
        row = next(x for x in table if x[build.TX] != x["final_reference_transcript_id"])
        with self.assertRaises(ValueError):
            build.comparison(source={**row, "shared_cds_bp": "999999"})
        with self.assertRaises(ValueError):
            build.comparison(source={**row, "final_reference_transcript_id": row[build.TX]})

    def test_peptide_linkage(self):
        """Fail on duplicate sequences or an incorrect protein ID."""
        peptide = build.rows(path=next(build.DATA.glob("Table_S7_*.tsv")), count=1857)[0]
        tx = peptide[build.TX]
        item = {"review": True, "protein_id": peptide["candidate_protein_id"], "peptides": []}
        with self.assertRaises(ValueError):
            build.link_peptides(records={tx: item}, tables={7: [peptide, peptide]})
        mutated = {**peptide, "candidate_protein_id": "unrelated"}
        with self.assertRaises(ValueError):
            build.link_peptides(records={tx: item}, tables={7: [mutated]})

    def test_fingerprints(self):
        """Fail closed on edited input data."""
        with tempfile.TemporaryDirectory() as temp:
            folder = Path(temp) / "data"
            shutil.copytree(build.DATA, folder)
            (folder / "gene_annotations.tsv").write_bytes(b"damaged")
            with self.assertRaisesRegex(ValueError, "checksum"):
                build.catalogue(folder=folder)

    def test_safe_json(self):
        """Do not permit embedded strings to close the JSON script element."""
        source = {"key": "<script> & </script>"}
        output = build.encode(data=source)
        self.assertNotIn("<", output)
        self.assertEqual(json.loads(output), source)
        with self.assertRaises(ValueError):
            build.encode(data=[float("nan")])

    def test_standalone_build(self):
        """Verify deterministic offline assembly and embedded data."""
        with tempfile.TemporaryDirectory() as temp:
            output = Path(temp) / "app.html"
            with self.assertRaises(ValueError):
                build.build(output=output.with_suffix(".txt"))
            build.build(output=output)
            html = output.read_text(encoding="utf-8")
            self.assertNotRegex(html, r'<script[^>]+src=|<link[^>]+stylesheet|@@\w+@@')
            embed = re.search(r'<script id="data" type="application/json">(.+?)</script>', html)
            self.assertEqual(json.loads(embed.group(1)), build.catalogue())
            release = build.ROOT / "Transcript_Isoforms.html"
            self.assertEqual(output.read_bytes(), release.read_bytes())


if __name__ == "__main__":
    unittest.main()
