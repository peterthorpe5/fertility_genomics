"""Tests of the offline checks and their failure paths."""

import hashlib
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import check_release as release


class ReleaseTests(unittest.TestCase):
    """Exercise manifest, study and archive checks on real and synthetic inputs."""

    def test_complete_study(self):
        """Every tracked study item passes the default command."""
        self.assertEqual(release.main(argv=[]), 0)
        self.assertEqual(release.check_archive(root=release.ROOT), 128)

    def test_unsafe_and_incomplete_files(self):
        """Reject unsafe paths, duplicates, missing data and altered bytes."""
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "example").write_bytes(b"content")
            good = ("example", hashlib.sha256(b"content").hexdigest())
            self.assertEqual(release.verify_hashes(root=root, entries=[good]), 1)
            for path in ("missing", "../example", "/etc/hosts", ".git/config", ""):
                with self.subTest(path=path), self.assertRaises(ValueError):
                    release.checked_path(root=root, name=path)
            for bad in (
                [],
                [good, good],
                [("example", "0" * 64)],
                [("example", "unknown")],
            ):
                with self.subTest(records=bad), self.assertRaises(ValueError):
                    release.verify_hashes(root=root, entries=bad)
            with self.assertLogs(release.LOG, level="ERROR"):
                self.assertEqual(release.main(argv=["--root", tmp]), 1)

    def test_ragged_table(self):
        """Ambiguous headers and incomplete TSV rows fail closed."""
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "example.tsv"
            for text in ("a\tb\n1\n", "a\ta\n1\t2\n", "a\n"):
                path.write_text(text, encoding="utf-8")
                with self.assertRaises(ValueError):
                    release.table(path=path)

    def test_wrong_script_count(self):
        """The archive is incomplete when even one script is missing."""
        rows = release.table(path=release.ROOT / "original/SCRIPTS.tsv")
        with (
            patch.object(release, "table", return_value=rows[:-1]),
            self.assertRaisesRegex(ValueError, "archived scripts"),
        ):
            release.check_archive(root=release.ROOT)

    def test_renamed_original(self):
        """A changed path cannot inherit another script's checksum."""
        rows = release.table(path=release.ROOT / "original/SCRIPTS.tsv")
        rows[0]["original_path"] = "another.py"
        with (
            patch.object(release, "table", return_value=rows),
            self.assertRaisesRegex(ValueError, "inventory record"),
        ):
            release.check_archive(root=release.ROOT)

    def test_wrong_assay(self):
        """The expected sperm assays are part of the release contract."""
        with (
            patch.object(
                release.json,
                "loads",
                return_value={
                    "public_proteome_accession": "unknown",
                    "rna_library": "GSM987942",
                },
            ),
            self.assertRaisesRegex(ValueError, "public sperm assays"),
        ):
            release.check_groups(root=release.ROOT)


if __name__ == "__main__":
    unittest.main()
