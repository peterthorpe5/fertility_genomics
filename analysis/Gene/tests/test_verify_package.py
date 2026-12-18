"""Reject truncated, incomplete or mismatched archives before delivery."""

import hashlib
from pathlib import Path
import tempfile
import unittest
import zipfile

from verify_package import main, verify_package


class PackageVerificationTests(unittest.TestCase):
    """Exercise full extraction, truncation and missing-content detection."""

    def test_complete_archive_and_extraction(self):
        """A complete archive extracts and every declared byte matches its checksum."""
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            path = root / "complete.zip"
            data = b"Complete public results.\n"
            checksum = hashlib.sha256(data).hexdigest()
            manifest = "relative_path\tsize_bytes\tsha256\n"+f"README.txt\t{len(data)}\t{checksum}\n"
            with zipfile.ZipFile(file=path, mode="w") as archive:
                archive.writestr(zinfo_or_arcname="Bundle/README.txt", data=data)
                archive.writestr(zinfo_or_arcname="Bundle/CHECKSUMS.tsv", data=manifest)
            result = verify_package(archive_path=path, extract_dir=root / "extracted")
            self.assertEqual(result["files"], 2)
            self.assertTrue(result["full_extraction_verified"])
            self.assertEqual((root / "extracted/Bundle/README.txt").read_bytes(), data)
            self.assertEqual(main(argv=["--archive", str(path)]), 0)
            with self.assertRaises(FileExistsError):
                verify_package(archive_path=path, extract_dir=root / "extracted")

    def test_truncated_archive_is_rejected(self):
        """Missing end-of-directory bytes produce a hard failure."""
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "truncated.zip"
            with zipfile.ZipFile(file=path, mode="w") as archive:
                archive.writestr(zinfo_or_arcname="file.txt", data=b"public data")
            path.write_bytes(data=path.read_bytes()[:-30])
            with self.assertRaises(zipfile.BadZipFile):
                verify_package(archive_path=path)

    def test_manifest_must_cover_every_file(self):
        """Unlisted or missing files cannot be presented as a complete package."""
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "incomplete.zip"
            with zipfile.ZipFile(file=path, mode="w") as archive:
                archive.writestr(zinfo_or_arcname="Bundle/data.tsv", data=b"a\tb\n")
                archive.writestr(zinfo_or_arcname="Bundle/CHECKSUMS.tsv",
                                 data="relative_path\tsize_bytes\tsha256\n")
            with self.assertRaises(ValueError):
                verify_package(archive_path=path)

    def test_incorrect_hash_is_rejected(self):
        """Even a valid ZIP with altered content fails the independent SHA-256 check."""
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "changed.zip"
            with zipfile.ZipFile(file=path, mode="w") as archive:
                archive.writestr(zinfo_or_arcname="Bundle/data.tsv", data=b"a\tb\n")
                archive.writestr(zinfo_or_arcname="Bundle/CHECKSUMS.tsv",
                                 data="relative_path\tsize_bytes\tsha256\ndata.tsv\t4\twrong\n")
            with self.assertRaises(ValueError):
                verify_package(archive_path=path)


if __name__ == "__main__":
    unittest.main()
