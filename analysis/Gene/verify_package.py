"""Verify every packaged file and optionally perform a complete fresh ZIP extraction."""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
from pathlib import Path, PurePosixPath
import stat
import zipfile


def verify_package(*, archive_path: Path, extract_dir: Path | None = None) -> dict:
    """Check ZIP completeness, every CRC and every manifest size and SHA-256 digest.

    Args:
        archive_path: Complete ZIP file to check.
        extract_dir: Optional empty or non-existent directory for full extraction.

    Returns:
        Verified archive hash, entry count and complete content-verification status.

    Raises:
        ValueError: For an incomplete manifest, unsafe paths or mismatched file content.
        zipfile.BadZipFile: For a truncated or invalid archive.
        FileExistsError: If extraction would overwrite existing files.
    """
    with zipfile.ZipFile(file=archive_path) as archive:
        records = archive.infolist()
        names = [record.filename for record in records if not record.is_dir()]
        if len(names) != len(set(names)):
            raise ValueError("Duplicate archive filenames")
        for record in records:
            path = PurePosixPath(record.filename)
            if (path.is_absolute() or ".." in path.parts or "\\" in record.filename
                    or stat.S_ISLNK(record.external_attr >> 16)):
                raise ValueError("Archive contains an unsafe extraction path")
        manifests = [name for name in names if PurePosixPath(name).name == "CHECKSUMS.tsv"]
        if len(manifests) != 1:
            raise ValueError("One complete CHECKSUMS.tsv manifest is required")
        if archive.testzip() is not None:
            raise ValueError("Archive CRC verification failed")
        prefix = str(PurePosixPath(manifests[0]).parent)
        reader = csv.DictReader(f=io.StringIO(archive.read(name=manifests[0]).decode("utf-8")),
                                delimiter="\t")
        if reader.fieldnames != ["relative_path", "size_bytes", "sha256"]:
            raise ValueError("Unexpected checksum manifest columns")
        expected = list(reader)
        expected_names = [prefix+"/"+row["relative_path"] for row in expected]
        if (len(expected_names) != len(set(expected_names))
                or set(expected_names) != set(names)-set(manifests)):
            raise ValueError("The checksum manifest does not account for every archived file")
        for row, name in zip(expected, expected_names):
            data = archive.read(name=name)
            if (len(data) != int(row["size_bytes"])
                    or hashlib.sha256(data).hexdigest() != row["sha256"]):
                raise ValueError(f"Checksum mismatch: {name}")
        if extract_dir is not None:
            if extract_dir.exists() and any(extract_dir.iterdir()):
                raise FileExistsError("The extraction directory must be empty")
            extract_dir.mkdir(parents=True, exist_ok=True)
            archive.extractall(path=extract_dir)
            for row, name in zip(expected, expected_names):
                path = extract_dir / name
                if (not path.is_file() or path.stat().st_size != int(row["size_bytes"])
                        or hashlib.sha256(path.read_bytes()).hexdigest() != row["sha256"]):
                    raise ValueError(f"Extracted-file verification failed: {name}")
    return {"archive": archive_path.name, "bytes": archive_path.stat().st_size,
            "sha256": hashlib.sha256(archive_path.read_bytes()).hexdigest(),
            "files": len(names), "content_files_verified": len(expected),
            "all_crc_checks_passed": True, "all_checksums_passed": True,
            "full_extraction_verified": extract_dir is not None}


def main(*, argv=None) -> int:
    """Verify an archive through explicitly named command-line parameters.

    Args:
        argv: Optional named command-line arguments.

    Returns:
        Zero after the archive and any requested extraction are fully verified.
    """
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, required=True)
    parser.add_argument("--extract-dir", type=Path)
    args = parser.parse_args(args=argv)
    print(json.dumps(verify_package(archive_path=args.archive, extract_dir=args.extract_dir),
                     indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
