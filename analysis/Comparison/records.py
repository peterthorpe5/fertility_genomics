"""Strict, deterministic table I/O for the human sperm multi-omics comparison."""

from __future__ import annotations

import csv
import gzip
import hashlib
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parent
EPS = 1e-8
LIMITS = (0.1, 0.5, 1.0)


def require(*, valid: bool, message: str) -> None:
    """Raise a data error on a violated invariant, including in optimised Python."""
    if not valid:
        raise ValueError(message)


def checksum(*, path: Path) -> str:
    """Return a streaming SHA-256 digest for a file."""
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def number(*, value: str | float, upper: float = math.inf) -> float:
    """Parse a finite, non-negative measurement, rejecting missing and out-of-range values."""
    result = float(value)
    require(
        valid=math.isfinite(result) and 0 <= result <= upper,
        message=f"Invalid measurement {value!r}, allowed range 0 to {upper}",
    )
    return result


def flag(*, value: str) -> bool:
    """Read a strictly encoded Boolean value."""
    require(valid=value in {"True", "False"}, message=f"Invalid Boolean {value!r}")
    return value == "True"


def table(*, path: Path) -> list[dict]:
    """Read a small UTF-8 TSV with a single header and no ragged lines."""
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t", strict=True)
        fields = reader.fieldnames or []
        require(
            valid=bool(fields) and len(set(fields)) == len(fields) and "" not in fields,
            message=f"Missing or repeated headers in {path}",
        )
        rows = list(reader)
    require(
        valid=bool(rows) and all(None not in r and None not in r.values() for r in rows),
        message=f"Empty table or incomplete line in {path}",
    )
    return rows


def key_by(*, rows: list[dict], key: str) -> dict[str, dict]:
    """Index a table, failing on missing or repeated keys rather than choosing a match."""
    result = {}
    for row in rows:
        name = row[key]
        require(
            valid=bool(name) and name not in result, message=f"Missing or repeated {key} {name}"
        )
        result[name] = row
    return result


def write(*, path: Path, rows: list[dict]) -> None:
    """Write one UTF-8 TSV, optionally compressed with a fixed gzip timestamp."""
    require(valid=bool(rows), message=f"Refusing empty output {path}")
    keys = rows[0].keys()
    require(valid=all(row.keys() == keys for row in rows), message=f"Ragged output {path}")
    with path.open("wb") as out:
        buffer = (
            gzip.GzipFile(filename="", fileobj=out, mode="wb", mtime=0)
            if (path.suffix == ".gz")
            else out
        )
        try:
            for values in [keys, *(row.values() for row in rows)]:
                fields = ["" if x is None else str(x) for x in values]
                require(
                    valid=not any(set(x).intersection('\t\n\r"') for x in fields),
                    message=f"Unsafe field in {path.name}",
                )
                buffer.write(("\t".join(fields) + "\n").encode("utf-8"))
        finally:
            if buffer is not out:
                buffer.close()


def stable(*, identifier: str) -> str:
    """Strip an Ensembl numeric suffix while preserving any other identifier suffix."""
    base, sep, suffix = identifier.partition(".")
    if sep:
        require(valid=suffix.isdigit(), message=f"Unexpected identifier {identifier}")
    return base


def manifest(*, folder: Path, verify: bool = False) -> None:
    """Create or verify hashes for a complete TSV directory."""
    dest = folder / "SHA256SUMS"
    paths = sorted(p for p in folder.glob("*.tsv*") if p.is_file())
    require(valid=bool(paths), message=f"No data in {folder}")
    content = "".join(f"{checksum(path=p)}  {p.name}\n" for p in paths)
    if verify:
        require(
            valid=dest.read_text(encoding="utf-8") == content,
            message=f"Checksum mismatch or missing file in {folder}",
        )
    else:
        dest.write_text(content, encoding="utf-8", newline="\n")
