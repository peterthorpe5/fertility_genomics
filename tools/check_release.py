"""Check release bytes, archived scripts and public study groups without network access."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import logging
import re
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
LOG = logging.getLogger(__name__)
SOURCES = {
    "peterthorpe5/fertility_genomics": ("gene", 83),
    "peterthorpe5/PT_fertility_genomics_transcript": ("transcript", 45),
}


def checked_path(*, root: Path, name: str) -> Path:
    """Resolve a normal file below a study directory.

    Args:
        root: Directory containing the release.
        name: Relative POSIX path from the manifest.

    Returns:
        The file path below the release root.

    Raises:
        ValueError: For an unsafe, missing or non-regular file.
    """
    path = root / name
    if (
        not name
        or Path(name).is_absolute()
        or "\\" in name
        or any(part in {"", ".", "..", ".git"} for part in name.split("/"))
        or not path.is_file()
        or path.is_symlink()
        or not path.resolve().is_relative_to(root.resolve())
    ):
        raise ValueError(f"Unsafe or missing release file: {name}")
    return path


def verify_hashes(*, root: Path, entries: list[tuple[str, str]]) -> int:
    """Validate a non-empty set of unique paths and SHA-256 digests.

    Args:
        root: Directory containing the files.
        entries: Pairs of relative file name and expected digest.

    Returns:
        Number of verified files.

    Raises:
        ValueError: If a digest, path or record is invalid.
    """
    seen = set()
    for name, expected in entries:
        path = checked_path(root=root, name=name)
        if name in seen or not re.fullmatch(r"[0-9a-f]{64}", expected):
            raise ValueError(f"Invalid or repeated record: {name}")
        if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
            raise ValueError(f"Checksum mismatch: {name}")
        seen.add(name)
    if not seen:
        raise ValueError("Empty checksum list")
    return len(seen)


def table(*, path: Path) -> list[dict[str, str]]:
    """Read a rectangular UTF-8 TSV with a unique header.

    Args:
        path: Source table.

    Returns:
        Rows keyed by column name.

    Raises:
        ValueError: For missing, ragged or ambiguous records.
    """
    with path.open(mode="r", encoding="utf-8", newline="") as source:
        reader = csv.DictReader(f=source, delimiter="\t", strict=True)
        names = reader.fieldnames or []
        rows = list(reader)
    if (
        not rows
        or len(set(names)) != len(names)
        or any(None in row or None in row.values() for row in rows)
    ):
        raise ValueError(f"Malformed table: {path}")
    return rows


def check_archive(*, root: Path) -> int:
    """Match every original script to its source path and stored hash.

    Args:
        root: Repository root.

    Returns:
        Number of verified scripts.

    Raises:
        ValueError: If a source, count, path, Git mode or file digest is wrong.
    """
    rows = table(path=root / "original/SCRIPTS.tsv")
    expected = {key: spec[1] for key, spec in SOURCES.items()}
    if Counter(row["source_repository"] for row in rows) != expected:
        raise ValueError("Unexpected number of archived scripts")
    entries = []
    for row in rows:
        folder = SOURCES[row["source_repository"]][0]
        name = row["current_path"]
        if (
            name != f"original/{folder}/{row['original_path']}"
            or row["git_mode"] not in {"100644", "100755"}
            or not re.fullmatch(r"[0-9a-f]{40}", row["source_commit"])
        ):
            raise ValueError(f"Invalid inventory record: {name}")
        entries.append((name, row["sha256"]))
    return verify_hashes(root=root, entries=entries)


def check_groups(*, root: Path) -> None:
    """Cross-check study counts and identities across the tables and explorer.

    Args:
        root: Repository root.

    Raises:
        ValueError: If an assay, group, sample or identifier differs.
    """
    base = root / "supplementary"
    comparison = base / "Comparison_tables"
    transcripts = base / "Transcript_tables"
    settings = json.loads(
        (root / "analysis/Gene/results/analysis_settings.json").read_text(
            encoding="utf-8"
        )
    )
    if (settings["public_proteome_accession"], settings["rna_library"]) != (
        "PXD037531",
        "GSM987942",
    ):
        raise ValueError("Check the public sperm assays")
    genes = table(path=root / "explorer/genes/data/genes.tsv")
    flags = ("rna", "protein", "core", "strict", "tractable")
    if len(genes) != 8171 or len({g["symbol"] for g in genes}) != len(genes):
        raise ValueError("Check gene identifiers")
    if [sum(g[key] == "True" for g in genes) for key in flags] != [
        4306,
        5893,
        770,
        199,
        609,
    ]:
        raise ValueError("Check gene sets")
    samples = table(path=root / "analysis/Comparison/inputs/samples.tsv")
    counts = Counter(r["tissue"] for r in samples)
    if (
        len(samples),
        len({r["sample"] for r in samples}),
        len(counts),
        counts["testis"],
    ) != (186, 186, 40, 10):
        raise ValueError("Check the HPA sample list")
    data = table(path=comparison / "candidates.tsv")
    strict = table(path=transcripts / "Table_S1_strict_candidates.tsv")
    review = table(path=transcripts / "Table_S2_public_review_set.tsv")
    if len(data) != 371 or len(strict) != 371 or len(review) != 198:
        raise ValueError("Check transcript selection")
    if len({row["gene_id"] for row in data}) != 371:
        raise ValueError("Repeated gene in transcript panel")
    for records, group in (
        (strict, data),
        (review, [r for r in data if r["reviewed"] == "True"]),
    ):
        if {(r["gene_id"], r["transcript_id_with_version"]) for r in records} != {
            (r["gene_id"], r["transcript"]) for r in group
        }:
            raise ValueError("Transcript identifiers disagree")
    dual = [r for r in data if r["dual"] == "True"]
    outside = [r for r in dual if r["in_core"] == "False"]
    concordant = [r for r in outside if r["concordant_missed"] == "True"]
    matched = [r for r in concordant if r["hpa_matched"] == "True"]
    repeated = [r for r in matched if r["hpa_pass"] == "True"]
    if [len(group) for group in (dual, outside, concordant, matched, repeated)] != [
        79,
        65,
        49,
        46,
        21,
    ]:
        raise ValueError("Check the comparison denominators")
    output = table(path=comparison / "replicated_usage_21.tsv")
    if len(output) != 21 or {r["transcript"] for r in output} != {
        r["transcript"] for r in repeated
    }:
        raise ValueError(
            "The replicated transcript list disagrees with the full comparison"
        )
    if (root / "index.html").read_bytes() != (
        root / "Sperm_Genomics.html"
    ).read_bytes():
        raise ValueError("The two download addresses must serve the same explorer")


def check(*, root: Path) -> None:
    """Verify a complete study snapshot and log a concise summary.

    Args:
        root: Root of the extracted repository.

    Raises:
        ValueError: If the manifest or a cross-check fails.
    """
    lines = (root / "SHA256SUMS").read_text(encoding="utf-8").splitlines()
    entries = []
    for line in lines:
        digest, name = line.split("  ", 1)
        entries.append((name, digest))
    files = verify_hashes(root=root, entries=entries)
    scripts = check_archive(root=root)
    check_groups(root=root)
    LOG.info("Verified %d listed files and %d archived scripts.", files, scripts)
    LOG.info(
        "8,171 genes, 770 core, 371 transcripts, 198 reviewed and 21 with repeated usage."
    )


def main(*, argv: list[str] | None = None) -> int:
    """Run checks and return a non-zero exit status for invalid data.

    Args:
        argv: Optional arguments for tests.

    Returns:
        Zero for a verified snapshot or one for a failed check.
    """
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    args = parser.parse_args(args=argv)
    try:
        check(root=args.root)
    except (OSError, ValueError, KeyError, csv.Error) as error:
        LOG.error("Verification stopped. %s", error)
        return 1
    return 0


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    raise SystemExit(main())
