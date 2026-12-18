"""Build a single offline application with five linked research views."""

from __future__ import annotations

import argparse
import base64
import csv
import gzip
import hashlib
import json
import logging
import subprocess
import sys
import tempfile
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def read(*, data: Path, name: str) -> list[dict]:
    """Read one packaged UTF-8 TSV, rejecting ragged input."""
    opener = gzip.open if name.endswith(".gz") else open
    with opener(data / name, "rt", encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t", strict=True))
    if not rows or any(None in r or None in r.values() for r in rows):
        raise ValueError(f"Incomplete file {name}")
    return rows


def payload(*, data: Path) -> str:
    """Validate the comparison tables, then compact the tissue profiles for embedding."""
    rows = read(data=data, name="candidates.tsv")
    ids = {r["gene_id"] for r in rows}
    expected = {r["gene_id"] for r in rows if r["hpa_matched"] == "True"}
    if len(rows) != 371 or len(ids) != 371 or len(expected) != 367:
        raise ValueError("Expected one transcript per gene and 367 HPA matches")
    profiles = defaultdict(list)
    for r in read(data=data, name="hpa_profiles.tsv.gz"):
        profiles[r["gene_id"]].append(
            [
                r["tissue"],
                int(r["n_samples"]),
                float(r["median_share"]),
                float(r["median_transcript_tpm"]),
            ]
        )
    if profiles.keys() != expected or any(
        len({x[0] for x in v}) != 40 for v in profiles.values()
    ):
        raise ValueError("Incomplete HPA profile")
    for r in rows:
        for k, value in r.items():
            if value in ("True", "False", ""):
                r[k] = {"True": True, "False": False, "": None}[value]
    pack = {
        "items": rows,
        "profile": profiles,
        "sensitivity": read(data=data, name="sensitivity.tsv"),
        "peptides": read(data=data, name="peptides.tsv"),
    }
    return json.dumps(
        pack, ensure_ascii=False, separators=(",", ":"), allow_nan=False
    ).replace("<", "\\u003c")


def build(*, output: Path, data: Path) -> None:
    """Combine validated HTML views without web requests or a server."""
    if output.suffix != ".html":
        raise ValueError("An HTML output path is required")
    page = (ROOT / "index.template.html").read_text(encoding="utf-8")
    page = page.replace("@@STUDY@@", payload(data=data))
    blob = (data / "atlas.json.gz").read_bytes()
    if hashlib.sha256(blob).hexdigest() != (
        "66dfe6261684e33508965cdd61e7ba122f972eb991c4c0cd4fadeb2a1bb5ed24"
    ):
        raise ValueError(
            "Unexpected atlas checksum. Check the snapshot before updating."
        )
    page = page.replace("@@ATLAS_DATA@@", base64.b64encode(blob).decode("ascii"))
    for ext in ("html", "css", "js"):
        marker = "@@ATLAS_" + ext.upper() + "@@"
        if page.count(marker) != 1:
            raise ValueError(f"Missing or duplicated template marker {marker}")
        page = page.replace(marker, (ROOT / f"atlas.{ext}").read_text(encoding="utf-8"))
    for key, filename in (("REG", "400Regular"), ("BOLD", "700Bold")):
        path = ROOT / f"tx/assets/DMSans_{filename}.ttf"
        page = page.replace(f"@@{key}@@", base64.b64encode(path.read_bytes()).decode())
    output.parent.mkdir(exist_ok=True, parents=True)
    with tempfile.TemporaryDirectory(dir=output.parent) as temp:
        for module in ("genes", "tx"):
            child = Path(temp) / f"{module}.html"
            subprocess.run(
                args=[
                    sys.executable,
                    str(ROOT / module / "build.py"),
                    "--output",
                    str(child),
                ],
                check=True,
            )
            content = json.dumps(child.read_text(encoding="utf-8"), ensure_ascii=False)
            page = page.replace(f"@@{module}@@", content.replace("<", "\\u003c"))
        dest = Path(temp) / "complete.html"
        dest.write_text(page, encoding="utf-8")
        dest.replace(output)
    logging.getLogger(__name__).info("Built %s", output)


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "index.html")
    parser.add_argument("--data", type=Path, default=ROOT / "data")
    args = parser.parse_args()
    build(output=args.output, data=args.data)
