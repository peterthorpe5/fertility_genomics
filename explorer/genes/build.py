"""Build a standalone browser app from the public TSV extracts and bundled templates."""
from __future__ import annotations

import argparse
import base64
import csv
import gzip
import json
import logging
import math
import os
import tempfile
from pathlib import Path
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parent
LOG = logging.getLogger(__name__)
FLAGS = frozenset(
    "tm reference dominant core strict tractable additional enriched rna protein "
    "surface membrane secreted small antibody degradation ot_record review "
    "evidence assessed mane basic".split()
)
NUMBERS = frozenset(
    "testis other log2 tau sperm original_score core_rank usage other_usage "
    "original_rank review_rank tx_score gene_testis gene_other usage_rank "
    "detection tpm_rank peptides unique".split()
)
OPTIONAL = {"sperm", "core_rank", "review_rank", "unique", "peptides"}
FRACTIONS = {"usage", "other_usage", "tau", "detection"}
SHARED_FIELDS = frozenset(
    "symbol id name sperm log2 tm class original_score uniprot rna protein "
    "surface membrane secreted small antibody degradation ot_record testis other".split()
)
GENE_FIELDS = SHARED_FIELDS.union(
    "other_tissue tau reference dominant core strict tractable additional "
    "enriched core_rank".split()
)
TRANSCRIPT_FIELDS = SHARED_FIELDS.union(
    "transcript translation usage other_usage review evidence assessed original_rank "
    "review_rank tx_score gene_testis gene_other top_tissues top_usage usage_rank "
    "detection tpm_rank mane basic peptides unique cds comparator".split()
)


def typed_value(*, field: str, text: str) -> bool | int | float | str | None:
    """Convert TSV fields to JSON values, retaining missing observations.

    Args:
        field: Name of a public field.
        text: Unmodified TSV value.

    Returns:
        Typed value suitable for JSON encoding.

    Raises:
        ValueError: For invalid measurements or flags.
    """
    if field in FLAGS:
        if not text and field == "tm":
            return None
        if text not in {"True", "False", "1", "0"}:
            raise ValueError(f"Bad flag in {field}: {text!r}")
        return text in {"True", "1"}
    if field in NUMBERS:
        if not text and field in OPTIONAL:
            return None
        value = float(text)
        if not math.isfinite(value) or (value < 0 and field != "log2"):
            raise ValueError(f"Invalid {field} measurement")
        # Some study tau estimates exceed 1 by numerical round-off.
        if field in FRACTIONS and value > 1 + 1e-7:
            raise ValueError(f"Invalid fraction for {field}")
        return int(value) if value.is_integer() else value
    return text


def read_table(
    *, path: Path, expected: int, allowed: frozenset[str] | None = None
) -> dict:
    """Load a versioned extract with one entry per Ensembl gene.

    Args:
        path: UTF-8 input table.
        expected: Published row count.
        allowed: Exact set of public fields to permit in the app.

    Returns:
        Column names and typed record arrays.
    """
    with path.open(mode="r", encoding="utf-8", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        fields = next(reader, [])
        if len(set(fields)) != len(fields) or "id" not in fields:
            raise ValueError(f"Invalid header in {path}")
        if allowed is not None and set(fields) != allowed:
            raise ValueError(f"Unexpected or missing fields in {path.name}")
        rows = [
            [typed_value(field=k, text=v) for k, v in zip(fields, row, strict=True)]
            for row in reader
        ]
    identifiers = {r[fields.index("id")] for r in rows}
    if len(rows) != expected or len(identifiers) != expected or "" in identifiers:
        raise ValueError(f"Expected {expected} distinct genes in {path}")
    LOG.info("Loaded %d rows from %s", len(rows), path.name)
    return {"fields": fields, "rows": rows}


def read_profiles(*, path: Path, genes: dict) -> dict:
    """Select public gene profiles, checking tissue names and both stored medians.

    Args:
        path: Wide gene median TSV or gzip-compressed TSV with Ensembl IDs.
        genes: Validated gene extract.

    Returns:
        Ordered tissue labels and expression profiles for matching gene IDs.
    """
    records = [dict(zip(genes["fields"], row, strict=True)) for row in genes["rows"]]
    lookup = {r["id"]: r for r in records}
    with (ROOT / "data/tissues.tsv").open(encoding="utf-8") as handle:
        labels = next(csv.reader(handle, delimiter="\t"), [])[2:]
    if len(labels) != 68 or len(set(labels)) != 68 or "Testis" not in labels:
        raise ValueError("Study tissue labels are missing or duplicated")
    opener = gzip.open if path.suffix.lower() == ".gz" else open
    profiles = {}
    with opener(path, mode="rt", newline="", encoding="utf-8-sig") as handle:
        rows = csv.reader(handle, delimiter="\t")
        header = next(rows, [])
        keys = ("Name", "ensembl_gene_id", "gene_id")
        key = next((name for name in keys if name in header), None)
        missing = set(labels).difference(header)
        if not key or len(set(header)) != len(header) or missing:
            raise ValueError("Expected an Ensembl ID and all 68 study tissue labels.")
        indices = [header.index(label) for label in labels]
        key_index = header.index(key)
        testis_index = labels.index("Testis")
        for number, row in enumerate(rows, start=2):
            if not row:
                continue
            if len(row) != len(header):
                raise ValueError(f"Wrong number of columns in line {number}")
            identifier = row[key_index].split(".")[0]
            if identifier not in lookup:
                continue
            if identifier in profiles:
                raise ValueError(f"Duplicate profile for {identifier}")
            expected = lookup[identifier]
            values = [float(row[i]) for i in indices]
            if any(v < 0 or not math.isfinite(v) for v in values):
                raise ValueError(f"Invalid TPM for {identifier}")
            other = max(v for i, v in enumerate(values) if i != testis_index)
            checks = [
                (values[testis_index], expected["testis"]),
                (other, expected["other"]),
            ]
            if not all(
                math.isclose(x, y, rel_tol=1e-5, abs_tol=1e-7) for x, y in checks
            ):
                raise ValueError(f"GTEx median mismatch for {identifier}")
            if "other_tissue" in expected:
                leading = values[labels.index(expected["other_tissue"])]
                if not math.isclose(leading, other, rel_tol=1e-5, abs_tol=1e-7):
                    raise ValueError(f"Highest other tissue mismatch for {identifier}")
            profiles[identifier] = values
    if not profiles:
        raise ValueError("No gene identifiers matched the public set.")
    LOG.info("Matched %d profiles across %d tissues", len(profiles), len(labels))
    ordered = {key: profiles[key] for key in lookup if key in profiles}
    return {"labels": labels, "values": ordered}


def catalogue(*, tissue_file: Path | None = None) -> dict:
    """Assemble both study populations and their gene profiles.

    Args:
        tissue_file: Optional matrix to replace the bundled GTEx v11 profiles.

    Returns:
        Bundled inputs with no individual sample records.
    """
    genes = read_table(
        path=ROOT / "data/genes.tsv", expected=8171, allowed=GENE_FIELDS
    )
    tx = read_table(
        path=ROOT / "data/transcripts.tsv", expected=371, allowed=TRANSCRIPT_FIELDS
    )
    tissue = read_profiles(
        path=tissue_file or ROOT / "data/gene_medians.tsv.gz", genes=genes
    )
    if len(tissue["values"]) != len(genes["rows"]):
        raise ValueError("A complete tissue profile is required for every public gene.")
    return {"genes": genes, "transcripts": tx, "profiles": tissue}


def safe_json(*, data: object) -> str:
    """Serialise data safely for an inline, non-executable HTML data block.

    Args:
        data: JSON-compatible structure.

    Returns:
        Compact JSON that cannot close an HTML script element.
    """
    payload = json.dumps(
        data, ensure_ascii=False, allow_nan=False, separators=(",", ":")
    )
    return payload.replace("<", r"\u003c").replace("&", r"\u0026")


def build(*, destination: Path, tissue_file: Path | None = None) -> None:
    """Assemble a single offline file and replace the destination atomically.

    Args:
        destination: File with an HTML extension.
        tissue_file: Optional GTEx v11 gene-by-tissue table.
    """
    if destination.suffix.lower() != ".html":
        raise ValueError("The output filename must end in .html")
    data = catalogue(tissue_file=tissue_file)
    source = ROOT / "src"
    html = (source / "page.html").read_text(encoding="utf-8")
    css = (source / "style.css").read_text(encoding="utf-8")
    css += "\n" + (source / "weight-help.css").read_text(encoding="utf-8")
    css += "\n" + (ROOT.parent / "ranking.css").read_text(encoding="utf-8")
    for weight in ("400Regular", "700Bold"):
        font = (ROOT / f"assets/DMSans_{weight}.ttf").read_bytes()
        css = css.replace(f"@@{weight}@@", base64.b64encode(font).decode("ascii"))
    scripts = ["model.js", "workbook.js", "plots.js", "weight-help.js", "../../ranking.js", "app.js"]
    code = "\n".join(
        (source / script).read_text(encoding="utf-8") for script in scripts
    )
    template = {}
    for mode in ("genes", "transcripts"):
        with ZipFile(file=ROOT / f"assets/{mode}.xlsx") as z:
            template[mode] = {
                name: z.read(name).decode("utf-8")
                for name in z.namelist()
                if not name.endswith("/")
            }
    parts = {
        "CSS": css,
        "CODE": code,
        "CATALOGUE": safe_json(data=data),
        "TEMPLATE": safe_json(data=template),
        "FONT_LICENSE": (ROOT / "assets/OFL.txt").read_text(encoding="utf-8"),
    }
    for key, value in parts.items():
        marker = f"@@{key}@@"
        if html.count(marker) != 1:
            raise ValueError(f"Missing or repeated marker {key}")
        html = html.replace(marker, value)
    destination.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(
        mode="w", encoding="utf-8", newline="\n", dir=destination.parent, delete=False
    ) as handle:
        staged = Path(handle.name)
        try:
            handle.write(html)
            handle.close()
            staged.chmod(0o644)
            os.replace(staged, destination)
        finally:
            staged.unlink(missing_ok=True)
    LOG.info("Built %s (%s bytes)", destination, destination.stat().st_size)


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "index.html")
    parser.add_argument(
        "--tissue-medians", type=Path, help="GTEx gene medians (.tsv or .tsv.gz)"
    )
    args = parser.parse_args()
    build(destination=args.output, tissue_file=args.tissue_medians)
