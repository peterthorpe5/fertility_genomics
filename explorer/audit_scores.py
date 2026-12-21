"""Recalculate gene scores and the NUDC example independently of the web app."""

import argparse
import csv
import gzip
import logging
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parent
LOG = logging.getLogger(__name__)
EPS = 1e-8
COLUMNS = (
    "symbol", "study_rank", "example_rank", "example_score", "testis_tpm", "other_tpm",
    "other_tissue", "tau", "log2_ratio", "tau_points", "preference_points", "other_points",
)


def audit(*, data: Path, destination: Path | None = None) -> list[dict]:
    """Check every gene against its 68 GTEx medians and reconstruct the example.

    Args:
        data: Directory containing the released gene tables.
        destination: Optional path for a TSV of all 770 core genes.

    Returns:
        The core records in descending order of the example score.

    Raises:
        ValueError: On inconsistent measurements, ranks or evidence fields.
    """
    with (data / "genes.tsv").open(encoding="utf-8", newline="") as handle:
        raw = list(csv.DictReader(handle, delimiter="\t"))
    genes = {r["id"]: r for r in raw}
    if len(genes) != len(raw) or len(raw) != 8171:
        raise ValueError("Expected exactly 8,171 unique gene identifiers.")
    core = []
    with gzip.open(filename=data / "gene_medians.tsv.gz", mode="rt",
                   encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if len(set(reader.fieldnames or [])) != 69:
            raise ValueError("Expected an ID and 68 tissue measurements.")
        for line in reader:
            gid = line.pop("ensembl_gene_id")
            row = genes.pop(gid, None)
            if row is None:
                raise ValueError(f"Unknown or duplicated profile for {gid}")
            profile = {label: float(value) for label, value in line.items()}
            peak = max(profile.values())
            if peak <= 0 or not all(math.isfinite(x) and x >= 0 for x in profile.values()):
                raise ValueError(f"Invalid tissue values for {gid}")
            tau = math.fsum(1 - v / peak for v in profile.values()) / 67
            testis = profile.pop("Testis")
            other = max(profile.values())
            ratio = math.log2((testis + EPS) / (other + EPS))
            for key, value in (("tau", tau), ("testis", testis), ("other", other),
                               ("log2", ratio), ("other", profile[row["other_tissue"]])):
                if not math.isclose(float(row[key]), value, abs_tol=1e-7, rel_tol=1e-8):
                    raise ValueError(f"{row['symbol']} {key}: {row[key]} differs from {value}")
            present = {k for k, v in row.items() if v == "True"}
            location = (5 if "surface" in present else 4 if "secreted" in present
                        else 2 if "membrane" in present else 0)
            enzyme = row["class"] == "enzyme"
            channel = row["class"] in {"GPCR", "ion_channel", "transporter", "receptor"}
            annotation = (
                (location + 2 * enzyme + 3 * channel) * 3 / 8
                + 4 * ("small" in present) + 2 * ("antibody" in present)
                + 2 * ("degradation" in present)
            )
            study = annotation + ("rna" in present) + ("protein" in present)
            if study != float(row["original_score"]):
                raise ValueError(f"Study score mismatch for {gid}")
            if ("core" in present) != ({"rna", "protein"} <= present and testis > other):
                raise ValueError(f"Core membership mismatch for {gid}")
            if "core" not in present:
                continue
            specificity = round(10 * min(1, float(row["tau"])), 6)
            preference = round(2 * max(0, min(5, ratio)), 6)
            rest = annotation + 3.5 + 8
            core.append({
                "symbol": row["symbol"], "study_rank": int(row["core_rank"]),
                "example_score": round(rest + specificity + preference, 6),
                "testis_tpm": testis, "other_tpm": other, "other_tissue": row["other_tissue"],
                "tau": float(row["tau"]), "log2_ratio": ratio, "tau_points": specificity,
                "preference_points": preference, "other_points": rest,
            })
    if genes or len(core) != 770:
        raise ValueError("Missing genes or different core size.")
    core.sort(key=lambda r: (-r["other_points"], r["symbol"]))
    if any(r["study_rank"] != n for n, r in enumerate(core, start=1)):
        raise ValueError("The starting ranks differ from the published core ranks.")
    core.sort(key=lambda r: (-r["example_score"], r["symbol"]))
    for rank, item in enumerate(core, start=1):
        item["example_rank"] = rank
    if destination is not None:
        if destination.suffix != ".tsv" or destination.resolve().parent == data.resolve():
            raise ValueError("Use a .tsv filename outside the input directory.")
        with destination.open(mode="w", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(stream, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(core)
    LOG.info("Checked %d genes, %d core ranks. First and last are %s and %s.",
             len(raw), len(core), core[0], core[-1])
    return core


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=ROOT / "genes/data")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    audit(data=args.data, destination=args.output)
