"""Export HPA measurements for the 367 matched genes to Supplementary Data S8."""

from __future__ import annotations

import argparse
import csv
import gzip
import logging
import math
from collections import defaultdict
from pathlib import Path
from statistics import median

LOGGER = logging.getLogger(__name__)


def export(*, base: Path, output: Path) -> int:
    """Write all matched genes' isoforms, retaining the study choice of transcript.

    Args:
        base: Comparison directory with inputs and results.
        output: Final .tsv.gz filename for the S8 tissue-level table.

    Returns:
        Number of data records emitted.
    """
    if not output.name.endswith(".tsv.gz"):
        raise ValueError("Expected a .tsv.gz filename")
    with (base / "results/candidates.tsv").open(encoding="utf-8") as stream:
        selected = {
            r["gene_id"]: r
            for r in csv.DictReader(stream, delimiter="\t")
            if r["hpa_matched"] == "True"
        }
    with (base / "inputs/samples.tsv").open(encoding="utf-8") as stream:
        groups = defaultdict(list)
        for r in csv.DictReader(stream, delimiter="\t"):
            groups[r["tissue"]].append(f"TPM.{r['tissue']}.{r['sample']}")
    if (
        len(selected) != 367
        or len(groups) != 40
        or sum(map(len, groups.values())) != 186
    ):
        raise ValueError("Changed HPA denominators")
    values = defaultdict(dict)
    with gzip.open(base / "inputs/hpa_tpm.tsv.gz", "rt", encoding="utf-8") as stream:
        for r in csv.DictReader(stream, delimiter="\t"):
            gene, transcript = r.pop("ensgid"), r.pop("enstid")
            if gene not in selected:
                continue
            if transcript in values[gene]:
                raise ValueError("Duplicate HPA transcript")
            entry = {k: float(v) for k, v in r.items()}
            if not all(math.isfinite(x) and x >= 0 for x in entry.values()):
                raise ValueError("Invalid TPM")
            values[gene][transcript] = entry
    if values.keys() != selected.keys():
        raise ValueError("Missing HPA profile")
    output.parent.mkdir(exist_ok=True, parents=True)
    staging = output.with_suffix(".partial")
    count = 0
    with (
        staging.open("wb") as raw,
        gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as stream,
    ):
        stream.write(
            b"gene_id\tsymbol\thpa_transcript_id\tselected_v47_transcript\tis_selected\ttissue\tn_samples\tmedian_share\tmedian_transcript_tpm\n"
        )
        for gene in sorted(values):
            record = selected[gene]
            tx = record["transcript"]
            matrix = values[gene]
            if tx.split(".")[0] not in matrix:
                raise ValueError(f"Missing selected transcript for {gene}")
            for tissue, samples in groups.items():
                totals = {
                    s: sum(row[s] for row in matrix.values()) + 1e-8 for s in samples
                }
                for code, row in sorted(matrix.items()):
                    fraction = median(row[s] / totals[s] for s in samples)
                    tpm = median(row[s] for s in samples)
                    fields = [
                        gene,
                        record["symbol"],
                        code,
                        tx,
                        code == tx.split(".")[0],
                        tissue,
                        len(samples),
                        fraction,
                        tpm,
                    ]
                    stream.write(("\t".join(map(str, fields)) + "\n").encode())
                    count += 1
    staging.replace(output)
    LOGGER.info("Wrote %d rows for %d genes", count, len(values))
    return count


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--comparison", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    export(base=args.comparison, output=args.output)
