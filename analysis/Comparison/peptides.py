"""Recheck the 16 public peptide strings against every GENCODE v47 translation."""

from __future__ import annotations

import argparse
import gzip
import logging
from collections.abc import Iterator
from pathlib import Path

from records import ROOT, checksum, require, table, write

FASTA = "gencode.v47.pc_translations.fa.gz"
DIGEST = "7599db960a59e6bada98ff4676c1243d5b0d66b6f40c9c2cc6cc3314cc4588cc"


def sequences(*, path: Path) -> Iterator[tuple]:
    """Yield versioned protein, transcript, parent gene and validated sequence."""
    entry = []
    parts = []
    with gzip.open(path, "rt", encoding="ascii") as handle:
        for line in handle:
            if line.startswith(">"):
                if entry:
                    sequence = "".join(parts)
                    require(
                        valid=len(sequence) == int(entry[-1]), message=f"Bad length {entry[0]}"
                    )
                    yield (*entry[:3], sequence)
                entry = line[1:].strip().split("|")
                require(valid=len(entry) == 8, message="Expected a GENCODE translation header")
                parts = []
            else:
                parts.append(line.strip())
        sequence = "".join(parts)
        require(
            valid=bool(entry) and len(sequence) == int(entry[-1]),
            message="Truncated or empty reference",
        )
        yield (*entry[:3], sequence)


def scan(*, path: Path, queries: list[dict]) -> list[dict]:
    """Count exact and I/L-collapsed matches without asserting spectral confidence."""
    targets = {r["clean_peptide_sequence"]: r for r in queries}
    require(valid=len(targets) == len(queries) and all(targets), message="Bad peptide input")
    hits = {pep: [] for pep in targets}
    full = {}
    count = 0
    for pid, tid, gene, protein in sequences(path=path):
        count += 1
        collapsed = protein.replace("I", "L")
        for pep, item in targets.items():
            if pep.replace("I", "L") in collapsed:
                hits[pep].append((pid, tid, gene, pep in protein))
                if tid == item["transcript_id_with_version"]:
                    full[pep] = protein
    outputs = []
    for pep, row in targets.items():
        tx = row["transcript_id_with_version"]
        exact = [x for x in hits[pep] if x[3]]
        require(
            valid=any(x[1] == tx and x[0] == row["candidate_protein_id"] for x in exact),
            message=f"Candidate match missing for {pep}",
        )
        outputs.append(
            dict(
                symbol=row["gene_symbol"],
                transcript=tx,
                peptide=pep,
                length=len(pep),
                position_1based=full[pep].index(pep) + 1,
                translation_length=len(full[pep]),
                n_reference_entries=count,
                exact_transcripts=len({x[1] for x in exact}),
                exact_genes=len({x[2] for x in exact}),
                il_transcripts=len({x[1] for x in hits[pep]}),
                il_genes=len({x[2] for x in hits[pep]}),
                il_ids="|".join(sorted({x[1] for x in hits[pep]})),
                contained_in_longer=any(
                    pep in other and pep != other and item["transcript_id_with_version"] == tx
                    for other, item in targets.items()
                ),
            )
        )
    return outputs


def check(*, inputs: Path, output: Path) -> None:
    """Verify the pinned FASTA and write the separate peptide audit."""
    require(valid=checksum(path=inputs / FASTA) == DIGEST, message="Wrong GENCODE v47 FASTA")
    require(valid=not output.exists(), message="Choose a fresh peptide output path")
    queries = table(path=inputs / "peptides.tsv")
    require(valid=len(queries) == 16, message="Unexpected release")
    data = scan(path=inputs / FASTA, queries=queries)
    output.parent.mkdir(parents=True, exist_ok=True)
    write(path=output, rows=data)
    logging.info(
        "Checked %d peptides in %d sequences", len(queries), data[0]["n_reference_entries"]
    )


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", default=ROOT / "reference", type=Path)
    parser.add_argument("--output", default=ROOT / "rerun_peptides.tsv", type=Path)
    options = parser.parse_args()
    check(inputs=options.inputs, output=options.output)
