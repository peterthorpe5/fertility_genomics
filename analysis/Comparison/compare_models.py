"""Compare three GENCODE translations with named human RefSeq proteins."""

import argparse
import logging
import re
from pathlib import Path

from peptides import FASTA, sequences
from records import ROOT, require, write


def capzb(*, source: Path) -> str:
    """Read and cross-check both versioned records for CAPZB transcript variant 4.

    Args:
        source: Folder with the original and updated RefSeq flat files.

    Returns:
        The common protein sequence.

    Raises:
        ValueError: If the expected accession, length or translation is inconsistent.
    """
    proteins = set()
    for version in (1, 2):
        name = f"NM_001282162.{version}"
        text = (source / f"{name}.gb").read_text(encoding="utf-8")
        require(
            valid=bool(re.search(r"VERSION\s+" + re.escape(name) + r"\s", text)),
            message=f"Wrong accession for {name}",
        )
        matches = re.findall(r'/translation="([A-Z\s]+)"', text)
        require(
            valid=len(matches) == 1 and '/protein_id="NP_001269091.1"' in text,
            message=f"Invalid CDS in {name}",
        )
        proteins.add("".join(matches[0].split()))
    require(
        valid=len(proteins) == 1 and len(next(iter(proteins))) == 301,
        message="The translation changed between CAPZB records",
    )
    return proteins.pop()


def compare(*, source: Path, output: Path) -> None:
    """Check all residues at matching positions for the models in the paper.

    Args:
        source: Directory containing supplied GENCODE and RefSeq snapshots.
        output: Destination TSV file.
    """
    refs = {
        s.split()[0]: "".join(s.splitlines()[1:])
        for s in (source / "reference_proteins.fasta").read_text(encoding="ascii").split(">")
        if s.strip()
    }
    refs["NP_001269091.1"] = capzb(source=source)
    models = {
        "ENST00000433834.5": ("CAPZB", "NP_001269091.1", 301),
        "ENST00000379349.5": ("PRDX4", "XP_005274495.1", 185),
        "ENST00000340766.9": ("PPP1CC", "NP_001231903.1", 337),
    }
    rows = []
    for protein, transcript, _, sequence in sequences(path=source / FASTA):
        if transcript not in models:
            continue
        name, acc, size = models[transcript]
        target = refs[acc]
        require(
            valid=len(sequence) == size and sequence == target[:size],
            message=f"Unexpected reference difference for {transcript}",
        )
        rows.append(
            dict(
                gene=name,
                transcript=transcript,
                protein=protein,
                refseq=acc,
                gencode_aa=len(sequence),
                refseq_aa=len(target),
                prefix_identical_aa=size,
                full_length_identical=sequence == target,
            )
        )
    require(
        valid=len(rows) == 3 and len({r["gene"] for r in rows}) == 3,
        message="Expected exactly three distinct comparisons",
    )
    write(path=output, rows=rows)
    logging.info("Wrote %s", output)


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=ROOT / "reference")
    parser.add_argument("--output", type=Path, default=ROOT / "model_checks.tsv")
    opts = parser.parse_args()
    compare(source=opts.source, output=opts.output)
