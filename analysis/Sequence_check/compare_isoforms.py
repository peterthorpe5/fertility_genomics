"""Compare human and mouse protein forms and map public sperm peptides."""

import argparse
import csv
import gzip
import logging
from pathlib import Path


RESIDUES = frozenset("ACDEFGHIKLMNPQRSTVWY")
PAIRS = {
    "PP1gamma2_human_mouse": ("NP_001231903.1", "XP_006530263.1"),
    "PP1gamma1_human_mouse": ("NP_002701.1", "NP_038664.2"),
    "PRDX4_alternative_257_human_mouse": ("XP_005274495.1", "XP_011246146.1"),
    "PRDX4_conventional_human_mouse": ("NP_006397.1", "NP_058044.1"),
}
HUMAN_FORMS = {
    "PPP1CC": ("NP_001231903.1", "NP_002701.1"),
    "PRDX4": ("XP_005274495.1", "XP_016884720.1", "NP_006397.1"),
}
GENCODE_IDS = {
    "ENSP00000341779.5": "ENST00000340766.9",
    "ENSP00000368654.1": "ENST00000379349.5",
}


def read_proteins(*, path: Path, selected: dict | None = None) -> dict:
    """Read FASTA, optionally selecting exact versioned GENCODE records.

    Args:
        path: Plain or gzipped protein FASTA.
        selected: Protein identifiers mapped to required transcript versions.

    Returns:
        Protein sequences keyed by accession.

    Raises:
        ValueError: Records are missing, duplicated, empty or malformed.
    """
    records = {}
    current = None
    seen_header = False
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, mode="rt", encoding="utf-8") as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                seen_header = True
                fields = line[1:].split()
                if not fields:
                    raise ValueError("Empty FASTA header")
                identifiers = fields[0].split("|")
                current = identifiers[0]
                if selected is not None:
                    if current not in selected:
                        current = None
                        continue
                    if selected[current] not in identifiers:
                        raise ValueError(f"Transcript mismatch for {current}")
                if current in records:
                    raise ValueError(f"Duplicate protein {current}")
                records[current] = []
            elif not seen_header:
                raise ValueError("Sequence precedes the first FASTA header")
            elif current is not None:
                records[current].append(line.upper())
    if not records or (selected is not None and set(records) != set(selected)):
        raise ValueError(f"Missing expected FASTA records in {path}")
    sequences = {}
    for name, parts in records.items():
        protein = "".join(parts).removesuffix("*")
        if not protein or set(protein) - RESIDUES:
            raise ValueError(f"Empty or invalid protein sequence for {name}")
        sequences[name] = protein
    return sequences


def align(*, first: str, second: str) -> tuple[str, str]:
    """Globally align with match +2, mismatch -1 and linear gap cost -4.

    Args:
        first: First ungapped protein.
        second: Second ungapped protein.

    Returns:
        Two aligned strings. Ties favour a diagonal, then a gap in the second.
    """
    if not first or not second or (set(first + second) - RESIDUES):
        raise ValueError("Alignment requires two valid, non-empty proteins")
    gap = -4
    scores = [[0] * (len(second) + 1) for _ in range(len(first) + 1)]
    scores[0] = [col * gap for col in range(len(second) + 1)]
    trace = [bytearray(len(second) + 1) for _ in scores]
    for row, left in enumerate(first, start=1):
        scores[row][0] = row * gap
        for col, right in enumerate(second, start=1):
            options = (scores[row - 1][col - 1] + (2 if left == right else -1),
                       scores[row - 1][col] + gap, scores[row][col - 1] + gap)
            scores[row][col] = max(options)
            trace[row][col] = options.index(scores[row][col])
    row, col = len(first), len(second)
    top, bottom = [], []
    while row or col:
        step = trace[row][col] if row and col else (1 if row else 2)
        top.append(first[row - 1] if step != 2 else "-")
        bottom.append(second[col - 1] if step != 1 else "-")
        row -= step != 2
        col -= step != 1
    return "".join(reversed(top)), "".join(reversed(bottom))


def aligned_segment(*, top: str, bottom: str, start: int,
                    length: int) -> tuple:
    """Project a peptide onto the corresponding part of an aligned protein.

    Args:
        top: Aligned human sequence.
        bottom: Aligned mouse sequence.
        start: Zero-based position in the ungapped human sequence.
        length: Number of residues in the human peptide.

    Returns:
        Mouse start and end (one-based inclusive or blank if deleted), aligned
        strings, matching residues and alignment columns for the segment.
    """
    columns = [i for i, letter in enumerate(top) if letter != "-"]
    if (len(top) != len(bottom) or length < 1 or start < 0
            or start + length > len(columns)):
        raise ValueError("Peptide position lies outside the alignment")
    left = columns[start]
    right = columns[start + length - 1] + 1
    human_part, mouse_part = top[left:right], bottom[left:right]
    mouse_length = len(mouse_part.replace("-", ""))
    before = len(bottom[:left].replace("-", ""))
    matches = sum(a == b for a, b in zip(human_part, mouse_part, strict=True))
    return (before + 1 if mouse_length else "",
            before + mouse_length if mouse_length else "",
            human_part, mouse_part, matches, right - left)


def analyse(*, references: Path, peptides: Path, output_dir: Path,
            gencode: Path | None = None) -> None:
    """Write the alignments, identity counts and exact human peptide locations.

    Args:
        references: Versioned protein FASTA supplied with this analysis.
        peptides: Four-column TSV excerpt from manuscript Table S8.
        output_dir: New or existing directory for output.
        gencode: Optional original GENCODE v47 protein FASTA.
    """
    proteins = read_proteins(path=references)
    pairs = dict(PAIRS)
    forms = dict(HUMAN_FORMS)
    if gencode is not None:
        proteins.update(read_proteins(path=gencode, selected=GENCODE_IDS))
        pairs.update({
            "PPP1CC_GENCODE_vs_mouse_gamma2":
                ("ENSP00000341779.5", "XP_006530263.1"),
            "PRDX4_GENCODE_vs_mouse_alternative":
                ("ENSP00000368654.1", "XP_011246146.1"),
            "PRDX4_GENCODE_vs_human_257":
                ("ENSP00000368654.1", "XP_005274495.1"),
        })
        forms["PPP1CC"] += ("ENSP00000341779.5",)
        forms["PRDX4"] += ("ENSP00000368654.1",)
    identity = [[
        "comparison", "first_accession", "second_accession", "first_length",
        "second_length", "aligned_columns", "paired_residues", "identical",
        "identity_pct_all_columns", "identity_pct_paired",
    ]]
    fasta_lines = []
    cross_species = {}
    for name, (first, second) in pairs.items():
        top, bottom = align(first=proteins[first], second=proteins[second])
        positions = list(zip(top, bottom, strict=True))
        if name in ("PP1gamma2_human_mouse",
                    "PRDX4_alternative_257_human_mouse"):
            cross_species[first] = (second, top, bottom)
        identical = sum(left == right for left, right in positions)
        paired = sum("-" not in pair for pair in positions)
        identity.append([name, first, second, len(proteins[first]),
                         len(proteins[second]), len(positions), paired,
                         identical,
                         f"{100 * identical / len(positions):.2f}",
                         f"{100 * identical / paired:.2f}"])
        for accession, aligned in ((first, top), (second, bottom)):
            fasta_lines.append(f">{name}|{accession}")
            for i in range(0, len(aligned), 60):
                fasta_lines.append(aligned[i:i + 60])
    locations = [[
        "gene_symbol", "candidate_protein_id", "peptide_sequence",
        "tested_human_accession", "matched", "start_1based", "end_1based",
    ]]
    conserved = [[
        "gene_symbol", "human_peptide", "human_reference",
        "human_start_1based", "mouse_reference", "mouse_start_1based",
        "mouse_end_1based",
        "aligned_human", "aligned_mouse", "identical", "aligned_columns",
    ]]
    with peptides.open(encoding="utf-8", newline="") as handle:
        for record in csv.DictReader(handle, delimiter="\t"):
            peptide = record["peptide_sequence"]
            gene = record["gene_symbol"]
            if not peptide or set(peptide) - RESIDUES or gene not in forms:
                raise ValueError("Invalid gene symbol or peptide sequence")
            for accession in forms[gene]:
                sequence = proteins[accession]
                start = sequence.find(peptide)
                starts = []
                while start >= 0:
                    starts.append(start)
                    start = sequence.find(peptide, start + 1)
                for hit in starts or [None]:
                    locations.append([
                        gene, record["candidate_protein_id"], peptide,
                        accession, hit is not None,
                        "" if hit is None else hit + 1,
                        "" if hit is None else hit + len(peptide),
                    ])
                    if hit is not None and accession in cross_species:
                        mouse, top, bottom = cross_species[accession]
                        segment = aligned_segment(
                            top=top, bottom=bottom, start=hit,
                            length=len(peptide),
                        )
                        conserved.append([gene, peptide, accession, hit + 1,
                                          mouse, *segment])
    output_dir.mkdir(parents=True, exist_ok=True)
    tables = (("identity.tsv", identity), ("peptide_locations.tsv", locations),
              ("peptide_conservation.tsv", conserved))
    for filename, rows in tables:
        path = output_dir / filename
        with path.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerows(rows)
    (output_dir / "alignments.fasta").write_text("\n".join(fasta_lines) + "\n",
                                                encoding="utf-8")
    logging.info("Wrote %d protein comparisons to %s", len(pairs), output_dir)


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    base = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--references", type=Path,
                        default=base / "data/reference_proteins.fasta")
    parser.add_argument("--peptides", type=Path,
                        default=base / "data/sperm_peptides.tsv")
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--gencode-fasta", type=Path)
    args = parser.parse_args()
    try:
        analyse(references=args.references, peptides=args.peptides,
                output_dir=args.output_dir, gencode=args.gencode_fasta)
    except (OSError, ValueError, KeyError) as error:
        parser.exit(1, f"Comparison failed: {error}\n")
