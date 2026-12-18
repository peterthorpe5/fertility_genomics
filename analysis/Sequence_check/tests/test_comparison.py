"""Tests for the human and mouse protein and peptide comparisons."""

import csv
import gzip
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

from compare_isoforms import align, aligned_segment, analyse, read_proteins


ROOT = Path(__file__).resolve().parents[1]


class ComparisonTests(unittest.TestCase):
    """Check file handling, alignment, specificity and optional inputs."""

    def test_global_alignment(self):
        """Check substitutions, insertions, deletions and invalid residues."""
        for first, second, expected in (
            ("ACD", "ACE", ("ACD", "ACE")),
            ("ACDEF", "ACEF", ("ACDEF", "AC-EF")),
            ("ACF", "ACDF", ("AC-F", "ACDF")),
        ):
            with self.subTest(first=first, second=second):
                self.assertEqual(align(first=first, second=second), expected)
        for first in ("", "AC!"):
            with self.assertRaises(ValueError):
                align(first=first, second="AC")

    def test_fasta_validation(self):
        """Reject malformed records and require transcript versions."""
        with TemporaryDirectory() as directory:
            path = Path(directory) / "proteins.fa"
            for content in ("ABC\n", ">\nAC\n", ">P\n", ">P\nAC\n>P\nAC\n",
                            ">P\nAC*E\n"):
                path.write_text(content, encoding="utf-8")
                with self.subTest(content=content):
                    with self.assertRaises(ValueError):
                        read_proteins(path=path)
            path.write_text(">P.1|T.2|gene\nAC\nD*\n", encoding="utf-8")
            self.assertEqual(read_proteins(path=path, selected={"P.1": "T.2"}),
                             {"P.1": "ACD"})
            with self.assertRaises(ValueError):
                read_proteins(path=path, selected={"P.1": "T.4"})
            with self.assertRaises(ValueError):
                read_proteins(path=path, selected={"P.4": "T.2"})

    def test_segment_projection(self):
        """Check one-based coordinates, internal gaps and deletions."""
        self.assertEqual(
            aligned_segment(top="A-BCD", bottom="ALB-D", start=0, length=3),
            (1, 3, "A-BC", "ALB-", 2, 4),
        )
        self.assertEqual(
            aligned_segment(top="ACD", bottom="A-D", start=1, length=1),
            ("", "", "C", "-", 0, 1),
        )
        with self.assertRaises(ValueError):
            aligned_segment(top="AC", bottom="AC", start=1, length=2)

    def test_reference_sequences(self):
        """Check accession lengths, the two substitutions and mouse motifs."""
        proteins = read_proteins(path=ROOT / "data/reference_proteins.fasta")
        with (ROOT / "data/sources.tsv").open(encoding="utf-8") as stream:
            sources = {row["accession"]: int(row["length_aa"]) for row
                       in csv.DictReader(stream, delimiter="\t")}
        self.assertEqual(sources, {k: len(v) for k, v in proteins.items()})
        pair = zip(proteins["NP_001231903.1"], proteins["XP_006530263.1"],
                   strict=True)
        differences = [(i, a, b) for i, (a, b) in enumerate(pair, 1)
                       if a != b]
        self.assertEqual(differences, [(4, "L", "I"), (316, "A", "G")])
        mouse_prdx4 = proteins["XP_011246146.1"]
        self.assertEqual(mouse_prdx4[:14], "MDHRCRSRGMSHSR")
        self.assertEqual(mouse_prdx4[35:49], "REGEEWERELPRQR")

    def test_published_pairs_and_peptides(self):
        """Reproduce identity counts and human peptide specificity."""
        with TemporaryDirectory() as directory:
            output = Path(directory)
            analyse(references=ROOT / "data/reference_proteins.fasta",
                    peptides=ROOT / "data/sperm_peptides.tsv",
                    output_dir=output)
            with (output / "identity.tsv").open(encoding="utf-8") as handle:
                summary = {r["comparison"]: r["identical"] for r
                           in csv.DictReader(handle, delimiter="\t")}
            self.assertEqual(summary["PP1gamma2_human_mouse"], "335")
            self.assertEqual(summary["PRDX4_alternative_257_human_mouse"],
                             "231")
            location_file = output / "peptide_locations.tsv"
            with location_file.open(encoding="utf-8") as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            sequences = read_proteins(
                path=ROOT / "data/reference_proteins.fasta")
            accessions = ("XP_005274495.1", "XP_016884720.1", "NP_006397.1")
            for accession in accessions:
                records = [r for r in rows
                           if r["tested_human_accession"] == accession]
                self.assertEqual(len(records), 5)
                for row in records:
                    with self.subTest(row=row):
                        if accession == "NP_006397.1":
                            self.assertEqual(row["matched"], "False")
                            self.assertEqual(row["start_1based"], "")
                        else:
                            start = int(row["start_1based"]) - 1
                            end = int(row["end_1based"])
                            self.assertEqual(sequences[accession][start:end],
                                             row["peptide_sequence"])
            self.assertTrue((output / "alignments.fasta").is_file())

    def test_optional_versioned_fasta(self):
        """Use a tiny synthetic FASTA to exercise the optional GENCODE path."""
        with TemporaryDirectory() as directory:
            root = Path(directory)
            path = root / "synthetic.fa.gz"
            with gzip.open(path, "wt", encoding="utf-8") as stream:
                stream.write(
                    ">ENSP00000341779.5|ENST00000340766.9|GENE\nACDEF\n"
                    ">ENSP00000368654.1|ENST00000379349.5|GENE\nACDEF\n"
                    ">unrelated|unused\nXXXX\n"
                )
            analyse(references=ROOT / "data/reference_proteins.fasta",
                    peptides=ROOT / "data/sperm_peptides.tsv", output_dir=root,
                    gencode=path)
            with (root / "identity.tsv").open(encoding="utf-8") as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual(len(rows), 7)
            self.assertEqual(rows[-1]["first_accession"], "ENSP00000368654.1")
            self.assertEqual(rows[-1]["first_length"], "5")


if __name__ == "__main__":
    unittest.main()
