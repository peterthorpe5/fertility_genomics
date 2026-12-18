"""Regression tests for public eligibility, scoring, comparators and peptide evidence."""

from __future__ import annotations

import json
import sys
import tempfile
import unittest
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "analysis"))
sys.path.insert(0, str(ROOT / "validation"))

from rebuild import SELF, peptide_tables, rebuild, structures, write_tsv
from public_selection import TX, flags, match_public_genes, read_tsv, select_candidates, transcript_scores
from check_release import expression_score, independently_rank, master_rows, validate, yes


class PublicAnalysisTests(unittest.TestCase):
    """Check valid and invalid inputs and the public cohort end to end."""

    @classmethod
    def setUpClass(cls):
        """Read the public inputs and rebuild the selection once."""
        cls.inputs = ROOT / "inputs"
        cls.strict = select_candidates(inputs=cls.inputs)
        cls.review = cls.strict.loc[cls.strict.review_member]
        cls.measures = read_tsv(path=cls.inputs / "gencode_interval_measurements.tsv")
        cls.matches = read_tsv(path=cls.inputs / "pxd037531_peptide_matches.tsv.gz")
        cls.lookup = read_tsv(path=cls.inputs / "gencode_protein_lookup.tsv")

    def test_explicit_flags_only(self):
        """Missing evidence earns no points and an unknown flag is rejected."""
        values = pd.Series(["False", None, "", "1.0", True, 0, " true "])
        want = [False, False, False, True, True, False, True]
        self.assertEqual(flags(values=values).tolist(), want)
        self.assertEqual([yes(value=x) for x in values], want)
        for parser in (lambda: flags(values=pd.Series(["unknown"])), lambda: yes(value="unknown")):
            with self.assertRaises(ValueError):
                parser()

    def test_identifier_fallback_and_conflicts(self):
        """Check symbol, stable-ID, missing, ambiguous and disagreeing assignments."""
        public = pd.DataFrame({
            "gene_key": ["A", "B"],
            "gene_id_base": ["ENSG1", "ENSG2"],
            "gene_id": ["ENSG1.5", "ENSG2.1"],
            "ensembl_gene_id": ["ENSG1", "ENSG2"],
        })
        strict = pd.DataFrame({"gene_symbol": ["a", "alias", "C"],
                               "gene_id": ["ENSG1", "ENSG2", "ENSG3"]})
        actual = match_public_genes(strict=strict, public=public)
        self.assertEqual(actual.public_match.tolist(), ["gene_symbol", "ensembl_id", "unobserved"])
        with self.assertRaisesRegex(ValueError, "different source rows"):
            match_public_genes(strict=strict.assign(
                gene_id=["ENSG2", "ENSG2", "ENSG3"]), public=public)
        with self.assertRaisesRegex(ValueError, "Ambiguous"):
            match_public_genes(strict=strict, public=public.assign(
                gene_id_base=["ENSG1", "ENSG1"]))
        with self.assertRaisesRegex(ValueError, "unique"):
            match_public_genes(strict=strict, public=pd.concat([public, public]))

    def test_frozen_transcript_criteria_and_scores(self):
        """Recalculated scalar and vector scores agree for every strict transcript."""
        frozen = read_tsv(path=self.inputs / "strict_transcripts.tsv")
        actual = transcript_scores(frame=frozen)
        expected = [expression_score(row=r) for r in frozen.to_dict(orient="records")]
        self.assertEqual(len(expected), 371)
        self.assertEqual(actual.tolist(), expected)
        with self.assertRaisesRegex(ValueError, "Strict criteria"):
            transcript_scores(frame=frozen.iloc[:1].assign(target_median_isoform_usage="0.2499"))
        with self.assertRaisesRegex(ValueError, "one strict transcript"):
            transcript_scores(frame=frozen.iloc[[0, 0]])

    def test_review_criteria_and_ranks(self):
        """Both public conditions must hold and the score order must be reproducible."""
        observed = self.strict.in_sperm_rna | self.strict.in_public_proteome
        self.assertEqual(int(observed.sum()), 207)
        self.assertEqual(int((observed & ~self.strict.targetability_or_accessibility).sum()), 9)
        self.assertEqual(len(self.review), 198)
        self.assertEqual(self.review.review_rank.tolist(), list(range(1, 199)))
        self.assertTrue(self.strict.loc[~self.strict.review_member, "review_rank"].isna().all())
        self.assertTrue((self.strict.review_member == (
            observed & self.strict.targetability_or_accessibility)).all())
        rows = master_rows(inputs=self.inputs, workbook=None)
        checked = independently_rank(inputs=self.inputs, master=rows)
        self.assertEqual([r[1] for r in checked], self.strict[TX].tolist())
        with self.assertRaisesRegex(ValueError, "Repeated gene"):
            independently_rank(inputs=self.inputs, master=rows + rows[:1])

    def test_distinct_transcripts_and_self_comparison(self):
        """A self-comparison has no valid difference or similarity estimate."""
        result = structures(review=self.review, measurements=self.measures)
        self.assertEqual(int(result.distinct_comparator.sum()), 197)
        erich = result.loc[result.gene_symbol.eq("ERICH6B")].iloc[0]
        self.assertEqual(erich[TX], erich.final_reference_transcript_id)
        self.assertEqual(erich.biological_review_class, SELF)
        self.assertTrue(pd.isna(erich.cds_jaccard))
        self.assertEqual(result.biological_review_class.value_counts().to_dict(), {
            "cds_changing_candidate": 159, "utr_or_non_coding_exon_change_only": 38, SELF: 1,
        })
        with self.assertRaisesRegex(ValueError, "coverage"):
            structures(review=self.review, measurements=self.measures.iloc[1:])
        corrupt = self.measures.copy()
        corrupt.loc[corrupt[TX].eq(erich[TX]), "candidate_specific_exon_bp"] = "1"
        with self.assertRaisesRegex(ValueError, "self-comparison"):
            structures(review=self.review, measurements=corrupt)

    def test_peptide_scope_specificity_and_zeros(self):
        """Specificity is within a gene and all sequenced candidates remain in the denominator."""
        proteins, hits, unique = peptide_tables(
            review=self.review, matches=self.matches, lookup=self.lookup
        )
        self.assertEqual(len(proteins), 198)
        self.assertEqual(int(proteins.n_observed_peptides_mapping_candidate.eq(0).sum()), 55)
        self.assertEqual((len(hits), len(unique), unique[TX].nunique()), (1857, 16, 8))
        self.assertTrue(unique[TX].eq(unique.same_gene_transcripts_containing_peptide).all())
        duplicate = pd.concat([self.matches, self.matches.iloc[:1]])
        with self.assertRaisesRegex(ValueError, "duplicate"):
            peptide_tables(review=self.review, matches=duplicate, lookup=self.lookup)
        corrupt = self.matches.iloc[:1].assign(
            same_gene_transcripts_containing_peptide="ENST_OTHER")
        with self.assertRaisesRegex(ValueError, "Same-gene match"):
            peptide_tables(review=self.review, matches=corrupt, lookup=self.lookup)
        with self.assertRaisesRegex(ValueError, "FASTA"):
            peptide_tables(review=self.review, matches=self.matches, lookup=self.lookup.iloc[1:])

    def test_write_tsv_round_trip(self):
        """Gene names and missing text survive a TSV round trip."""
        frame = pd.DataFrame({"gene": ["NA", "A,1", "B"], "annotation": ["", "x", "y"]})
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "nested" / "table.tsv"
            write_tsv(data=frame, path=path)
            pd.testing.assert_frame_equal(left=frame, right=read_tsv(path=path))

    def test_rebuild_tables_are_identical(self):
        """Every published analytical table must reproduce exactly from its released inputs."""
        published = ROOT / "supplementary"
        with tempfile.TemporaryDirectory() as temp:
            dest = Path(temp)
            summary = rebuild(inputs=self.inputs, supplementary=dest)
            self.assertEqual(summary, json.loads((published / "summary.json").read_text()))
            tables = list(dest.glob("Table_S*.tsv")) + \
                [dest / "figure_data" / "candidate_figure_data.tsv"]
            self.assertEqual(len(tables), 14)
            for path in tables:
                self.assertEqual(path.read_bytes(), (published / path.relative_to(dest)).read_bytes(),
                                 msg=str(path.name))

    def test_independent_public_validation(self):
        """Validate all released ranks and results without importing the production scorer."""
        counts = validate(root=ROOT)
        self.assertEqual(len(counts), 13)
        self.assertEqual(counts["public_gene_background"], 8171)
        self.assertEqual(counts["within_gene_distinguishing_records"], 16)
