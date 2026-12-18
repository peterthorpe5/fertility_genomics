"""Numerical and data-separation tests for the public-only analysis."""

import sys
from pathlib import Path
import unittest

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from public_analysis import (bool_values, chromosome_tests, define_sets, public_master,
                             recovery_tests, TRACTABILITY)
from local_go import enrich_go, parse_gmt


class PublicAnalysisTests(unittest.TestCase):
    """Exercise eligibility, independence, ranking boundaries and statistical denominators."""

    def test_boolean_missing_values(self):
        """Missing or negative annotations cannot become protein detections."""
        actual = bool_values(series=pd.Series([True, "False", np.nan, "nan", "1"]))
        self.assertEqual(actual.tolist(), [True, False, False, False, True])

    def test_private_fields_rejected(self):
        """A private proteomic column fails before it can influence a published result."""
        with self.assertRaisesRegex(ValueError, "Non-public"):
            public_master(observations=pd.DataFrame({"prot_present_any": [True]}),
                          universe=pd.DataFrame())

    def test_gencode_mapping_is_not_an_open_targets_record(self):
        """A genomic identifier match does not establish an Open Targets annotation."""
        observations = pd.DataFrame({
            "gene_key": ["A"], "ensembl_gene_id": ["ENSG1"], "target_median_tpm": [10],
            "sperm_present_any": [True], "public_prot_present_any": [True],
            "uniprot_signal_peptide_raw": [None], "uniprot_transmembrane_raw": [None],
            "uniprot_subcellular_location": [None], "uniprot_keywords": [None],
            "uniprot_go_cc": [None], "predicted_target_class": ["unknown"],
        })
        universe = pd.DataFrame({"gene_id": ["ENSG1.1"], "ot_approved_symbol": [None],
                                 **{column: [False] for column in TRACTABILITY}})
        result, _, _ = public_master(observations=observations, universe=universe)
        self.assertTrue(result.gencode_id_mapping_available.iloc[0])
        self.assertFalse(result.ot_annotation_recorded.iloc[0])

    def test_candidate_definitions_and_score(self):
        """Both public assays and testis dominance are necessary; tau alone is insufficient."""
        frame = pd.DataFrame({
            "gene_key": ["A", "B", "C", "D"], "tau": [1, 1, 1, .98],
            "log2_fc_target_vs_max_non_target": [6, 6, -2, 6],
            "is_target_max_tissue": [1, 1, 0, 1], "target_median_tpm": [10] * 4,
            "sperm_present_any": [True] * 4, "sperm_tpm_mean": [1] * 4,
            "public_prot_present_any": [True, False, True, True],
            "any_tractability_flag": [True] * 4,
            "biochemical_accessibility_score_norm": [1, 0, 0, 0],
            "clinvar_hc_present": [False] * 4,
            "clinvar_hc_pathogenic_present": [False] * 4,
            **{column: [True] * 4 for column in TRACTABILITY},
        })
        actual, sets = define_sets(master=frame, reference=pd.DataFrame({"gene_key": ["D"]}))
        self.assertEqual(sets["core_candidates"], ["A", "D"])
        self.assertEqual(sets["strict_candidates"], ["A"])
        self.assertEqual(sets["testis_enriched_rna"], ["A", "B", "D"])
        self.assertEqual(sets["additional_candidates"], ["A"])
        self.assertEqual(actual.priority_score.iloc[0], 13)
        self.assertEqual(actual.core_rank.notna().sum(), 2)

    def test_reference_denominator(self):
        """Unobserved reference genes cannot enter a measured-universe contingency table."""
        keys = ["public_proteome", "sperm_rna", "testis_enriched_rna", "core_candidates",
                "strict_candidates", "tractable_candidates"]
        sets = {key: ["A", "B"] for key in keys}
        sets["reproductive_reference"] = ["A", "UNOBSERVED"]
        result = recovery_tests(sets=sets, observed_genes=["A", "B", "C", "D"])
        self.assertTrue(result.reference_in_universe.eq(1).all())
        self.assertTrue(result[["a", "b", "c", "d"]].sum(axis=1).eq(4).all())
        self.assertTrue(result.fold_enrichment.eq(2).all())

    def test_chromosome_tables_exclude_targets(self):
        """Background contingency cells exclude target genes and BH covers all 168 tests."""
        keys = ["public_proteome", "sperm_rna", "testis_enriched_rna", "strict_candidates",
                "tractable_candidates", "clinvar_high_confidence",
                "clinvar_high_confidence_pathogenic"]
        sets = {key: ["A", "B"] for key in keys}
        universe = pd.DataFrame({"gene_key": ["a", "B", "C", "D"],
                                 "gene_id": ["1", "2", "3", "4"],
                                 "Chromosome": ["chr1", "chr1", "chr1", "chr2"]})
        result = chromosome_tests(sets=sets, universe=universe)
        self.assertEqual(len(result), 168)
        first = result.iloc[0]
        self.assertEqual([first.a, first.b, first.c, first.d], [2, 0, 1, 1])
        self.assertTrue(result.bh_q_all_168.ge(result.fisher_p - 1e-14).all())

    def test_go_library_validation(self):
        """GO accessions and memberships must survive parsing without ambiguity."""
        library = parse_gmt(text="Example (GO:0000001)\t\tA\tB\tA")
        self.assertEqual(library["GO:0000001"], ("Example", {"A", "B"}))
        with self.assertRaises(ValueError):
            parse_gmt(text="Not a GO library")

    def test_go_annotated_background_and_known_probability(self):
        """The tested universe excludes unannotated genes and matches a hand calculation."""
        libraries = {"BP": {"GO:0000001": ("Test", {"A", "B"}),
                             "GO:0000002": ("Other", {"C", "D"})}}
        result = enrich_go(libraries=libraries, queries={"query": ["A", "B", "UNANNOTATED"]},
                           background={"A", "B", "C", "D", "UNANNOTATED"})
        first = result.iloc[0]
        self.assertEqual(first.n_background_annotated, 4)
        self.assertEqual(first.n_query_annotated, 2)
        self.assertAlmostEqual(first.p_value, 1 / 6)
        self.assertAlmostEqual(first.bh_q_all_go_within_query, 1 / 3)
        with self.assertRaises(ValueError):
            enrich_go(libraries=libraries, queries={"bad": ["OUTSIDE"]}, background={"A"})


if __name__ == "__main__":
    unittest.main()
