"""Independently count the non-exclusive and exclusive tractability flags."""

import csv
import unittest
from pathlib import Path


class TestModalities(unittest.TestCase):
    """Check the discussion of intracellular versus surface candidates."""

    def test_tractability_totals(self):
        """Check all 770 core rows and count degradation-only annotations."""
        path = Path(__file__).resolve().parents[1] / "results/core_candidates_ranked.tsv"
        with path.open(encoding="utf-8") as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        keys = [
            "ot_any_small_molecule_tractable",
            "ot_any_antibody_tractable",
            "ot_any_protac_tractable",
        ]
        self.assertEqual(len(rows), 770)
        self.assertTrue(all(r[k] in {"True", "False"} for r in rows for k in keys))
        selected = [r for r in rows if any(r[k] == "True" for k in keys)]
        self.assertEqual(len(selected), 609)
        self.assertTrue(all(r["in_tractable_candidates"] == "True" for r in selected))
        self.assertEqual([sum(r[k] == "True" for r in selected) for k in keys], [215, 259, 493])
        self.assertEqual(
            sum([r[k] for k in keys] == ["False", "False", "True"] for r in selected), 204
        )
        self.assertEqual(sum(r["has_transmembrane"] == "True" for r in selected), 112)
        self.assertEqual(
            sum(
                r[keys[1]] == "True" and r["is_cell_surface_candidate"] == "True"
                for r in selected
            ),
            27,
        )


if __name__ == "__main__":
    unittest.main()
