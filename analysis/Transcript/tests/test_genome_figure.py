"""Test the scientific mapping, figure geometry and portable native exports."""

from __future__ import annotations

import sys
import tempfile
import unittest
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pandas as pd
from lxml import etree

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "figures" / "code"))

from genome_figure import (
    annular_sector,
    chromosome_sectors,
    fit_scene,
    genome_inputs,
    genome_scene,
    write_genome_sources,
)
from figure_scene import Scene, validate_scene
from figure_export import NS, export_editable_pptx
from figure_data import load_data


class GenomeFigureTests(unittest.TestCase):
    """Exercise real candidate membership and reject invalid genome inputs."""

    @classmethod
    def setUpClass(cls) -> None:
        """Load the frozen manuscript candidates once."""
        cls.data, _ = load_data(directory=ROOT / "supplementary" / "figure_data",
                                model_path=ROOT / "inputs" / "gene_model_geometry.json")
        cls.length_path = (
            ROOT / "inputs" / "GRCh38_primary_chromosome_lengths.tsv"
        )
        cls.locations, cls.lengths = genome_inputs(
            data=cls.data, length_path=cls.length_path
        )
        cls.scene = genome_scene(locations=cls.locations, lengths=cls.lengths)

    def test_memberships_and_midpoints(self) -> None:
        """All 371 loci are midpoints with independently verified highlight sets."""
        expected = self.data[
            ["gencode_transcript_start", "gencode_transcript_end"]
        ].mean(axis=1)
        np.testing.assert_array_equal(self.locations["midpoint_bp"], expected)
        self.assertEqual(self.locations["gencode_seqname"].nunique(), 24)
        self.assertEqual(
            self.locations["linear_group"].value_counts().to_dict(),
            {
                "other_review": 170,
                "other_strict": 173,
                "top20_CDS": 20,
                "distinguishing_match": 8,
            },
        )
        match_genes = set(
            self.locations.loc[
                self.locations["distinguishing_match"], "gene_symbol"
            ]
        )
        self.assertEqual(
            match_genes,
            {
                "C2orf74",
                "PPP1CC",
                "NDRG3",
                "BRD8",
                "PRDX4",
                "NXT2",
                "PFKP",
                "CAPZB",
            },
        )
        self.assertEqual(int(self.locations["review_member"].sum()), 198)

    def test_invalid_coordinates_and_keys_are_rejected(self) -> None:
        """Invalid and duplicate loci cannot enter the figure."""
        for column, value in (
            ("gencode_transcript_start", 0),
            ("gencode_transcript_end", 999_999_999),
            ("gencode_transcript_start", np.nan),
            ("gencode_seqname", "chrUn"),
            ("gene_id", self.data.loc[1, "gene_id"]),
        ):
            with self.subTest(column=column, value=value):
                changed = self.data.copy()
                changed.loc[0, column] = value
                with self.assertRaises(ValueError):
                    genome_inputs(data=changed, length_path=self.length_path)

    def test_sectors_use_physical_chromosome_lengths(self) -> None:
        """Arc extents preserve chromosome-size ratios and equal gaps."""
        sectors = chromosome_sectors(lengths=self.lengths)
        first, second = sectors["chr1"], sectors["chr2"]
        self.assertAlmostEqual(
            (first[1] - first[0]) / (second[1] - second[0]),
            248_956_422 / 242_193_529,
        )
        self.assertAlmostEqual(second[0] - first[1], 1.5)
        self.assertAlmostEqual(sectors["chrY"][1] + 1.5, 270)
        for gap in (-1, 15, np.inf, np.nan):
            with self.assertRaises(ValueError):
                chromosome_sectors(lengths=self.lengths, gap_degrees=gap)

    def test_all_plotted_memberships_are_retained(self) -> None:
        """Every candidate has one linear mark and its expected ring marks."""
        names = [item.get("name", "") for item in self.scene.elements]
        for ring, count in (
            ("strict", 371),
            ("review", 198),
            ("top20", 20),
            ("distinguishing", 8),
        ):
            self.assertEqual(
                sum(name.startswith(f"ring_{ring}_ENST") for name in names),
                count,
            )
        self.assertEqual(
            sum(name.startswith("linear_ENST") for name in names), 371
        )
        self.assertEqual(
            sum(name.startswith("chromosome_chr") for name in names), 24
        )
        validate_scene(scene=self.scene)

    def test_annular_polygons_and_input_guards(self) -> None:
        """Annular paths include both boundaries and reject bad radii."""
        scene = Scene(key="sector", title="sector", notes="")
        annular_sector(
            scene=scene,
            cx=100,
            cy=100,
            inner=30,
            outer=40,
            start=0,
            end=90,
            colour="#0072B2",
            name="sector",
        )
        self.assertEqual(scene.elements[0]["kind"], "polygon")
        self.assertGreater(len(scene.elements[0]["points"]), 80)
        with self.assertRaises(ValueError):
            annular_sector(
                scene=scene,
                cx=0,
                cy=0,
                inner=40,
                outer=30,
                start=0,
                end=90,
                colour="#0072B2",
                name="bad",
            )
        for points in ([[0, 0], [1, 1]], [[0, 0], [1, 1], [np.nan, 2]]):
            with self.assertRaises(ValueError):
                scene.polygon(points=points, fill="#0072B2")

    def test_deck_fit_scales_coordinates_and_fonts_uniformly(self) -> None:
        """The shared deck preserves the full-size figure's aspect ratio."""
        fitted = fit_scene(scene=self.scene)
        self.assertEqual((fitted.width, fitted.height), (1600, 1120))
        self.assertEqual(
            fitted.elements[0]["size"], self.scene.elements[0]["size"] * 0.875
        )
        polygon = next(
            item for item in self.scene.elements if item["kind"] == "polygon"
        )
        fitted_polygon = next(
            item for item in fitted.elements if item["kind"] == "polygon"
        )
        np.testing.assert_allclose(
            fitted_polygon["points"],
            np.array(polygon["points"]) * 0.875 + np.array([100, 0]),
        )
        validate_scene(scene=fitted)
        self.assertEqual(self.scene.width, 1600)
        with self.assertRaises(ValueError):
            fit_scene(scene=self.scene, width=0)

    def test_sources_and_native_powerpoint(self) -> None:
        """The portable output has editable paths and complete TSVs."""
        with tempfile.TemporaryDirectory() as temporary:
            destination = Path(temporary)
            write_genome_sources(
                locations=self.locations,
                lengths=self.lengths,
                output_directory=destination,
            )
            sources = pd.read_csv(
                filepath_or_buffer=destination
                / "figure8_genome_locations.tsv",
                sep="\t",
            )
            counts = pd.read_csv(
                filepath_or_buffer=destination
                / "figure8_chromosome_counts.tsv",
                sep="\t",
            )
            self.assertEqual(len(sources), 371)
            self.assertEqual(
                counts[
                    [
                        "strict_n",
                        "review_n",
                        "top20_CDS_n",
                        "distinguishing_match_n",
                    ]
                ]
                .sum()
                .tolist(),
                [371, 198, 20, 8],
            )
            output = destination / "genome.pptx"
            export_editable_pptx(
                scenes=[self.scene],
                template=ROOT / "inputs" / "figure_theme.pptx",
                output_path=output,
            )
            with ZipFile(output) as archive:
                slide = etree.fromstring(archive.read("ppt/slides/slide1.xml"))
                self.assertFalse(slide.xpath(".//p:pic", namespaces=NS))
                self.assertEqual(
                    len(slide.xpath(".//a:custGeom", namespaces=NS)), 120
                )
                self.assertEqual(
                    len(
                        slide.xpath(
                            ".//a:custGeom/a:pathLst/a:path/a:close",
                            namespaces=NS,
                        )
                    ),
                    120,
                )


if __name__ == "__main__":
    unittest.main(verbosity=2)
