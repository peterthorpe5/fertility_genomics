"""Check the Word figures, editable slides and their numerical source tables."""

from __future__ import annotations

import json
import re
import sys
import tempfile
import unittest
from pathlib import Path
from zipfile import ZipFile

import pandas as pd
from lxml import etree

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "figures" / "code"))

from make_figures import make_figures
from figure_panels import standalone_panels
from figure_layouts import build_scenes
from figure_scene import validate_scene
from figure_data import load_data, summarise_data


class PublicationTests(unittest.TestCase):
    """Check the published numbers in all presentation formats."""

    @classmethod
    def setUpClass(cls):
        """Read public figure inputs and published slide definitions."""
        cls.figures = ROOT / "figures"
        cls.supp = ROOT / "supplementary"
        cls.inputs = ROOT / "inputs"
        cls.data, cls.models = load_data(
            directory=cls.supp / "figure_data", model_path=cls.inputs / "gene_model_geometry.json"
        )
        cls.scenes = json.loads((cls.figures / "slide_geometry.json").read_text())

    def test_figure_data_and_genome_annotations(self):
        """Verify all counts in the revised panels and the named model examples."""
        counts = summarise_data(data=self.data)
        self.assertEqual((counts["strict"], counts["review"], counts["distinct_cds"],
                          counts["peptide_matches"], counts["distinguishing_matches"]),
                         (371, 198, 159, 143, 8))
        self.assertEqual([counts[k] for k in ("partial", "subset", "superset", "same_cds", "no_comparator")],
                         [75, 70, 14, 38, 1])
        self.assertEqual([counts["rank_one"], counts["max_tpm_testis"]], [264, 342])
        cds = pd.read_csv(next(self.supp.glob("Table_S4_*")), sep="\t").set_index("gene_symbol")
        hits = pd.read_csv(next(self.supp.glob("Table_S8_*")), sep="\t")
        for model in self.models:
            gene = model["gene"]
            self.assertEqual(cds.loc[gene, "biological_review_class"], "cds_changing_candidate")
            self.assertIn(gene, hits.gene_symbol.tolist())

    def test_merged_publication_plots_and_counts(self):
        """Check journal artwork and the structural exception in the combined analysis."""
        import pymupdf

        for n, label in enumerate(("S6","S7","S8","S11","S12","5","S9","S10"),1):
            files = list((self.figures / "plots").glob(f"figure_{n:02}_*.pdf"))
            self.assertEqual(len(files), 1)
            with pymupdf.open(files[0]) as pdf:
                self.assertEqual(len(pdf),1)
                self.assertIn(f"Figure {label}.",pdf[0].get_text())
        frame = pd.read_table(next((ROOT/"supplementary").glob("Table_S4_*.tsv")))
        self.assertEqual(len(frame),198)
        same=frame[frame.transcript_id_with_version==frame.final_reference_transcript_id]
        self.assertEqual(same.gene_symbol.tolist(),["ERICH6B"])
        summary=json.loads((ROOT/"supplementary/summary.json").read_text())
        self.assertEqual([summary[k] for k in ("strict","review","distinct_comparator",
                         "different_cds","any_peptide","distinguishing_candidates")],
                         [371,198,197,159,143,8])

    def test_shapes_editable_and_notes_up_to_date(self):
        """Verify every slide has editable text and native geometry, including the chromosome rings."""
        deck = self.figures / "Transcript_Isoforms_Editable_Figures.pptx"
        with ZipFile(deck) as archive:
            self.assertIsNone(archive.testzip())
            slide_files = [p for p in archive.namelist(
            ) if re.fullmatch(r"ppt/slides/slide\d+.xml", p)]
            self.assertEqual(len(slide_files), 12)
            self.assertEqual(
                len(list((self.figures / "individual_powerpoints").glob("*.pptx"))), 12)
            for index, scene in enumerate(self.scenes, start=1):
                path = f"ppt/slides/slide{index}.xml"
                with self.subTest(slide=path):
                    document = etree.fromstring(archive.read(path))
                    self.assertFalse(document.xpath("//*[local-name()='pic']"))
                    self.assertGreater(len(document.xpath("//*[local-name()='sp']")), 20)
                    self.assertIn(scene["title"], " ".join(
                        document.xpath("//*[local-name()='t']/text()")))
                    notes = etree.fromstring(archive.read(
                        f"ppt/notesSlides/notesSlide{index}.xml"))
                    published = " ".join(notes.xpath("//*[local-name()='t']/text()"))
                    self.assertNotRegex(published, r"\b(?:222|179|145|149|194)\b")
                    extensions = {p.suffix for p in (
                        self.figures / "plots").glob(scene["key"] + ".*")}
                    self.assertEqual(extensions, {".svg", ".png", ".pdf"})
            self.assertIn("genome", self.scenes[7]["key"])
        panels = standalone_panels(scenes=build_scenes(data=self.data, models=self.models))
        self.assertEqual(len(panels), 3)
        for panel in panels:
            validate_scene(scene=panel)

    def test_figure_build_from_supplementary_tables(self):
        """Replay the plotting entry point and check quantities, geometry and exports."""
        with tempfile.TemporaryDirectory() as temp:
            dest = Path(temp)
            data = dest / "data"
            data.mkdir()
            (data / "candidate_figure_data.tsv").write_bytes(
                (self.supp / "figure_data" / "candidate_figure_data.tsv").read_bytes()
            )
            make_figures(inputs=self.inputs, data_directory=data, output=dest / "figures", dpi=72)
            fresh = json.loads((dest / "figures" / "slide_geometry.json").read_text())
            self.assertEqual([s["key"] for s in self.scenes], [s["key"] for s in fresh])
            for released, rebuilt in zip(self.scenes, fresh, strict=True):
                self.assertEqual(released["notes"], rebuilt["notes"])
                expected_text = [e["text"].split()
                                 for e in released["elements"] if e["kind"] == "text"]
                actual_text = [e["text"].split()
                               for e in rebuilt["elements"] if e["kind"] == "text"]
                self.assertEqual(expected_text, actual_text)
                self.assertEqual(len(released["elements"]), len(rebuilt["elements"]))
            for name in ("figure8_genome_locations.tsv", "figure8_chromosome_counts.tsv"):
                self.assertEqual((data / name).read_bytes(),
                                 (self.supp / "figure_data" / name).read_bytes())
            self.assertEqual(len(list((dest / "figures" / "plots").glob("*.svg"))), 12)
            self.assertEqual(len(list((dest / "figures" / "panels").glob("*.pdf"))), 3)
            self.assertEqual(
                len(list((dest / "figures" / "individual_powerpoints").glob("*.pptx"))), 12)
