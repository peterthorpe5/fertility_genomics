"""Ensure the complete figure set is reproducible with the paper's numbering."""

import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from PIL import Image

import assemble_figures as figures


class TestAssembly(unittest.TestCase):
    """Test source resolution, destinations, TIFF metadata and script dispatch."""

    def test_dispatch(self):
        """Verify the three independent build commands and enforce subprocess failures."""
        with patch.object(figures.subprocess, "run") as run:
            figures.regenerate(base=figures.HERE)
            self.assertEqual(run.call_count, 3)
            self.assertTrue(all(call.kwargs["check"] for call in run.call_args_list))

    def test_artwork(self):
        """Copy the 18 released PDFs into a fresh tree and check representative rendering."""
        with tempfile.TemporaryDirectory() as folder:
            output = Path(folder)
            figures.collect(base=figures.HERE, output=output, tiffs=False)
            self.assertEqual(len(list((output / "PDF").glob("*.pdf"))), 18)
            circle = output / "PDF/Figure_2.pdf"
            self.assertEqual(
                circle.read_bytes(), figures.locate(base=figures.HERE, key="G5").read_bytes()
            )
            tiff = output / "test.tif"
            figures.convert(pdf=circle, tiff=tiff, width=420)
            with Image.open(tiff) as image:
                self.assertIn(image.width, (420, 421))
                self.assertEqual(image.mode, "RGB")
                self.assertEqual(image.info["dpi"][0], 600)
            with self.assertRaises(ValueError):
                figures.locate(base=output, key="T1")
            with self.assertRaises(ValueError):
                figures.locate(base=output, key="X1")
            with self.assertRaises(ValueError):
                figures.convert(pdf=circle, tiff=tiff, width=10)


if __name__ == "__main__":
    unittest.main()

