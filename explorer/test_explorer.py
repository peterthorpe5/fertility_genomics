"""Browser regression tests for the unified offline application."""

import argparse
import logging
import sys
import tempfile
import unittest
import zipfile
from pathlib import Path

from playwright.sync_api import sync_playwright

import build

BROWSER = None
PREVIEW = None
APP = build.ROOT / "index.html"
if not APP.exists():
    APP = build.ROOT.parent / "index.html"


class ExplorerTests(unittest.TestCase):
    """Rebuild the HTML, check linked selection, score controls and real exports."""

    def test_build(self):
        """Build from scratch and reject ragged TSV input."""
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "test.html"
            build.build(output=path, data=build.ROOT / "data")
            self.assertEqual(path.read_bytes(), APP.read_bytes())
            (path.parent / "bad.tsv").write_text("a\tb\nx\n")
            with self.assertRaises(ValueError):
                build.read(data=path.parent, name="bad.tsv")
            with self.assertRaises(ValueError):
                build.build(output=path.parent / "invalid", data=build.ROOT / "data")

    def test_offline(self):
        """Use all three tabs with the network disabled and inspect each download."""
        with sync_playwright() as runner:
            browser = runner.chromium.launch(executable_path=BROWSER)
            page = browser.new_page(
                viewport={"width": 1440, "height": 1000}, accept_downloads=True
            )
            page.set_default_timeout(6000)
            errors = []
            page.on("pageerror", lambda e: errors.append(str(e)))
            page.context.set_offline(True)
            page.goto(APP.as_uri())
            gene = page.frame_locator("#genes")
            tx = page.frame_locator("#tx")
            gene.locator("#geneHead h2").wait_for()
            if PREVIEW:
                page.screenshot(path=PREVIEW / "genes.png")
            gene.locator("#sliders input[type=range]").first.press("ArrowLeft")
            gene.locator("#reset").click()
            page.locator('[data-tab="compare"]').click()
            self.assertIn("21 of 46", page.locator("#total").inner_text())
            if PREVIEW:
                page.screenshot(path=PREVIEW / "compare.png")
            page.select_option("#limit", "0.5")
            self.assertIn("6 of 17", page.locator("#total").inner_text())
            page.select_option("#limit", "1")
            self.assertIn("2 of 6", page.locator("#total").inner_text())
            page.locator("#reset").click()
            page.locator("#rule").select_option("pass")
            self.assertEqual(page.locator("#list tr").count(), 21)
            page.locator("#query").fill("CAPZB")
            self.assertEqual(page.locator("#list tr").count(), 1)
            self.assertIn("301 amino acids", page.locator("#sequence-note").inner_text())
            for btn, expected in [("#export", 2), ("#profile", 41)]:
                with page.expect_download() as dl:
                    page.locator(btn).click()
                self.assertEqual(len(dl.value.path().read_text().splitlines()), expected)
            page.locator("#jumpT").click()
            tx.locator("#identity h2").filter(has_text="CAPZB").wait_for()
            if PREVIEW:
                page.screenshot(path=PREVIEW / "transcripts.png")
            tx.locator("#weights").click()
            tx.locator("input[type=range]").first.press("ArrowLeft")
            tx.locator("#close").click()
            tx.locator("#identity button.text").click()
            page.locator("#jumpG").click()
            gene.locator("#geneHead h2").filter(has_text="CAPZB").wait_for()
            gene.locator("#query").fill("CAPZB")
            for tab, frame in [("genes", gene), ("tx", tx)]:
                page.locator(f'[data-tab="{tab}"]').click()
                with page.expect_download(timeout=30000) as dl:
                    frame.locator("#export").click()
                with zipfile.ZipFile(dl.value.path()) as z:
                    self.assertIsNone(z.testzip())
                    self.assertIn(b"CAPZB", z.read("xl/worksheets/sheet1.xml"))
            page.select_option("#examples", label="PPP1CC")
            self.assertIn("PPP1CC", page.locator("#detail h2").inner_text())
            page.set_viewport_size({"width": 390, "height": 844})
            self.assertLessEqual(page.locator("body").evaluate("e=>e.scrollWidth"), 390)
            self.assertFalse(errors, errors)
            browser.close()


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--browser", default=None)
    parser.add_argument("--preview", type=Path, default=None)
    args = parser.parse_args()
    BROWSER = args.browser
    PREVIEW = args.preview
    unittest.main(argv=[sys.argv[0]], verbosity=2)
