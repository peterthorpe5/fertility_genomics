"""Optional offline browser tests, run with Python Playwright installed."""

import os
import tempfile
import unittest
from pathlib import Path
from xml.etree import ElementTree
from zipfile import ZipFile

from playwright.sync_api import sync_playwright

APP = Path(__file__).resolve().parents[1] / "index.html"
NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"


class OfflineTests(unittest.TestCase):
    """Open the built file without network access and exercise the visible controls."""

    def setUp(self) -> None:
        """Start a clean, offline browser and record console exceptions."""
        api = sync_playwright().start()
        self.addCleanup(api.stop)
        browser = api.chromium.launch(
            executable_path=os.environ.get("SPERM_CHROMIUM"), headless=True
        )
        self.addCleanup(browser.close)
        self.page = browser.new_page(
            viewport={"width": 1440, "height": 960}, accept_downloads=True
        )
        self.page.context.set_offline(True)
        self.page.set_default_timeout(8000)
        self.errors = []
        self.page.on("pageerror", lambda error: self.errors.append(error))
        self.page.goto(APP.as_uri())
        self.page.wait_for_selector("#rankTable tr[data-id]")

    def tearDown(self) -> None:
        """Fail on uncaught errors, including errors in event listeners."""
        self.assertEqual(self.errors, [])

    def test_interaction(self) -> None:
        """Exercise weight changes, filters, ranking, profiles and downloads."""
        p = self.page
        self.assertEqual(p.inner_text("#total"), "770")
        p.click(".toggle")
        self.assertIn("739 of 770", p.inner_text("#rankNote"))
        self.assertTrue(p.is_disabled("#w-tm_bonus"))
        self.assertIn("13 of the original top 20", p.inner_text("#rankNote"))
        p.select_option("#plotMode", value="ranks")
        p.click("#reset")
        p.fill("#num-tm_bonus", "3")
        p.press("#num-tm_bonus", "Enter")
        self.assertEqual(p.input_value("#w-tm_bonus"), "3")
        p.press("#w-tm_bonus", "ArrowRight")
        self.assertEqual(p.input_value("#num-tm_bonus"), "3.5")
        p.click("#filters")
        p.select_option("[name=assay]", value="0.5")
        p.click("#filtersForm button[type=submit]")
        self.assertEqual(p.inner_text("#total"), "304 of 770")
        p.click("#clear")
        p.click("#reset")
        p.click("#next")
        self.assertIn("21–40", p.inner_text("#pagination"))
        p.click("#prev")
        p.click("[data-sort=testis]")
        p.click("tr[data-id]")
        p.click("#allTissues")
        self.assertEqual(p.locator("#modalContent .bar").count(), 68)
        p.click("#close")
        p.click("#heat")
        self.assertEqual(p.locator(".heat-grid tbody tr").count(), 68)
        self.assertEqual(p.locator(".heat-grid th").count(), 11)
        p.click("#close")
        p.fill("#query", "CATSPERZ")
        self.assertIn("CATSPERZ", p.inner_text("#geneHead"))
        p.click("[data-tab=points]")
        self.assertIn("202 → 202", p.inner_text("#profile"))
        p.click("[data-tab=evidence]")
        self.assertIn("ENSG00000219435", p.inner_text("#profile"))
        p.select_option("#plotMode", value="sperm")
        with p.expect_download() as image:
            p.click("#savePlot")
        self.assertEqual(image.value.path().read_bytes()[:8], b"\x89PNG\r\n\x1a\n")
        p.fill("#query", "no_such_identifier")
        self.assertTrue(p.is_disabled("#export"))
        p.click("#clear")
        p.click("#guide")
        p.click("#more")
        self.assertIn("PXD037531", p.inner_text("#modalContent"))
        p.click("#close")
        p.set_viewport_size({"width": 390, "height": 844})
        self.assertTrue(p.evaluate("document.body.scrollWidth <= innerWidth"))

    def test_transcripts(self) -> None:
        """Keep transcript usage distinct from gene medians and handle absent data."""
        p = self.page
        p.click("#transcripts")
        self.assertEqual(p.inner_text("#total"), "198")
        self.assertTrue(p.is_hidden("#heat"))
        p.select_option("#metric", value="usage")
        self.assertIn("Within-gene share", p.inner_text("#profile"))
        p.select_option("#cohort", value="all")
        self.assertEqual(p.inner_text("#total"), "371")
        p.click("#filters")
        p.select_option("[name=tm]", value="unknown")
        p.click("#filtersForm button[type=submit]")
        self.assertEqual(p.inner_text("#total"), "164 of 371")
        p.click("#clear")
        p.fill("#query", "ERICH6B")
        p.click("[data-tab=evidence]")
        self.assertIn("No distinct comparator", p.inner_text("#profile"))
        p.click("#clear")
        p.select_option("#cohort", value="peptides")
        self.assertEqual(p.inner_text("#total"), "8")
        p.click("#genes")
        self.assertEqual(p.inner_text("#total"), "770")

    def test_workbooks(self) -> None:
        """Verify both workbook layouts, row counts, panes and formula caches."""
        p = self.page
        for mode, count, last, total in (
            ("genes", 770, "BS", "C6"), ("transcripts", 198, "L", "D6")
        ):
            p.click("#" + mode)
            p.click(".toggle")
            with p.expect_download(timeout=30000) as download:
                p.click("#export")
            with tempfile.TemporaryDirectory() as folder:
                path = Path(folder) / "report.xlsx"
                download.value.save_as(path)
                with ZipFile(file=path) as workbook:
                    self.assertIsNone(workbook.testzip())
                    for i in range(1, 5):
                        name = f"xl/worksheets/sheet{i}.xml"
                        root = ElementTree.fromstring(workbook.read(name))
                        self.assertIsNotNone(root.find(f".//{NS}pane"))
                        ref = root.find(f"{NS}autoFilter").get("ref")
                        if i != 2:
                            rows = root.findall(f"{NS}sheetData/{NS}row")
                            actual = sum(int(r.get("r")) > 5 for r in rows)
                            self.assertEqual(actual, count)
                        if i == 3:
                            node = root.find(f".//{NS}c[@r='{total}']")
                            self.assertIn("ROUND(SUM(", node.find(f"{NS}f").text)
                            self.assertGreater(float(node.find(f"{NS}v").text), 0)
                        if i == 4:
                            self.assertEqual(ref, f"B5:{last}{count + 5}")


if __name__ == "__main__":
    unittest.main()
