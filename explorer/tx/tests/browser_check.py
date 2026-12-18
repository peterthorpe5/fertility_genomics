"""Exercise the standalone HTML, including exported files, with the network off.

Optional test dependency: Python Playwright with a Chromium installation.
Set SPERM_CHROMIUM to use an existing Chromium executable.
"""

import logging
import os
import tempfile
import unittest
from io import BytesIO
from pathlib import Path
from xml.etree import ElementTree
from zipfile import ZipFile

from playwright.sync_api import sync_playwright

ROOT = Path(__file__).resolve().parents[1]
NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
LOG = logging.getLogger("transcript_browser_test")


class OfflineBrowserTests(unittest.TestCase):
    """Test the HTML as a reader would open it on a desktop."""

    @classmethod
    def setUpClass(cls):
        """Start a shared headless browser with no server."""
        manager = sync_playwright().start()
        cls.addClassCleanup(manager.stop)
        cls.browser = manager.chromium.launch(
            headless=True, executable_path=os.environ.get("SPERM_CHROMIUM")
        )
        cls.addClassCleanup(cls.browser.close)

    def setUp(self):
        """Create a fresh offline session for each test."""
        self.errors = []
        context = self.browser.new_context(offline=True, accept_downloads=True)
        self.addCleanup(context.close)
        self.page = context.new_page()
        self.page.set_default_timeout(10000)
        self.page.on("pageerror", lambda err: self.errors.append(str(err)))
        self.page.on("request", lambda req: self.errors.append(req.url)
                     if req.url.startswith(("https:", "http:")) else None)
        self.page.goto((ROOT / "Transcript_Isoforms.html").as_uri())
        self.assertFalse(self.page.is_visible("#notice"))

    def tearDown(self):
        """Fail on page errors or any attempt to contact an external server."""
        self.assertEqual(self.errors, [])

    def download(self, *, selector: str) -> bytes:
        """Capture a download for validation without retaining files.

        Args:
            selector: CSS selector of the export button.

        Returns:
            Complete binary contents of the downloaded file.
        """
        with self.page.expect_download() as download:
            self.page.click(selector)
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "export"
            download.value.save_as(path)
            LOG.info("Verified download of %s", download.value.suggested_filename)
            return path.read_bytes()

    def test_navigation(self):
        """Exercise candidate sets, selection, sorting, paging and empty results."""
        page = self.page
        for key, count in (("strict", 371), ("sperm", 207), ("review", 198),
                           ("cds", 159), ("matched", 143), ("distinct", 8)):
            page.click(f"[data-set={key}]")
            self.assertEqual(page.inner_text("#total"), str(count))
            self.assertEqual(page.locator("#chart [data-id]").count(), count)
        page.click("[data-set=strict]")
        page.click("[data-sort=score]")
        self.assertIn("CLEC3B", page.inner_text("#ranking tbody tr:first-child"))
        page.click("#pager [data-page='1']")
        self.assertIn("21–40", page.inner_text("#pager"))
        page.press("#ranking tbody tr:first-child", "Enter")
        page.click("#find")
        self.assertIn("Rank 21", page.inner_text("#identity"))
        page.fill("#query", "VASGLNPSIQK")
        self.assertIn("PPP1CC", page.inner_text("#identity"))
        page.fill("#query", "not-a-candidate")
        self.assertTrue(page.is_disabled("#export"))
        page.click("[data-action=clear]")
        self.assertEqual(page.inner_text("#total"), "371")
        for name in ("tpm", "contrast", "ranks", "usage"):
            page.select_option("#plotMode", value=name)
            svg = ElementTree.fromstring(self.download(selector="#savePlot"))
            self.assertEqual(svg.get("role"), "img")
        page.locator("#chart circle[data-id]").last.dispatch_event("click")
        page.click("[data-action=tissues]")
        self.assertEqual(page.locator(".barlist").count(), 2)
        page.keyboard.press("Escape")
        page.set_viewport_size({"width": 390, "height": 844})
        self.assertTrue(page.evaluate("document.body.scrollWidth <= innerWidth"))

    def test_scores(self):
        """Restore defaults after changing weights, multiplier and presets."""
        page = self.page
        page.click("#fig5")
        page.click("#weights")
        page.click("#useLocation")
        self.assertIn("18 of top 20", page.inner_text("#effect"))
        self.assertTrue(page.is_disabled("#w-tm"))
        page.select_option("#preset", value="transcript")
        self.assertEqual(page.input_value("#num-rna"), "0")
        page.select_option("#preset", value="gene")
        self.assertEqual(page.input_value("#num-mult"), "0")
        page.click("#reset")
        page.fill("#num-surface", "5")
        page.press("#num-surface", "Tab")
        self.assertEqual(page.input_value("#w-surface"), "5")
        page.press("#w-use", "ArrowRight")
        self.assertEqual(page.input_value("#num-use"), "12.5")
        page.click("#reset")
        self.assertIn("0 ranks changed", page.inner_text("#effect"))
        page.click("#movement")
        self.assertEqual(page.input_value("#plotMode"), "ranks")
        page.click("#tabs [data-tab=points]")
        self.assertIn("Total points", page.inner_text("#detail"))
        page.click("#tabs [data-tab=evidence]")
        self.assertIn("PXD037531", page.inner_text("#detail"))

    def test_guide_and_peptides(self):
        """Check examples, transcript geometry and a filtered peptide export."""
        page = self.page
        page.click("#help")
        for topic in ("sets", "usage", "evidence", "structure", "peptides",
                      "score", "filters", "sources", "start"):
            page.click(f".guide nav [data-help={topic}]")
            self.assertTrue(page.inner_text(".guide h3"))
        page.click("[data-example=ERICH6B]")
        self.assertIn("itself", page.inner_text("#detail"))
        page.click("#help")
        page.click("[data-example=PRDX4]")
        page.click("[data-action=matches]")
        page.check("#within")
        data = self.download(selector="#pepSave").decode("utf-8")
        self.assertEqual(len(data.splitlines()), 6)
        page.fill("#pepQuery", "IPGTQSR")
        self.assertEqual(page.inner_text("#pepCount"), "1 of 12")
        page.click("#close")
        page.click("#tabs [data-tab=structure]")
        page.click("[data-action=intervals]")
        self.assertIn("Candidate CDS", page.inner_text("#modalBody"))
        page.click("#close")
        page.click("[data-action=diagram]")
        model = self.download(selector="#modelSave")
        self.assertIn(b"ENST00000379349", model)
        self.assertIn("PRDX4", ElementTree.fromstring(model).get("aria-label"))

    def test_workbook(self):
        """Verify selected rows, XML integrity, formula caches and all six sheets."""
        page = self.page
        for key, count, pairs in (("", 371, 1857), ("zero", 55, 0), ("within", 8, None)):
            if key:
                page.click("#filters")
                page.select_option("select[name=peptide]", value=key)
                page.click("#filterForm [type=submit]")
            tsv = self.download(selector="#tsv").decode("utf-8").splitlines()
            self.assertEqual(len(tsv), count + 1)
            book = self.download(selector="#export")
            with ZipFile(file=BytesIO(book)) as archive:
                self.assertIsNone(archive.testzip())
                for index in range(1, 7):
                    xml = archive.read(f"xl/worksheets/sheet{index}.xml")
                    root = ElementTree.fromstring(xml)
                    self.assertIsNotNone(root.find(f"{NS}autoFilter"))
                    self.assertIsNotNone(root.find(f".//{NS}pane"))
                    rows = [r for r in root.findall(f".//{NS}row") if int(r.get("r")) > 5]
                    if index == 6:
                        if pairs is not None:
                            self.assertEqual(len(rows), pairs)
                    elif index != 2:
                        self.assertEqual(len(rows), count)
                    if index == 3:
                        for row, line in zip(rows, tsv[1:]):
                            cells = row.findall(f"{NS}c")
                            total = float(cells[2].findtext(f"{NS}v"))
                            parts = sum(float(c.findtext(f"{NS}v")) for c in cells[3:])
                            self.assertIsNotNone(cells[2].find(f"{NS}f"))
                            self.assertAlmostEqual(total, parts, places=5)
                            self.assertAlmostEqual(total, float(line.split("\t")[3]))


    def test_weight_help(self) -> None:
        """Open all 22 slider cards, the switch and the 23 breakdown entries."""
        page = self.page
        original = page.inner_text("#ranking tbody")
        page.click("#weights")
        page.eval_on_selector_all("#modalBody details", "els => els.forEach(e => e.open = true)")
        buttons = page.locator(".slider [data-explain]")
        self.assertEqual(buttons.count(), 22)
        for button in buttons.all():
            key = button.get_attribute("data-explain")
            button.click()
            title = page.inner_text("#weight-tip-title")
            self.assertEqual(title, page.get_attribute("#w-" + key, "aria-label"))
            self.assertIn("PPP1CC", page.inner_text("#weight-example"))
            self.assertTrue(page.is_visible("#weight-meaning"))
            self.assertTrue(page.is_visible("#weight-rule"))
            page.keyboard.press("Escape")
            self.assertTrue(page.is_visible("#modal"))
            self.assertFalse(page.is_visible("#weight-tip"))
        page.click("[data-explain=location]")
        self.assertTrue(page.is_checked("#useLocation"))
        page.click(".wh-close")
        page.click("#useLocation")
        page.click(".slider [data-explain=surface]")
        self.assertIn("off", page.inner_text("#weight-note"))
        page.click("#reset")
        page.click("#close")
        page.click("#tabs [data-tab=points]")
        buttons = page.locator("#detail [data-explain]")
        self.assertEqual(buttons.count(), 23)
        for button in buttons.all():
            button.click()
            self.assertIn("point", page.inner_text("#weight-example"))
            page.keyboard.press("Escape")
        self.assertEqual(original, page.inner_text("#ranking tbody"))

    def test_usage_help(self) -> None:
        """Exercise live recalculation, keyboard, small screens and empty filters."""
        page = self.page
        page.click("#weights")
        button = page.locator(".slider [data-explain=contrast]")
        button.press("Enter")
        self.assertIn("fourfold", page.inner_text("#weight-rule"))
        self.assertIn("4.73486 points", page.inner_text("#weight-example"))
        page.press("#w-contrast", "ArrowRight")
        self.assertEqual(page.inner_text("#weight-setting"), "12.5")
        self.assertIn("4.93215 points", page.inner_text("#weight-example"))
        page.keyboard.press("Escape")
        self.assertTrue(button.evaluate("el => document.activeElement === el"))
        self.assertTrue(page.is_visible("#modal"))
        page.set_viewport_size({"width": 390, "height": 844})
        button.click()
        bounds = page.locator("#weight-tip").bounding_box()
        self.assertTrue(0 <= bounds["x"] < bounds["x"] + bounds["width"] <= 390)
        self.assertTrue(0 <= bounds["y"] < bounds["y"] + bounds["height"] <= 844)
        page.click("#close")
        page.fill("#query", "unmatched-identifier")
        page.click("#weights")
        button.click()
        self.assertFalse(page.is_visible("#weight-example"))
        self.assertEqual(page.inner_text("#weight-tip-title"), "Usage contrast")


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    unittest.main(verbosity=2)
