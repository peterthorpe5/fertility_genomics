"""Exercise the ranked views of the self-contained explorer without network access."""

import csv
import logging
import os
import tempfile
import unittest
from pathlib import Path
from zipfile import ZipFile

from playwright.sync_api import sync_playwright

from audit_scores import ROOT, audit

APP = ROOT / "index.html"
if not APP.exists():
    APP = ROOT.parent / "index.html"
BROWSER = os.environ.get("SPERM_CHROMIUM")
LOG = logging.getLogger(__name__)


class GeneDataTests(unittest.TestCase):
    """Reconstruct both ranks using the original matrices."""

    def test_raw_profiles(self) -> None:
        """Check all rows in the worked example and a failed output path."""
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "audit.tsv"
            data = ROOT / "genes/data"
            entries = audit(data=data, destination=out)
            self.assertEqual(len(out.read_text(encoding="utf-8").splitlines()), 771)
            self.assertEqual([entries[i]["symbol"] for i in (0, 1, -1)],
                             ["ACR", "CATSPER4", "NUDC"])
            self.assertEqual(entries[0]["example_score"], 41.695304)
            self.assertEqual(entries[-1]["example_score"], 17.597662)
            self.assertEqual(entries[-1]["study_rank"], 557)
            self.assertEqual(entries[-1]["preference_points"], 0.127428)
            self.assertEqual(sum(r["example_rank"] != r["study_rank"] for r in entries), 770)
            self.assertEqual(sum(r["study_rank"] <= 20 for r in entries[:20]), 5)
            with self.assertRaises(ValueError):
                audit(data=data, destination=out.with_suffix(".txt"))


class RankingTests(unittest.TestCase):
    """Test the visible selections, comparison graphics and download controls."""

    def setUp(self) -> None:
        """Create a clean, offline session and collect uncaught JavaScript exceptions."""
        runtime = sync_playwright().start()
        self.addCleanup(runtime.stop)
        browser = runtime.chromium.launch(executable_path=BROWSER, headless=True)
        self.addCleanup(browser.close)
        self.page = browser.new_page(viewport={"width": 1500, "height": 1050},
                                     accept_downloads=True)
        self.page.set_default_timeout(timeout=10000)
        self.errors = []
        self.page.on("pageerror", lambda error: self.errors.append(str(error)))
        self.page.context.set_offline(offline=True)
        self.page.goto(url=APP.as_uri())
        self.gene = self.page.frame_locator(selector="#genes")
        self.gene.locator(selector_or_locator="#geneHead h2").wait_for()

    def capture(self, *, name: str) -> None:
        """Save a private test preview when a working directory is supplied."""
        folder = os.environ.get("PREVIEW_DIR")
        if folder:
            self.page.screenshot(path=Path(folder) / f"{name}.png", animations="disabled")

    def test_order_and_score(self) -> None:
        """Reproduce the screenshot, return to the best match and inspect both scores."""
        loc = self.gene.locator
        for group in ("Sperm evidence", "Tissue expression"):
            loc(selector_or_locator=f'details[data-label="{group}"] summary').click()
        for key, value in (("rna", "3.5"), ("protein", "8"), ("tau", "10"), ("contrast", "10")):
            field = loc(selector_or_locator="#num-" + key)
            field.fill(value=value)
            field.press(key="Enter")
            self.assertEqual(loc(selector_or_locator="#w-" + key).input_value(), value)
        header = loc(selector_or_locator='[data-sort="score"]')
        header.click()
        header.click()
        first = loc(selector_or_locator="#rankTable tbody tr").first
        self.assertIn("NUDC", first.inner_text())
        self.assertIn("Lowest scores first", loc(selector_or_locator="#rankOrder").inner_text())
        first.click()
        self.assertIn("770 / 770", loc(selector_or_locator="#geneHead").inner_text())
        self.assertIn("17.597662", loc(selector_or_locator="#geneHead").inner_text())
        self.assertIn("1.05×", loc(selector_or_locator=".tissueSummary").inner_text())
        self.assertIn("τ 0.397", loc(selector_or_locator=".tissueSummary").inner_text())
        self.capture(name="reversed")
        loc(selector_or_locator="#pairScores").click()
        self.assertIn("ACR leads by 24.097642", loc(selector_or_locator="#pairDiff").inner_text())
        self.assertIn("0.127428", loc(selector_or_locator="#pairChart").inner_text())
        self.capture(name="pair")
        with self.page.expect_download() as dl:
            loc(selector_or_locator="#savePair").click()
        with dl.value.path().open(encoding="utf-8") as handle:
            comparison = list(csv.reader(handle, delimiter="\t"))
        self.assertEqual(comparison[0], ["Feature", "NUDC", "ACR"])
        loc(selector_or_locator="#pick1").select_option(value="1")
        self.assertIn("CATSPER4", loc(selector_or_locator="#pairDiff").inner_text())
        loc(selector_or_locator="#close").click()
        loc(selector_or_locator="#highest").click()
        self.assertIn("ACR", first.inner_text())
        self.assertEqual(loc(selector_or_locator="#geneHead h2").inner_text(), "ACR")
        self.assertIn("41.695304", loc(selector_or_locator="#geneHead").inner_text())
        self.assertIn("Highest scores first", loc(selector_or_locator="#rankOrder").inner_text())
        self.assertEqual(loc(selector_or_locator="#w-tau").input_value(), "10")
        self.gene.locator(selector_or_locator="body").evaluate("el=>window.scrollTo(0,0)")
        self.capture(name="leader")
        with self.page.expect_download(timeout=30000) as dl:
            loc(selector_or_locator="#export").click()
        with ZipFile(file=dl.value.path()) as workbook:
            self.assertIsNone(workbook.testzip())
            self.assertIn(b"17.597662", workbook.read("xl/worksheets/sheet1.xml"))
        folder = os.environ.get("PREVIEW_DIR")
        if folder:
            dl.value.save_as(path=Path(folder) / "example.xlsx")
        self.assertFalse(self.errors)

    def test_filters_and_plot(self) -> None:
        """Keep cut-offs separate from scoring, including zero TPM outside testis."""
        loc = self.gene.locator
        loc(selector_or_locator="#tissueOnly").click()
        self.assertFalse(loc(selector_or_locator="#useLocation").is_checked())
        self.assertEqual(loc(selector_or_locator="#w-small").input_value(), "0")
        self.assertEqual(loc(selector_or_locator="#plotMode").input_value(), "specificity")
        self.assertIn("tissue points", loc(selector_or_locator="#plotNote").inner_text())
        self.capture(name="tissue")
        with self.page.expect_download() as dl:
            loc(selector_or_locator="#savePlot").click()
        self.assertEqual(dl.value.path().read_bytes()[:8], b"\x89PNG\r\n\x1a\n")
        loc(selector_or_locator="#tissueFilters").click()
        loc(selector_or_locator="#applyStrict").click()
        loc(selector_or_locator="#filtersForm button[type=submit]").click()
        self.assertEqual(loc(selector_or_locator="#total").inner_text(), "199 of 770")
        loc(selector_or_locator="#reset").click()
        self.assertEqual(loc(selector_or_locator="#total").inner_text(), "199 of 770")
        loc(selector_or_locator="#highest").click()
        self.assertEqual(loc(selector_or_locator="#geneHead h2").inner_text(),
                         loc(selector_or_locator="#rankTable tbody .symbol").first.inner_text())
        loc(selector_or_locator="#filters").click()
        loc(selector_or_locator="#clearModal").click()
        loc(selector_or_locator="[name=outside]").fill(value="0")
        loc(selector_or_locator="#filtersForm button[type=submit]").click()
        self.assertIn("Maximum TPM", loc(selector_or_locator="#activeFilters").inner_text())
        self.assertIn("Zero in every other tissue", loc(selector_or_locator=".tissueSummary").inner_text())
        loc(selector_or_locator='[data-remove="outside"]').click()
        self.assertEqual(loc(selector_or_locator="#total").inner_text(), "770")
        loc(selector_or_locator="#query").fill(value="NUDC")
        loc(selector_or_locator="#highest").click()
        self.assertNotEqual(loc(selector_or_locator="#query").input_value(), "")
        loc(selector_or_locator="#query").fill(value="__no_such_gene__")
        self.assertTrue(loc(selector_or_locator="#rankOrder").is_hidden())
        loc(selector_or_locator="#clear").click()
        self.page.set_viewport_size(viewport_size={"width": 390, "height": 844})
        self.assertTrue(loc(selector_or_locator="body").evaluate("el=>el.scrollWidth<=innerWidth"))
        loc(selector_or_locator="#pairScores").click()
        self.assertTrue(loc(selector_or_locator=".pairWrap").evaluate("el=>el.scrollWidth<=el.clientWidth+1"))
        self.capture(name="mobile")
        self.assertFalse(self.errors)

    def test_transcript_scores(self) -> None:
        """Check reversed transcript scores, the multiplier, ties and comparison export."""
        self.page.locator(selector='[data-tab="tx"]').click()
        loc = self.page.frame_locator(selector="#tx").locator
        order = loc(selector_or_locator="#ranking [data-sort=score]")
        order.click()
        order.click()
        self.assertIn("Lowest scores first", loc(selector_or_locator="#rankOrder").inner_text())
        loc(selector_or_locator="#highest").click()
        self.assertEqual(loc(selector_or_locator="#identity h2").inner_text(), "CLEC3B")
        loc(selector_or_locator="#pairScores").click()
        self.assertIn("65 fixed points", loc(selector_or_locator=".pairNote").inner_text())
        self.capture(name="tx_pair")
        loc(selector_or_locator="#close").click()
        loc(selector_or_locator="#weights").click()
        loc(selector_or_locator="#preset").select_option(value="gene")
        self.assertTrue(loc(selector_or_locator="#w-contrast").is_disabled())
        self.assertIn("off", loc(selector_or_locator="#effect").inner_text())
        loc(selector_or_locator="#close").click()
        loc(selector_or_locator="#pairScores").click()
        self.assertIn("0 fixed points", loc(selector_or_locator=".pairNote").inner_text())
        with self.page.expect_download() as dl:
            loc(selector_or_locator="#savePair").click()
        self.assertIn("Fixed points\t0\t0", dl.value.path().read_text(encoding="utf-8"))
        loc(selector_or_locator="#close").click()
        loc(selector_or_locator="#weights").click()
        loc(selector_or_locator="#reset").click()
        self.assertFalse(loc(selector_or_locator="#w-contrast").is_disabled())
        loc(selector_or_locator="#close").click()
        self.assertFalse(self.errors)


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    unittest.main(verbosity=2)
