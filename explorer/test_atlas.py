"""Validate the linked views and downloads offline on the released data."""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import logging
import sys
import tempfile
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

import build
import prepare_atlas as prep
from playwright.sync_api import sync_playwright

ROOT = Path(__file__).resolve().parent
APP = (
    ROOT / "index.html"
    if (ROOT / "index.html").exists()
    else ROOT.parent / "index.html"
)
BROWSER = None


class DataTests(unittest.TestCase):
    """Check imported annotations and every candidate/tissue combination."""

    def test_snapshot(self):
        """Check coverage, release boundaries and the two distinct denominators."""
        atlas = json.loads(gzip.decompress((ROOT / "data/atlas.json.gz").read_bytes()))
        studies = build.read(data=ROOT / "data", name="candidates.tsv")
        hpa = build.read(data=ROOT / "data", name="hpa_profiles.tsv.gz")
        genes = build.read(data=ROOT / "genes/data", name="genes.tsv")
        by_id = {x[0]: x for x in atlas["features"]}
        self.assertEqual(len(by_id), 76659)
        self.assertEqual(sum(x[6] == 49 for x in by_id.values()), 76558)
        self.assertEqual(
            {x[0] for x in by_id.values() if x[7]}, {r["id"] for r in genes}
        )
        self.assertEqual(sum(g[-1] for g in by_id.values()), 770)
        self.assertEqual(sum(len(p[0]) == 2 for p in atlas["panels"].values()), 197)
        self.assertEqual(sum(len(p[1]) for p in atlas["panels"].values()), 3846)
        for _, _, chrom, first, last, strand, *_ in by_id.values():
            self.assertTrue(1 <= first <= last <= atlas["lengths"][chrom])
            self.assertIn(strand, "+-")
        profiles = {}
        for r in studies:
            key = r["gene_id"]
            self.assertIn(key, by_id)
            structural, usage = atlas["panels"][key]
            self.assertEqual(structural[0][0], r["transcript"])
            for tx, chrom, strand, exons, cds, *_ in structural + usage:
                self.assertTrue(exons)
                self.assertEqual((chrom, strand), (r["chromosome"], r["strand"]))
                for a, b in cds:
                    self.assertTrue(any(c <= a <= b <= d for c, d in exons))
            for model in usage:
                if model[0] == r["transcript43"] and r["hpa_matched"] == "True":
                    profiles[key] = model[-1]
        self.assertEqual(len(profiles), 367)
        index = {t: 2 * i for i, (t, _) in enumerate(atlas["tissues"])}
        for r in hpa:
            vals = profiles[r["gene_id"]]
            i = index[r["tissue"]]
            self.assertAlmostEqual(vals[i], float(r["median_share"]), places=7)
            self.assertAlmostEqual(
                vals[i + 1],
                float(r["median_transcript_tpm"]),
                delta=max(1e-9, vals[i + 1] * 1e-7),
            )

    def test_calculation(self):
        """Do not divide tissue medians. Reject negative and non-finite TPM."""
        rows = {"x": {"a": 5, "b": 1, "c": 0}, "y": {"a": 5, "b": 9, "c": 0}}
        result = prep.tissue_profiles(matrix=rows, groups=[["a", "b", "c"]])
        self.assertAlmostEqual(result["x"][0], 0.1)
        self.assertEqual(result["x"][1], 1)
        for bad in (-0.1, float("nan"), float("inf")):
            rows["x"]["a"] = bad
            with self.assertRaises(ValueError):
                prep.tissue_profiles(matrix=rows, groups=[["a"]])

    def test_import(self):
        """Validate GTF coordinates, duplicates, wrong hashes and corrupt input."""
        with tempfile.TemporaryDirectory() as folder:
            target = Path(folder) / "tiny.gz"
            gene = "ENSG00000000001"
            tx = "ENST00000000001.1"
            lines = [
                f'chr2\tsrc\t{feature}\t31\t44\t.\t-\t.\tgene_id "{gene}.1"; gene_name "A"; transcript_id "{tx}";\n'
                for feature in ("gene", "transcript", "exon", "CDS")
            ]
            target.write_bytes(gzip.compress("".join(lines).encode()))
            args = {
                "path": target,
                "wanted": {gene},
                "extra": {gene},
                "digest": hashlib.sha256(target.read_bytes()).hexdigest(),
            }
            models, fallback = prep.models(**args)
            self.assertEqual(fallback[gene], ["A", "chr2", 31, 44, "-"])
            self.assertEqual(models[gene][tx.split(".")[0]][3], [[31, 44]])
            target.write_bytes(gzip.compress("".join(lines + lines).encode()))
            with self.assertRaises(ValueError):
                prep.models(**args)
            args["digest"] = hashlib.sha256(target.read_bytes()).hexdigest()
            with self.assertRaises(ValueError):
                prep.models(**args)
            with self.assertRaises(ValueError):
                prep.save(output=target, bundle={})
            good = Path(folder) / "test.json.gz"
            prep.save(output=good, bundle={"value": 5})
            self.assertEqual(
                json.loads(gzip.decompress(good.read_bytes())), {"value": 5}
            )
            ragged = Path(folder) / "bad.tsv"
            ragged.write_text("A\tB\n1\n")
            with self.assertRaises(ValueError):
                list(prep.records(path=ragged))
            with self.assertRaises(FileNotFoundError):
                prep.atlas(research=Path(folder), gtf43=target, gtf47=target)


class InteractionTests(unittest.TestCase):
    """Interact with real controls on a network-disabled browser."""

    def test_views(self):
        """Test weights, linking, selection, zoom, search, exports and missing data."""
        with sync_playwright() as runner:
            browser = runner.chromium.launch(executable_path=BROWSER)
            page = browser.new_page(
                viewport={"width": 1270, "height": 960}, accept_downloads=True
            )
            page.context.set_offline(True)
            page.set_default_timeout(8000)
            errors = []
            page.on("pageerror", lambda exc: errors.append(str(exc)))
            page.goto(APP.as_uri())
            gene = page.frame_locator("#genes")
            gene.locator("#adjust").click()
            gene.locator("#sliders input[type=range]").first.press("ArrowLeft")
            self.assertTrue(gene.locator(".editFlag").is_visible())
            gene.locator("#reset").click()
            self.assertFalse(gene.locator(".editFlag").is_visible())
            selected = gene.locator("#geneHead h2").inner_text()
            gene.locator(".mapbtn").first.click()
            page.locator("#circle svg").wait_for()
            self.assertEqual(page.locator("#gTitle").inner_text(), selected)
            page.fill("#gSearch", "ENST00000433834.5")
            page.press("#gSearch", "Enter")
            self.assertEqual(page.locator("#gTitle").inner_text(), "CAPZB")
            self.assertIn("SLC66A1", page.locator("#neighbours").text_content())
            self.assertEqual(page.locator("#circle [data-chr]").count(), 24)
            self.assertEqual(
                page.locator("#circle [data-pick]").count(), 770 + 371 - 14
            )
            for button in ("saveCircle", "saveWindow", "saveRegion"):
                with page.expect_download() as dl:
                    page.click("#" + button)
                file = dl.value.path()
                if button == "saveRegion":
                    self.assertIn("19338775\t19485600", file.read_text())
                else:
                    self.assertTrue(ET.parse(file).getroot().tag.endswith("svg"))
            width = page.locator("#range").inner_text()
            page.click("#zoomIn")
            self.assertNotEqual(page.locator("#range").inner_text(), width)
            page.click("#zoomOut")
            page.click("#home")
            page.locator("#neighbours [data-pick='ENSG00000040487'] text").click()
            self.assertEqual(page.locator("#gTitle").inner_text(), "SLC66A1")
            page.click("#gPrev")
            page.click("#gNext")
            self.assertEqual(page.locator("#gTitle").inner_text(), "SLC66A1")
            page.click("#fit")
            self.assertIn("midpoints", page.locator("#neighbours").text_content())
            page.locator("#circle [data-chr=chr7] text").click()
            self.assertEqual(page.input_value("#chrom"), "chr7")
            page.select_option("#chrom", "chrM")
            self.assertIn("MT-", page.locator("#gTitle").inner_text())
            page.select_option("#examples", label="CAPZB")
            page.click("#gLinks [data-open=iso]")
            page.locator("#models svg").wait_for()
            self.assertIn("27.0%", page.locator("#models").text_content())
            self.assertIn("2.9%", page.locator("#models").text_content())
            self.assertIn("61.8%", page.locator("#models").text_content())
            self.assertEqual(page.locator("#models [data-enst]").count(), 4)
            page.click("#expand")
            self.assertEqual(page.locator("#models [data-enst]").count(), 15)
            page.select_option("#tissue", index=0)
            self.assertIn("Adipose Tissue", page.locator("#models").text_content())
            page.uncheck("#compress")
            self.assertIn("Genomic scale", page.locator("#models").text_content())
            with page.expect_download() as dl:
                page.click("#saveUsage")
            self.assertEqual(len(dl.value.path().read_text().splitlines()), 601)
            page.select_option("#model", "study")
            self.assertEqual(page.locator("#models [data-enst]").count(), 2)
            self.assertIn("903 bp", page.locator("#models").text_content())
            with page.expect_download() as dl:
                page.click("#saveExon")
            self.assertIn("ENST00000264202.8\t47", dl.value.path().read_text())
            with page.expect_download() as dl:
                page.click("#saveIso")
            self.assertIn(
                "CAPZB", ET.parse(dl.value.path()).getroot().get("aria-label")
            )
            for gene_name, expected in [
                ("ERICH6B", "itself"),
                ("CAST", "No HPA"),
                ("RET", "differ"),
                ("RAD51D", "differ"),
            ]:
                page.fill("#iSearch", gene_name)
                page.press("#iSearch", "Enter")
                if gene_name == "ERICH6B":
                    page.select_option("#model", "study")
                if gene_name == "CAST":
                    self.assertTrue(page.is_disabled("#saveUsage"))
                self.assertIn(expected, page.locator("#iNote").inner_text())
            page.select_option("#examples", label="CAPZB")
            page.click("#iLinks [data-open=tx]")
            tx = page.frame_locator("#tx")
            tx.locator("#identity h2").filter(has_text="CAPZB").wait_for()
            tx.locator("#weights").click()
            tx.locator("input[type=range]").first.press("ArrowLeft")
            self.assertFalse(tx.locator("#modified").get_attribute("hidden"))
            tx.locator("#close").click()
            self.assertTrue(tx.locator("#modified").is_visible())
            tx.locator("#identity .mapbtn").last.click()
            page.locator("#iBoard").wait_for()
            page.set_viewport_size({"width": 390, "height": 844})
            for tab in ["iso", "genome", "genes", "tx"]:
                page.locator(f"[data-tab={tab}]").click()
                self.assertLessEqual(
                    page.locator("body").evaluate("el=>el.scrollWidth"), 390
                )
            page.set_viewport_size({"width": 1280, "height": 900})
            results = page.evaluate("""async () => {
              const result={study:0,hpa:0,pairs:0};
              for (const r of rows) {
                await atlas.open("iso",r.gene_id);
                const view=document.querySelector("#model");
                const table=document.querySelector("#models");
                if(table.innerHTML.match(/NaN|Infinity/))throw Error(r.symbol);
                if (r.hpa_matched){
                  if(view.value!=="hpa"||table.querySelector("g[data-enst]").dataset.enst!==r.transcript43)
                    throw Error(r.symbol+" HPA ID mismatch");
                  result.hpa++;
                }
                view.value="study";
                view.dispatchEvent(new Event("change"));
                const ids=[...table.querySelectorAll("g[data-enst]")].map(x=>x.dataset.enst);
                if(ids[0]!==r.transcript||table.innerHTML.match(/NaN|Infinity/))
                  throw Error(r.symbol+" v47 ID mismatch");
                result.study++;
                if(ids.length===2)result.pairs++;
              }
              return result;
            }""")
            self.assertEqual(results, {"study": 371, "hpa": 367, "pairs": 197})
            self.assertFalse(errors)
            browser.close()


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--browser")
    BROWSER = parser.parse_args().browser
    unittest.main(argv=[sys.argv[0]], verbosity=2)
