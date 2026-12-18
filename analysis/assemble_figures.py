"""Rebuild the eighteen paper figures as individually numbered PDFs and six TIFFs."""

import argparse
import logging
import shutil
import subprocess
import sys
from pathlib import Path

import pymupdf as fitz
from PIL import Image

HERE = Path(__file__).resolve().parent
ORDER = {
    "1": "G3",
    "2": "G5",
    "3": "C3",
    "4": "C4",
    "5": "T6",
    "6": "E6",
    "S1": "G1",
    "S2": "G2",
    "S3": "G4",
    "S4": "G7",
    "S5": "G6",
    "S6": "T1",
    "S7": "T2",
    "S8": "T3",
    "S9": "T7",
    "S10": "T8",
    "S11": "T4",
    "S12": "T5",
}


def regenerate(*, base: Path) -> None:
    """Run the three original PDF renderers with the packaged data.

    Args:
        base: Directory containing Gene, Transcript and Comparison.
    """
    jobs = {
        "Gene": [
            "make_figures.py",
            "--input-dir",
            "inputs",
            "--results-dir",
            "results",
            "--output-dir",
            "figures",
        ],
        "Transcript": [
            "figures/code/make_figures.py",
            "--inputs",
            "inputs",
            "--data-directory",
            "supplementary/figure_data",
            "--output",
            "figures",
        ],
        "Comparison": ["figures.py", "--results", "results", "--output", "plots"],
    }
    for folder, args in jobs.items():
        logging.info("Drawing %s", folder)
        subprocess.run(args=[sys.executable, *args], cwd=base / folder, check=True)


def locate(*, base: Path, key: str) -> Path:
    """Find one expected source and reject absent or ambiguous transcript PDFs."""
    if key not in ORDER.values():
        raise ValueError(f"Unknown panel {key}")
    if key == "E6":
        return base / "Explorer/Figure_6.pdf"
    n = int(key[1:])
    if key.startswith("T"):
        matches = list((base / "Transcript/figures/plots").glob(f"figure_{n:02}_*.pdf"))
        if len(matches) != 1:
            raise ValueError(f"Expected one PDF for {key}, found {len(matches)}")
        return matches[0]
    return (
        base / ("Gene/figures" if key.startswith("G") else "Comparison/plots") / f"Figure_{n}.pdf"
    )


def convert(*, pdf: Path, tiff: Path, width: int = 4200) -> None:
    """Create RGB LZW artwork using the PDF aspect ratio and 600 dpi by default."""
    if width < 100:
        raise ValueError("Invalid image width")
    with fitz.open(pdf) as doc:
        if len(doc) != 1:
            raise ValueError(f"Unexpected page count: {pdf}")
        scale = width / doc[0].rect.width
        pix = doc[0].get_pixmap(matrix=fitz.Matrix(scale, scale), alpha=False)
        image = Image.frombytes("RGB", (pix.width, pix.height), pix.samples)
        image.save(fp=tiff, compression="tiff_lzw", dpi=(600, 600))


def collect(*, base: Path, output: Path, tiffs: bool) -> None:
    """Copy research charts under the numbering of the combined paper."""
    pdfs = output / "PDF"
    pdfs.mkdir(parents=True, exist_ok=True)
    if tiffs:
        (output / "TIFF").mkdir(exist_ok=True)
    for number, key in ORDER.items():
        source = locate(base=base, key=key)
        target = pdfs / f"Figure_{number}.pdf"
        if source.read_bytes()[:4] != b"%PDF":
            raise ValueError(f"Invalid PDF: {source}")
        shutil.copy2(src=source, dst=target)
        if tiffs and not number.startswith("S"):
            convert(pdf=target, tiff=output / "TIFF" / f"Figure_{number}.tif")
        logging.info("%s -> %s", key, target.name)


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--rebuild", action="store_true", help="Run the three plot scripts first")
    parser.add_argument("--tiff", action="store_true", help="Also produce the six print TIFFs")
    parser.add_argument("--app", type=Path, help="Recapture Figure 6 from this offline HTML")
    parser.add_argument("--browser", help="Optional Chromium executable for --app")
    options = parser.parse_args()
    if options.rebuild:
        regenerate(base=HERE)
        from Explorer.capture_figure import assemble

        assemble(directory=HERE / "Explorer", output=HERE / "Explorer/Figure_6.pdf")
    if options.app:
        from Explorer.capture_figure import assemble, capture

        capture(app=options.app.resolve(), output=HERE / "Explorer", browser=options.browser)
        assemble(directory=HERE / "Explorer", output=HERE / "Explorer/Figure_6.pdf")
    collect(base=HERE, output=options.output, tiffs=options.tiff)
