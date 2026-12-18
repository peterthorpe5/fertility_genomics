"""Re-extract transparent, compact comparison inputs from pinned source files."""

from __future__ import annotations

import argparse
import csv
import gzip
import io
import logging
import re
import shutil
import tempfile
import urllib.request
import zipfile
from collections import defaultdict
from pathlib import Path

from records import (
    ROOT,
    checksum,
    key_by,
    manifest,
    number,
    require,
    stable,
    table,
    write,
)

URL = "https://www.proteinatlas.org/download/tsv/"
EBI = "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/"
MASTER = "public_genes_master.tsv.gz"
S1 = "Table_S1_strict_candidates.tsv"
S3 = "Table_S3_review_with_structure_and_peptides.tsv"
GT = "gtex_v11_tissue_medians.tsv.zip"
HASHES = {
    MASTER: "9d345ce1c16d5135d6a1f0068d0de80fd455cdeb60f599d33e96f2a4999b8ff9",
    S1: "d1a723ee7a965fe2e52eed3a703941308bb6f55691ae5273edea964a6805c7c1",
    S3: "eb5106ab94502f3b49646c96525c677fabd6da7dd7d705289f0c3e3fbb3eb0e5",
    GT: "16b85de1a9c12497d9d5c0aac5eca646f435d2d0c78a941ef855b693c0025de5",
    "hpa.zip": "ad97531c8bcae937e36f8a3bbe5adbd971a670b7326c6732c424ce1cc4a7fed0",
    "hpa_samples.zip": "7be5eaa7789fcf186c870115816530e21cf0e6c6ae3bbfb3e2e41acd9bd7a834",
    "gencode.v43.gtf.gz": "ca1fe6ce076135126f194380bd625d14e1edc2015baf0cb52aec2d50bedb964c",
    "gencode.v47.gtf.gz": "f02ee3e1c8e7fd9be264be6d0b974feb225a1e9d6c81915ee271804b060bd8c0",
}
URLS = {
    "hpa.zip": URL + "transcript_rna_tissue.tsv.zip",
    "hpa_samples.zip": URL + "rna_tissue_hpa_samples.tsv.zip",
    **{
        f"gencode.v{v}.gtf.gz": EBI
        + f"release_{v}/gencode.v{v}.primary_assembly.annotation.gtf.gz"
        for v in (43, 47)
    },
}


def check_sources(*, source: Path, fetch: bool) -> None:
    """Verify each original file, optionally downloading missing external assets."""
    for name, digest in HASHES.items():
        file = source / name
        if not file.is_file() and fetch and name in URLS:
            logging.info("Retrieving %s", URLS[name])
            with tempfile.TemporaryDirectory(dir=source) as temp:
                path = Path(temp) / name
                with (
                    urllib.request.urlopen(URLS[name], timeout=180) as data,
                    path.open("wb") as out,
                ):
                    shutil.copyfileobj(data, out)
                require(
                    valid=checksum(path=path) == digest, message=f"Release mismatch for {name}"
                )
                path.replace(file)
        require(
            valid=file.is_file() and checksum(path=file) == digest,
            message=f"Missing or changed source {file}. See SOURCES.md for pinned releases.",
        )


def subset(*, source: Path, genes: set[str], hpa: bool) -> list[dict]:
    """Stream the GTEx medians or all HPA transcript TPM rows of selected genes."""
    output = []
    with zipfile.ZipFile(source) as archive:
        require(valid=len(archive.namelist()) == 1, message=f"Ambiguous archive {source}")
        with archive.open(archive.namelist()[0]) as handle:
            header = handle.readline().decode("utf-8-sig").rstrip().split("\t")
            indexes = [
                i
                for i, title in enumerate(header)
                if not hpa or i < 2 or title.startswith("TPM.")
            ]
            require(
                valid=header[:2] == ["ensgid", "enstid"] if hpa else header[0] == "Name",
                message="Unexpected assay header",
            )
            for line in handle:
                name = line.partition(b"\t")[0].split(b".")[0].decode()
                if name in genes:
                    cols = line.decode().rstrip("\r\n").split("\t")
                    require(valid=len(cols) == len(header), message=f"Bad row for {name}")
                    output.append({header[k]: cols[k] for k in indexes})
    return output


def models(*, path: Path, wanted: set[str]) -> dict:
    """Extract exon coordinates for a GENCODE release, keeping true transcript versions."""
    blocks = defaultdict(list)
    version = {}
    with gzip.open(path, "rb") as handle:
        for raw in handle:
            if b"\texon\t" not in raw or b"_PAR_Y" in raw:
                continue
            match = re.search(rb'transcript_id "(ENST[0-9]+)\.([0-9]+)"', raw)
            if not match or match[1].decode() not in wanted:
                continue
            tx = match[1].decode()
            cols = raw.decode().split("\t")
            gene = re.search(r'gene_id "(ENSG[0-9]+)\.', cols[8])
            require(valid=gene is not None, message=f"Unknown parent for {tx}")
            identity = (gene[1], tx + "." + match[2].decode(), cols[0], cols[6])
            require(valid=version.setdefault(tx, identity) == identity, message=f"Collision {tx}")
            blocks[tx].append((int(cols[3]), int(cols[4])))
    return {
        tx: dict(
            gene_id=version[tx][0],
            transcript=version[tx][1],
            chromosome=version[tx][2],
            strand=version[tx][3],
            exons="|".join(f"{a}-{b}" for a, b in sorted(coords)),
        )
        for tx, coords in blocks.items()
    }


def prepare(*, source: Path, out: Path, fetch: bool) -> None:
    """Make compact, column-restricted public inputs with explicit sources and checksums."""
    check_sources(source=source, fetch=fetch)
    genes = table(path=source / MASTER)
    tx = table(path=source / S1)
    review = table(path=source / S3)
    out.mkdir(parents=True, exist_ok=False)
    for name, rows, columns in [
        (
            "genes.tsv.gz",
            genes,
            "gene_id_base gene_key sperm_tpm_mean in_public_proteome in_sperm_rna "
            "target_median_tpm max_non_target_median_tpm tau in_core_candidates "
            "in_strict_candidates any_tractability_flag in_tractable_candidates "
            "in_reproductive_reference",
        ),
        (
            "transcripts.tsv",
            tx,
            "gene_id gene_symbol transcript_id_with_version target_median_tpm "
            "target_median_isoform_usage max_non_target_isoform_usage target_usage_rank_within_gene "
            "target_gene_median_tpm max_non_target_gene_median_tpm in_sperm_rna in_public_proteome "
            "gencode_transcript_type review_member public_gene_key",
        ),
        (
            "review.tsv",
            review,
            "gene_id transcript_id_with_version biological_review_class "
            "n_observed_peptides_mapping_candidate n_gene_unique_observed_peptides",
        ),
    ]:
        write(path=out / name, rows=[{k: row[k] for k in columns.split()} for row in rows])
    ids = set(key_by(rows=tx, key="gene_id"))
    all_ids = set(key_by(rows=genes, key="gene_id_base")) | ids
    write(path=out / "medians.tsv.gz", rows=subset(source=source / GT, genes=all_ids, hpa=False))
    logging.info("Extracting the HPA expression panel")
    hpa = subset(source=source / "hpa.zip", genes=ids, hpa=True)
    for row in hpa:
        for name in list(row)[2:]:
            number(value=row[name])
    write(path=out / "hpa_tpm.tsv.gz", rows=hpa)
    with zipfile.ZipFile(source / "hpa_samples.zip") as z:
        content = io.StringIO(z.read(z.namelist()[0]).decode("utf-8-sig"))
        sample_rows = [
            {"tissue": r["Tissue"], "sample": r["HPA sample id"]}
            for r in csv.DictReader(content, delimiter="\t")
        ]
        write(path=out / "samples.tsv", rows=sample_rows)
    wanted = {stable(identifier=r["transcript_id_with_version"]) for r in tx}
    for release in (43, 47):
        logging.info("Extracting GENCODE %d exon coordinates", release)
        model = models(path=source / f"gencode.v{release}.gtf.gz", wanted=wanted)
        write(path=out / f"models{release}.tsv", rows=list(model.values()))
    write(
        path=out / "sources.tsv",
        rows=[
            dict(file=f, sha256=v, origin=URLS.get(f, "Public study inputs, see SOURCES.md"))
            for f, v in HASHES.items()
        ],
    )
    if (ROOT / "inputs/chromosomes.tsv").is_file():
        shutil.copyfile(ROOT / "inputs/chromosomes.tsv", out / "chromosomes.tsv")
    manifest(folder=out)


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument(
        "--fetch", action="store_true", help="Retrieve pinned HPA and GENCODE files"
    )
    options = parser.parse_args()
    prepare(source=options.source, out=options.output, fetch=options.fetch)
