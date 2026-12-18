"""Rebuild original-style overlap, tissue-expression and STRING summaries from public data."""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import logging
from pathlib import Path
import shutil
import urllib.request

import numpy as np
import openpyxl
import pandas as pd

LOGGER = logging.getLogger(__name__)
ILLUSTRATIVE_GENES = ("CATSPERZ", "RNF133", "CFAP97D1", "TEX101", "LYPD4", "PRSS37", "ANTXRL")
STRING_VERSION = "12.0"
STRING_BASE = "https://stringdb-downloads.org/download"


def download_public_file(*, url: str, destination: Path, minimum_bytes: int) -> dict:
    """Download a complete public reference file atomically and validate gzip integrity.

    Args:
        url: Public HTTPS reference URL; no project genes are sent to the server.
        destination: Local path for the downloaded gzip file.
        minimum_bytes: Minimum plausible compressed file size.

    Returns:
        URL, compressed size and SHA-256 provenance.

    Raises:
        ValueError: If the URL, expected size or gzip content is invalid.
        OSError: If the transfer or complete decompression fails.
    """
    if not url.startswith("https://") or minimum_bytes <= 0:
        raise ValueError("A public HTTPS URL and positive minimum size are required")
    destination.parent.mkdir(parents=True, exist_ok=True)
    if not destination.is_file():
        temporary = destination.with_suffix(suffix=destination.suffix+".partial")
        LOGGER.info("Downloading public reference: %s", url)
        try:
            with urllib.request.urlopen(url=url, timeout=45) as response, \
                    temporary.open(mode="wb") as out:
                shutil.copyfileobj(fsrc=response, fdst=out, length=1024*1024)
            if temporary.stat().st_size < minimum_bytes:
                raise ValueError("Public reference download is unexpectedly small")
            with gzip.open(filename=temporary, mode="rb") as stream:
                while stream.read(size=1024*1024):
                    pass
            temporary.replace(target=destination)
        finally:
            if temporary.exists():
                temporary.unlink()
    return {"url": url, "file_name": destination.name, "bytes": destination.stat().st_size,
            "sha256": hashlib.sha256(destination.read_bytes()).hexdigest()}


def extract_tissue_medians(*, source_workbook: Path, master: pd.DataFrame,
                           output_file: Path) -> pd.DataFrame:
    """Extract only public GTEx tissue rows for the seven prespecified examples.

    Args:
        source_workbook: Supplied workbook with a GTEx_Tissue_Medians worksheet.
        master: Corrected public-only molecular table with version-free Ensembl IDs.
        output_file: Destination TSV containing seven genes and all 68 tissue medians.

    Returns:
        Validated public expression rows indexed by gene_key.

    Raises:
        ValueError: For missing, repeated or invalid gene-expression records.
    """
    selected = master.loc[master.gene_key.isin(values=ILLUSTRATIVE_GENES)]
    if len(selected) != len(ILLUSTRATIVE_GENES) or selected.ensembl_gene_id.duplicated().any():
        raise ValueError("All seven illustrative genes require unique public gene identifiers")
    identifiers = dict(zip(selected.ensembl_gene_id, selected.gene_key))
    book = openpyxl.load_workbook(filename=source_workbook, read_only=True, data_only=True)
    rows = book["GTEx_Tissue_Medians"].iter_rows(values_only=True)
    columns = next(rows)
    records = []
    try:
        for row in rows:
            gene_id = str(row[0]).split(".")[0]
            if gene_id in identifiers:
                records.append([identifiers[gene_id], gene_id, *row[1:]])
    finally:
        book.close()
    result = pd.DataFrame(data=records, columns=["gene_key", "ensembl_gene_id", *columns[1:]])
    if len(result) != 7 or result.gene_key.duplicated().any() or len(columns)-1 != 68:
        raise ValueError("Seven unique records with 68 tissue medians are required")
    values = result.iloc[:, 2:].to_numpy(dtype=float)
    if not np.isfinite(values).all() or (values < 0).any():
        raise ValueError("Tissue medians must be finite and non-negative")
    result = result.set_index(keys="gene_key").loc[list(ILLUSTRATIVE_GENES)].reset_index()
    output_file.parent.mkdir(parents=True, exist_ok=True)
    result.to_csv(path_or_buf=output_file, sep="\t", index=False)
    return result


def exact_membership_patterns(*, sets: dict, universe: list[str],
                              keys: tuple[str, ...]) -> pd.DataFrame:
    """Count every exact membership pattern within the public molecular background.

    Args:
        sets: Canonical symbol lists.
        universe: Unique publicly observed molecular genes.
        keys: Displayed sets in their requested matrix order.

    Returns:
        Complete exact-pattern table, sorted by count and then binary pattern.

    Raises:
        ValueError: If keys or symbols are repeated or the background is empty.
    """
    if not universe or len(universe) != len(set(universe)) or len(keys) != len(set(keys)):
        raise ValueError("Unique set keys and a non-empty unique public background are required")
    membership = {key: set(sets[key]) for key in keys}
    rows = [tuple(int(gene in membership[key]) for key in keys) for gene in universe]
    frame = pd.DataFrame(data=rows, columns=keys)
    counts = frame.value_counts(sort=False).rename(index="genes").reset_index()
    counts["pattern"] = counts.loc[:, list(keys)].astype(str).agg(func="".join, axis=1)
    return counts.sort_values(
        by=["genes", "pattern"], ascending=[False, True]).reset_index(drop=True)


def build_string_network(*, protein_info: pd.DataFrame, associations: pd.DataFrame,
                         genes: list[str], score_threshold: int = 700
                         ) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    """Map exact STRING preferred symbols and analyse their induced association network.

    Args:
        protein_info: Public STRING IDs and preferred names.
        associations: Public protein1, protein2 and combined_score columns.
        genes: Canonical strict candidates; no added neighbours.
        score_threshold: Combined-score cutoff on the 0 to 1000 file scale.

    Returns:
        Complete input mapping, unique retained edges and descriptive graph summary.

    Raises:
        ValueError: If inputs, scores or candidate identifiers are invalid.
    """
    if (not 0 <= score_threshold <= 1000 or len(genes) != len(set(genes))
            or not {"#string_protein_id", "preferred_name"}.issubset(protein_info.columns)
            or not {"protein1", "protein2", "combined_score"}.issubset(associations.columns)):
        raise ValueError("Unique candidates and complete STRING mapping fields are required")
    info = protein_info.copy()
    info["gene_key"] = info.preferred_name.astype(str).str.upper()
    records = []
    for gene in sorted(genes):
        matches = info.loc[info.gene_key.eq(other=gene), "#string_protein_id"].unique()
        status = "mapped" if len(matches) == 1 else "unmapped" if len(matches) == 0 else "ambiguous"
        records.append({"gene_key": gene, "string_id": matches[0] if status == "mapped" else "",
                        "mapping_status": status})
    mapping = pd.DataFrame(data=records)
    available = mapping.loc[mapping.mapping_status.eq(other="mapped")]
    lookup = dict(zip(available.string_id, available.gene_key))
    edges = associations.loc[associations.protein1.isin(values=lookup)
                              & associations.protein2.isin(values=lookup)
                              & associations.combined_score.ge(other=score_threshold)].copy()
    if not edges.empty and (not np.isfinite(edges.combined_score).all()
                            or edges.combined_score.gt(other=1000).any()):
        raise ValueError("STRING scores must lie between zero and 1000")
    edges["gene_a"] = edges.protein1.map(arg=lookup)
    edges["gene_b"] = edges.protein2.map(arg=lookup)
    pairs = [sorted([a, b]) for a, b in zip(edges.gene_a, edges.gene_b)]
    if pairs:
        edges[["gene_a", "gene_b"]] = pairs
    edges = edges.loc[edges.gene_a.ne(other=edges.gene_b), ["gene_a", "gene_b", "combined_score"]]
    edges = edges.groupby(by=["gene_a", "gene_b"], as_index=False).combined_score.max()
    graph = {gene: set() for gene in available.gene_key}
    for a, b in zip(edges.gene_a, edges.gene_b):
        graph[a].add(b)
        graph[b].add(a)
    components = []
    remaining = set(graph)
    while remaining:
        pending, component = [min(remaining)], set()
        while pending:
            gene = pending.pop()
            if gene not in component:
                component.add(gene)
                pending.extend(sorted(graph[gene]-component))
        remaining -= component
        components.append(sorted(component))
    components.sort(key=lambda component: (-len(component), component))
    connected = sum(len(graph[gene]) > 0 for gene in graph)
    mapping["degree"] = [len(graph[gene]) if gene in graph else None for gene in mapping.gene_key]
    mapping["in_largest_component"] = mapping.gene_key.isin(
        values=components[0] if components else [])
    summary = {"version": STRING_VERSION, "combined_score_threshold": score_threshold,
               "input_genes": len(genes), "mapped_genes": len(available),
               "unmapped_genes": int(mapping.mapping_status.eq(other="unmapped").sum()),
               "ambiguous_genes": int(mapping.mapping_status.eq(other="ambiguous").sum()),
               "genes_with_edges": connected, "isolated_mapped_genes": len(available)-connected,
               "unique_edges": len(edges),
               "connected_components_including_isolates": len(components),
               "largest_component_genes": components[0] if components else [],
               "inference": "Descriptive functional associations; no network enrichment P value"}
    return mapping, edges, summary


def extended_workbook_payload(*, input_dir: Path, results_dir: Path, figure_dir: Path) -> dict:
    """Assemble the complete additional public figure tables for Supplementary File 5.

    Args:
        input_dir: Frozen public expression and STRING inputs.
        results_dir: Corrected results including complete STRING mapping outcomes.
        figure_dir: Exact plotted intersections and protein-class counts.

    Returns:
        Typed workbook payload retaining every source row used for the restored panels.
    """
    from prepare_workbooks import sheet_payload

    summary = json.loads((results_dir / "string/summary.json").read_text())
    summary_rows = [{"quantity": key, "value": value} for key, value in summary.items()
                    if key != "largest_component_genes"]
    summary_rows.extend([
        {"quantity": "Public protein source", "value": "PXD037531 only"},
        {"quantity": "GTEx expression",
         "value": "Seven selected genes, all 68 tissue medians; TPM"},
        {"quantity": "Network scope", "value": "Strict candidates only, no added neighbours"},
        {"quantity": "Interpretation",
         "value": "Descriptive associations; no network-enrichment test"},
    ])
    sources = pd.DataFrame(data=json.loads((input_dir / "string/sources.json").read_text()))
    tables = [("Summary", pd.DataFrame(data=summary_rows))]
    for name, path in [
        ("Tissue_medians", input_dir / "illustrative_tissue_medians.tsv"),
        ("Protein_classes", figure_dir / "Figure_7_class_counts.tsv"),
        ("Exact_intersections", figure_dir / "Figure_2_exact_patterns.tsv"),
        ("STRING_mapping", results_dir / "string/input_mapping.tsv"),
        ("STRING_edges", results_dir / "string/functional_associations_score700.tsv"),
        ("STRING_all_scores", input_dir / "string/strict_candidate_associations_all_scores.tsv.gz"),
    ]:
        tables.append((name, pd.read_csv(filepath_or_buffer=path, sep="\t")))
    tables.append(("Sources", sources))
    return {"filename": "Supplementary_File_5_Public_Expression_and_Network.xlsx",
            "sheets": [sheet_payload(name=name, frame=frame) for name, frame in tables]}


def main(*, argv=None) -> int:
    """Download public STRING references and prepare complete restored figure inputs.

    Args:
        argv: Optional named command-line arguments.

    Returns:
        Zero after complete mapping, network and expression inputs are written.
    """
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, required=True)
    parser.add_argument("--results-dir", type=Path, required=True)
    parser.add_argument("--download-dir", type=Path, required=True)
    parser.add_argument("--source-workbook", type=Path)
    args = parser.parse_args(args=argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    sources = []
    for kind, minimum in [("info", 1_000_000), ("links", 50_000_000)]:
        name = f"9606.protein.{kind}.v{STRING_VERSION}.txt.gz"
        sources.append(download_public_file(
            url=f"{STRING_BASE}/protein.{kind}.v{STRING_VERSION}/{name}",
            destination=args.download_dir / name, minimum_bytes=minimum))
    sets = json.loads((args.results_dir / "gene_sets.json").read_text())
    master = pd.read_csv(filepath_or_buffer=args.results_dir / "public_genes_master.tsv.gz",
                         sep="\t", low_memory=False)
    if args.source_workbook is not None:
        extract_tissue_medians(source_workbook=args.source_workbook, master=master,
                               output_file=args.input_dir / "illustrative_tissue_medians.tsv")
    info = pd.read_csv(filepath_or_buffer=args.download_dir / sources[0]["file_name"], sep="\t")
    selected_info = info.loc[info.preferred_name.astype(str).str.upper().isin(
        values=sets["strict_candidates"])]
    ids = set(selected_info["#string_protein_id"])
    chunks = []
    for number, chunk in enumerate(pd.read_csv(
            filepath_or_buffer=args.download_dir / sources[1]["file_name"],
            sep=" ", chunksize=1_000_000)):
        chunks.append(chunk.loc[chunk.protein1.isin(values=ids) & chunk.protein2.isin(values=ids)])
        if number % 5 == 0:
            LOGGER.info("Read %s million public human STRING association rows", number+1)
    associations = pd.concat(objs=chunks, ignore_index=True)
    frozen = args.input_dir / "string"
    frozen.mkdir(parents=True, exist_ok=True)
    selected_info.to_csv(path_or_buf=frozen / "strict_candidate_protein_info.tsv.gz",
                          sep="\t", index=False)
    associations.to_csv(path_or_buf=frozen / "strict_candidate_associations_all_scores.tsv.gz",
                         sep="\t", index=False)
    (frozen / "sources.json").write_text(data=json.dumps(sources, indent=2)+"\n")
    mapping, edges, summary = build_string_network(
        protein_info=selected_info, associations=associations, genes=sets["strict_candidates"])
    output = args.results_dir / "string"
    output.mkdir(parents=True, exist_ok=True)
    mapping.to_csv(path_or_buf=output / "input_mapping.tsv", sep="\t", index=False)
    edges.to_csv(path_or_buf=output / "functional_associations_score700.tsv", sep="\t", index=False)
    (output / "summary.json").write_text(data=json.dumps(summary, indent=2)+"\n")
    LOGGER.info("STRING summary: %s", summary)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
