"""Test GO over-representation locally using frozen public annotation libraries."""

from __future__ import annotations

import argparse
import gzip
import json
import logging
from pathlib import Path
import re

import pandas as pd
from scipy.stats import hypergeom

from matched_statistics import adjust_bh

LOGGER = logging.getLogger(__name__)


def parse_gmt(*, text: str) -> dict[str, tuple[str, set[str]]]:
    """Parse a public Enrichr GMT library with explicit GO accessions.

    Args:
        text: Complete uncompressed library text.

    Returns:
        GO accession to term name and distinct gene-symbol membership.

    Raises:
        ValueError: If records are malformed, accessions repeat or the library is empty.
    """
    result = {}
    for line in text.splitlines():
        fields = line.rstrip("\n").split("\t")
        match = re.search(pattern=r"\((GO:\d{7})\)$", string=fields[0])
        if len(fields) < 3 or match is None:
            raise ValueError("Malformed GO GMT record: " + line[:100])
        accession = match.group(1)
        if accession in result:
            raise ValueError("Repeated GO accession: " + accession)
        genes = {value.strip().upper() for value in fields[2:] if value.strip()}
        if not genes:
            raise ValueError("GO term has no gene members")
        result[accession] = (fields[0][:match.start()].strip(), genes)
    if not result:
        raise ValueError("GO library is empty")
    return result


def enrich_go(*, libraries: dict[str, dict], queries: dict[str, list[str]],
              background: set[str]) -> pd.DataFrame:
    """Calculate one-sided hypergeometric tests against observable annotated genes.

    Args:
        libraries: Namespace to accession/name/membership mappings.
        queries: Canonical candidate lists.
        background: Public molecular universe, independent of reference annotations.

    Returns:
        Every test, including non-significant and zero-overlap terms, with BH correction
        across all three GO namespaces within each query. Namespace-specific denominators
        exclude genes lacking any annotation in that namespace.

    Raises:
        ValueError: For an empty background or a query outside its observed universe.
    """
    if not background:
        raise ValueError("An observed background is required")
    rows = []
    for set_id, symbols in queries.items():
        if not set(symbols).issubset(background):
            raise ValueError("GO query lies outside the observed molecular background")
        for namespace, library in libraries.items():
            annotated = set().union(*(item[1] for item in library.values())) & background
            query = set(symbols) & annotated
            if not query or not annotated:
                raise ValueError("Query/background has no annotated genes in " + namespace)
            for accession, (name, members) in library.items():
                eligible_members = members & annotated
                if not eligible_members:
                    continue
                intersection = query & eligible_members
                k = len(intersection)
                p_value = hypergeom.sf(k=k - 1, M=len(annotated), n=len(eligible_members),
                                       N=len(query))
                rows.append({"set_id": set_id, "namespace": namespace, "go_id": accession,
                             "term_name": name, "n_query_input": len(symbols),
                             "n_query_annotated": len(query), "n_background_observed": len(background),
                             "n_background_annotated": len(annotated),
                             "n_term_background": len(eligible_members), "overlap": k,
                             "overlap_genes": ";".join(sorted(intersection)),
                             "fold_enrichment": (k / len(query)) /
                             (len(eligible_members) / len(annotated)), "p_value": p_value})
    result = pd.DataFrame.from_records(data=rows)
    result["bh_q_all_go_within_query"] = result.groupby(by="set_id")["p_value"].transform(
        func=lambda p: adjust_bh(p_values=p))
    return result


def main(*, argv=None) -> int:
    """Run offline enrichment from named input/result directories.

    Args:
        argv: Optional named command-line options.

    Returns:
        Zero after complete test and denominator exports.
    """
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, required=True)
    parser.add_argument("--results-dir", type=Path, required=True)
    args = parser.parse_args(args=argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    sets = json.loads((args.results_dir / "gene_sets.json").read_text())
    master = pd.read_csv(filepath_or_buffer=args.results_dir / "public_genes_master.tsv.gz",
                         sep="\t", low_memory=False)
    libraries = {}
    for namespace, label in [("BP", "Biological_Process"), ("MF", "Molecular_Function"),
                              ("CC", "Cellular_Component")]:
        path = args.input_dir / "go" / ("GO_" + label + "_2025.gmt.gz")
        text = gzip.decompress(data=path.read_bytes()).decode()
        libraries[namespace] = parse_gmt(text=text)
    queries = {key: sets[key] for key in ["strict_candidates", "tractable_candidates",
                                         "additional_candidates"]}
    results = enrich_go(libraries=libraries, queries=queries, background=set(master.gene_key))
    out = args.results_dir / "go_local"
    out.mkdir(parents=True, exist_ok=True)
    results.to_csv(path_or_buf=out / "all_tests.tsv.gz", sep="\t", index=False)
    results.loc[results.bh_q_all_go_within_query.lt(.05)].sort_values(
        by=["set_id", "bh_q_all_go_within_query", "go_id"]).to_csv(
            path_or_buf=out / "significant_terms.tsv", sep="\t", index=False)
    LOGGER.info("Completed %s GO tests across %s queries", len(results), len(queries))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
