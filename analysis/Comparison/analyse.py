"""Compare public sperm gene and transcript screens, then check the fixed panel in HPA."""

from __future__ import annotations

import argparse
import logging
import math
import tempfile
from collections import Counter
from pathlib import Path

from external import external, preferred, read_atlas
from records import (
    EPS,
    LIMITS,
    ROOT,
    flag,
    key_by,
    manifest,
    number,
    require,
    stable,
    table,
    write,
)


def gene_summary(*, row: dict) -> dict:
    """Derive whole-gene statistics from the 68 unrounded GTEx tissue medians."""
    expr = {k: number(value=v) for k, v in row.items() if k != "Name"}
    require(valid=len(expr) == 68 and "Testis" in expr, message="Invalid GTEx tissue panel")
    target = expr.pop("Testis")
    other = max(expr.values())
    highest = max(target, other)
    tau = (68 - (sum(expr.values()) + target) / highest) / 67 if highest else None
    return dict(
        gtex_testis=target,
        gtex_other=other,
        gtex_other_name="|".join(k for k, v in expr.items() if v == other),
        tau=tau,
        gtex_top=target > other,
        gtex_ratio=(target + EPS) / (other + EPS),
    )


def compare_genes(*, inputs: Path) -> tuple:
    """Validate the public master and reconstruct the core and strict gene screens."""
    medians = {}
    for row in table(path=inputs / "medians.tsv.gz"):
        gene = stable(identifier=row["Name"])
        require(valid=gene not in medians, message=f"Repeated GTEx stable ID {gene}")
        medians[gene] = gene_summary(row=row)
    genes = key_by(rows=table(path=inputs / "genes.tsv.gz"), key="gene_id_base")
    results = {}
    for gene, row in genes.items():
        g = medians[gene]
        sperm = number(value=row["sperm_tpm_mean"])
        protein = flag(value=row["in_public_proteome"])
        strict = g["tau"] is not None and g["tau"] >= 0.99 and g["gtex_ratio"] >= 32
        ot = flag(value=row["any_tractability_flag"])
        core = sperm > LIMITS[0] and protein and g["gtex_top"]
        checks = [
            sperm > LIMITS[0] or protein,
            math.isclose(g["gtex_testis"], float(row["target_median_tpm"]), abs_tol=1e-10),
            math.isclose(g["gtex_other"], float(row["max_non_target_median_tpm"]), abs_tol=1e-10),
            g["tau"] is not None and math.isclose(g["tau"], float(row["tau"]), abs_tol=1e-8),
            (sperm > LIMITS[0]) == flag(value=row["in_sperm_rna"]),
            core == flag(value=row["in_core_candidates"]),
            (core and strict) == flag(value=row["in_strict_candidates"]),
            (core and ot) == flag(value=row["in_tractable_candidates"]),
        ]
        require(valid=all(checks), message=f"Public source mismatch for {gene} {checks}")
        results[gene] = dict(
            gene_id=gene,
            symbol=row["gene_key"],
            **g,
            sperm_tpm=sperm,
            pxd037531=protein,
            core=core,
            restricted=core and strict,
            tractable=core and ot,
            reference=flag(value=row["in_reproductive_reference"]),
        )
    return medians, results


def match(*, tx: dict, review: dict, genes: dict, medians: dict) -> dict:
    """Link one frozen representative, retaining missing evidence and both gene estimates."""
    gene = tx["gene_id"]
    annotation = review.get(gene, {})
    public = genes.get(gene, {})
    g = medians.get(gene, {})
    tid = tx["transcript_id_with_version"]
    rna = flag(value=tx["in_sperm_rna"])
    protein = flag(value=tx["in_public_proteome"])
    sperm = public.get("sperm_tpm")
    require(
        valid=(rna or protein) == bool(public)
        and public.get("pxd037531", False) == protein
        and (sperm is not None and sperm > LIMITS[0]) == rna
        and public.get("symbol", "") == tx["public_gene_key"],
        message=f"Assay mismatch {gene}",
    )
    require(
        valid=bool(annotation) == flag(value=tx["review_member"])
        and annotation.get("transcript_id_with_version", tid) == tid,
        message=f"Review mismatch {tid}",
    )
    target = number(value=tx["target_gene_median_tpm"])
    other = number(value=tx["max_non_target_gene_median_tpm"])
    use = number(value=tx["target_median_isoform_usage"], upper=1)
    otheruse = number(value=tx["max_non_target_isoform_usage"], upper=1)
    tpm = number(value=tx["target_median_tpm"])
    require(
        valid=preferred(
            tpm=tpm,
            usage=use,
            other=otheruse,
            rank=number(value=tx["target_usage_rank_within_gene"]),
        )
        and tx["gencode_transcript_type"] == "protein_coding"
        and (target + EPS) / (other + EPS) <= 2,
        message=f"Screen mismatch {tid}",
    )
    a = g.get("gtex_top")
    b = target > other
    label = (
        "unavailable"
        if a is None
        else (
            "both_testis"
            if a and b
            else "both_elsewhere"
            if not a and not b
            else "gene_only_testis"
            if a
            else "sum_only_testis"
        )
    )
    return dict(
        gene_id=gene,
        symbol=tx["gene_symbol"] or gene,
        transcript=tid,
        gtex_transcript_tpm=tpm,
        gtex_share=use,
        gtex_other_share=otheruse,
        gtex_testis=g.get("gtex_testis"),
        gtex_other=g.get("gtex_other"),
        gtex_other_name=g.get("gtex_other_name"),
        gtex_top=a,
        gtex_ratio=g.get("gtex_ratio"),
        gtex_le_twofold=g["gtex_ratio"] <= 2 if g else None,
        sum_testis=target,
        sum_other=other,
        sum_top=b,
        comparison=label,
        sperm_tpm=sperm,
        pxd037531=protein,
        rna=rna,
        dual=rna and protein,
        in_core=public.get("core", False),
        missed=rna and protein and a is False,
        concordant_missed=rna and protein and label == "both_elsewhere",
        reviewed=bool(annotation),
        cds_class=annotation.get("biological_review_class"),
        peptides=annotation.get("n_observed_peptides_mapping_candidate"),
        within_gene_peptides=annotation.get("n_gene_unique_observed_peptides"),
    )


def summaries(*, genes: list[dict], rows: list[dict]) -> tuple[list, list]:
    """Count matched comparisons at strict TPM cut-offs and HPA support by fixed subgroup."""
    sizes = []
    groups = {
        "all": rows,
        "either_assay": [r for r in rows if r["rna"] or r["pxd037531"]],
        "review": [r for r in rows if r["reviewed"]],
        "within_gene_peptide": [r for r in rows if int(r["within_gene_peptides"] or 0)],
    }
    for limit in LIMITS:
        cohort = [r for r in rows if r["pxd037531"] and r["sperm_tpm"] > limit]
        dual = [g for g in genes if g["pxd037531"] and g["sperm_tpm"] > limit]
        counts = Counter(r["comparison"] for r in cohort)
        require(valid=counts["unavailable"] == 0, message="Matched gene lacks GTEx statistics")
        outside = [r for r in cohort if r["missed"]]
        agreed = [r for r in cohort if r["concordant_missed"]]
        core = sum(g["core"] for g in dual)
        sizes.append(
            dict(
                sperm_tpm_gt=limit,
                dual_genes=len(dual),
                core=core,
                restricted=sum(g["restricted"] for g in dual),
                dual_panel=len(cohort),
                in_core=len(cohort) - len(outside),
                outside_core=len(outside),
                both_elsewhere=len(agreed),
                both_testis=counts["both_testis"],
                gene_only_testis=counts["gene_only_testis"],
                sum_only_testis=counts["sum_only_testis"],
                dual_after_le_twofold=sum(r["gtex_le_twofold"] for r in cohort),
                core_union_panel=core + len(outside),
            )
        )
        for name, subset in [("dual", cohort), ("outside", outside), ("both_elsewhere", agreed)]:
            groups[f"{name}_gt{limit:g}"] = subset
    validation = []
    for name, group in groups.items():
        for restriction in ("stable_ids", "identical_exons"):
            usable = [
                r
                for r in group
                if r["hpa_matched"] and (restriction == "stable_ids" or r["identical_exons"])
            ]
            validation.append(
                dict(
                    group=name,
                    model=restriction,
                    n_total=len(group),
                    n_assessed=len(usable),
                    n_unassessed=len(group) - len(usable),
                    testis_highest=sum(r["hpa_testis_has_max_share"] for r in usable),
                    twofold=sum(r["hpa_twofold"] for r in usable),
                    all_usage_rules=sum(r["hpa_pass"] for r in usable),
                    exclude_singletons=sum(r["hpa_pass_without_singletons"] for r in usable),
                )
            )
    return sizes, validation


def run(*, inputs: Path, output: Path) -> None:
    """Run the full comparison offline, publishing complete results into a fresh folder."""
    manifest(folder=inputs, verify=True)
    require(valid=not output.exists(), message=f"Choose a new output directory, {output} exists")
    logging.info("Rebuilding gene selections from GTEx and the two sperm assays")
    medians, genes = compare_genes(inputs=inputs)
    tx = key_by(rows=table(path=inputs / "transcripts.tsv"), key="gene_id")
    review = key_by(rows=table(path=inputs / "review.tsv"), key="gene_id")
    require(
        valid=review.keys() <= tx.keys()
        and (len(genes), len(tx), len(review)) == (8171, 371, 198),
        message="Unexpected release",
    )
    logging.info("Checking HPA samples, transcript parentage and annotation versions")
    atlas = read_atlas(inputs=inputs)
    rows = []
    profiles = []
    for key in sorted(tx):
        row = match(tx=tx[key], review=review, genes=genes, medians=medians)
        stats, profile = external(row=tx[key], atlas=atlas)
        rows.append(dict(**row, **stats))
        profiles.extend(
            dict(gene_id=key, symbol=row["symbol"], transcript=row["transcript"], **p)
            for p in profile
        )
    sizes, validation = summaries(genes=list(genes.values()), rows=rows)
    output.parent.mkdir(exist_ok=True, parents=True)
    with tempfile.TemporaryDirectory(dir=output.parent) as tmp:
        folder = Path(tmp) / "complete"
        folder.mkdir()
        for file, data in [
            ("gene_screen.tsv.gz", list(genes.values())),
            ("candidates.tsv", rows),
            ("sensitivity.tsv", sizes),
            ("external_check.tsv", validation),
            ("hpa_profiles.tsv.gz", profiles),
            (
                "discordant_dual.tsv",
                [r for r in rows if r["dual"] and r["sum_top"] != r["gtex_top"]],
            ),
            ("concordant_49.tsv", [r for r in rows if r["concordant_missed"]]),
            ("outside_core.tsv", [r for r in rows if r["missed"]]),
        ]:
            write(path=folder / file, rows=data)
        manifest(folder=folder)
        folder.rename(output)
    logging.info("Finished. %s", output / "external_check.tsv")


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", default=ROOT / "inputs", type=Path)
    parser.add_argument("--output", default=ROOT / "rerun", type=Path)
    options = parser.parse_args()
    run(inputs=options.inputs, output=options.output)
