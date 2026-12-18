"""Run explicit matched random-set tests with complete null exports and no control reuse."""

from __future__ import annotations

import argparse
import json
import logging
from pathlib import Path
from typing import List, Sequence, Tuple

import numpy as np
import pandas as pd

LOGGER = logging.getLogger(__name__)


def quantile_bins(*, values: pd.Series, n_bins: int) -> np.ndarray:
    """Bin a covariate deterministically, preserving missingness as its own stratum.

    Args:
        values: Numeric covariate across the full eligible universe.
        n_bins: Positive maximum number of quantile bins.

    Returns:
        Integer bin labels with minus one for missing values.

    Raises:
        ValueError: If the requested bin count is invalid.
    """
    if n_bins < 1:
        raise ValueError("n_bins must be positive")
    numeric = pd.to_numeric(values, errors="coerce").replace([np.inf, -np.inf], np.nan)
    result = np.full(len(values), -1, dtype=int)
    known = numeric.notna().to_numpy()
    if numeric.nunique(dropna=True) <= 1 or n_bins == 1:
        result[known] = 0
    else:
        bins = pd.qcut(numeric[known], q=n_bins, duplicates="drop", labels=False)
        result[known] = bins.fillna(0).to_numpy(dtype=int)
    return result


def prepare_universe(*, frame: pd.DataFrame, target_genes: Sequence[str], n_length_bins: int,
                     n_gc_bins: int, match_on_gc: bool) -> pd.DataFrame:
    """Validate genomic units and create strata before randomisation.

    Args:
        frame: Frozen universe with gene_key, Chromosome, Start, End and gene_length_bp.
        target_genes: Gene symbols defining one final candidate set.
        n_length_bins: Quantile bins for log10 gene length.
        n_gc_bins: Quantile bins for gene-body GC where requested.
        match_on_gc: Whether GC is part of the matching condition.

    Returns:
        A copy restricted to standard chromosomes with exact membership and stratum fields.

    Raises:
        ValueError: For missing columns, invalid coordinates, ambiguous units or empty targets.
    """
    required = {"gene_key", "Chromosome", "Start", "End", "gene_length_bp"}
    if match_on_gc:
        required.add("gc_gene_body_pct")
    if not required.issubset(frame):
        raise ValueError("Missing columns: " + ", ".join(sorted(required.difference(frame))))
    out = frame.copy()
    chromosome = (out["Chromosome"].astype(str).str.strip().str.upper()
                  .str.replace(r"^CHR", "", regex=True))
    standard = chromosome.isin([str(index) for index in range(1, 23)] + ["X", "Y"])
    LOGGER.info("Excluded %s non-standard chromosome rows", int((~standard).sum()))
    out = out.loc[standard].reset_index(drop=True)
    out["Chromosome"] = chromosome[standard].to_numpy()
    for column in ["Start", "End", "gene_length_bp"]:
        out[column] = pd.to_numeric(out[column], errors="coerce")
    valid = (np.isfinite(out[["Start", "End", "gene_length_bp"]]).all(axis=1)
             & (out["Start"] >= 0) & (out["End"] > out["Start"])
             & (out["gene_length_bp"] > 0))
    if not valid.all():
        raise ValueError(
            "Invalid or missing coordinates/lengths in the standard-chromosome universe")
    unit_column = "gene_id" if "gene_id" in out else "gene_key"
    if out[unit_column].isna().any() or out[unit_column].astype(str).str.strip().eq("").any():
        raise ValueError("Empty genomic unit identifier in " + unit_column)
    if out[unit_column].duplicated().any():
        raise ValueError("Duplicate genomic units require an explicit policy: " + unit_column)
    target_set = {str(gene).strip().upper() for gene in target_genes if str(gene).strip()}
    out["is_target"] = out["gene_key"].astype(str).str.strip().str.upper().isin(target_set)
    if not out["is_target"].any():
        raise ValueError("No target genes map to the genomic universe")
    out["len_bin"] = quantile_bins(
        values=np.log10(out["gene_length_bp"]), n_bins=n_length_bins)
    out["gc_bin"] = (quantile_bins(values=out["gc_gene_body_pct"], n_bins=n_gc_bins)
                     if match_on_gc else np.zeros(len(out), dtype=int))
    out["match_key"] = (out["Chromosome"] + "|" + out["len_bin"].astype(str)
                        + "|" + out["gc_bin"].astype(str))
    return out


def compile_pools(*, universe: pd.DataFrame) -> List[Tuple[np.ndarray, int]]:
    """Compile disjoint eligible pools for a conditional label-randomisation null.

    Args:
        universe: Prepared table with match_key and Boolean is_target.

    Returns:
        Positional row indices and target count per non-empty target stratum.
        Targets remain eligible under the null, as in within-stratum label randomisation.

    Raises:
        ValueError: If membership is invalid or no targets are present.
    """
    if not {"match_key", "is_target"}.issubset(universe):
        raise ValueError("Prepared stratum and target fields are required")
    if universe["is_target"].isna().any() or universe["is_target"].dtype != bool:
        raise ValueError("is_target must be a non-missing Boolean field")
    result = []
    membership = universe["is_target"].to_numpy()
    for _, indices in universe.groupby("match_key", sort=True).indices.items():
        indices = np.asarray(indices, dtype=int)
        count = int(membership[indices].sum())
        if count:
            result.append((indices, count))
    if not result:
        raise ValueError("At least one target is required")
    return result


def draw_sample(*, pools: Sequence[Tuple[np.ndarray, int]],
                rng: np.random.Generator) -> np.ndarray:
    """Draw a fixed-size random set with exact stratum counts and no replacement.

    Args:
        pools: Disjoint arrays of eligible indices paired with required counts.
        rng: Seeded NumPy random generator.

    Returns:
        Distinct positional indices. No silent dropping or control reuse is allowed.

    Raises:
        ValueError: If any stratum is insufficient, invalid or overlaps another stratum.
    """
    draws = []
    for indices, count in pools:
        if count < 1 or count > len(indices) or len(np.unique(indices)) != len(indices):
            raise ValueError("Invalid pool or insufficient unique units in a stratum")
        draws.append(rng.choice(indices, size=count, replace=False))
    if not draws:
        raise ValueError("No sampling pools supplied")
    result = np.concatenate(draws)
    if len(np.unique(result)) != len(result):
        raise ValueError("Stratum pools overlap; refusing to reuse genomic units")
    return result


def nearest_distances(*, chromosome: np.ndarray, midpoint: np.ndarray) -> np.ndarray:
    """Calculate gene-midpoint nearest-neighbour distances within each chromosome.

    Args:
        chromosome: Chromosome label for each distinct genomic unit.
        midpoint: Finite midpoint coordinate for each unit.

    Returns:
        Finite distances from chromosomes with at least two units. Singleton chromosomes
        contribute no distance; distinct genes may legitimately have the same midpoint.

    Raises:
        ValueError: For incompatible or non-finite coordinates.
    """
    if len(chromosome) != len(midpoint) or not np.isfinite(midpoint).all():
        raise ValueError("Chromosome and finite coordinate arrays must align")
    result = []
    for label in np.unique(chromosome):
        positions = np.sort(midpoint[chromosome == label])
        if len(positions) < 2:
            continue
        gaps = np.diff(positions)
        result.append(np.minimum(np.r_[np.inf, gaps], np.r_[gaps, np.inf]))
    return np.concatenate(result) if result else np.array([], dtype=float)


def empirical_p(*, observed: float, null: np.ndarray, alternative: str) -> float:
    """Calculate conservative Monte Carlo tail probabilities with the plus-one correction.

    Args:
        observed: Observed target statistic, not a target-minus-random-control difference.
        null: Statistics of random sets drawn under the stated conditional null.
        alternative: less, greater or two-sided; two-sided doubles the smaller corrected tail.

    Returns:
        A probability in zero-to-one, or NaN if the observed/null statistic is unavailable.

    Raises:
        ValueError: If an unsupported alternative is requested.
    """
    if alternative not in {"less", "greater", "two-sided"}:
        raise ValueError("Unsupported alternative")
    values = np.asarray(null, dtype=float)
    values = values[np.isfinite(values)]
    if not np.isfinite(observed) or not len(values):
        return float("nan")
    lower = (1 + np.count_nonzero(values <= observed)) / (len(values) + 1)
    upper = (1 + np.count_nonzero(values >= observed)) / (len(values) + 1)
    return float(lower if alternative == "less" else upper if alternative == "greater"
                 else min(1.0, 2 * min(lower, upper)))


def adjust_bh(*, p_values: Sequence[float]) -> np.ndarray:
    """Adjust one explicitly defined family of finite P values by Benjamini-Hochberg.

    Args:
        p_values: Raw probabilities; missing entries are retained as NaN.

    Returns:
        Adjusted values in input order.

    Raises:
        ValueError: For finite probabilities outside zero-to-one.
    """
    values = np.asarray(p_values, dtype=float)
    valid = np.isfinite(values)
    if ((values[valid] < 0) | (values[valid] > 1)).any():
        raise ValueError("P values must lie between zero and one")
    result = np.full(len(values), np.nan)
    ordered = np.argsort(values[valid], kind="stable")
    count = len(ordered)
    if count:
        ranked = values[valid][ordered] * count / np.arange(1, count + 1)
        adjusted = np.minimum(1.0, np.minimum.accumulate(ranked[::-1])[::-1])
        finite_result = np.empty(count)
        finite_result[ordered] = adjusted
        result[valid] = finite_result
    return result


def run_random_sets(*, universe: pd.DataFrame, features: Sequence[str],
                    n_permutations: int, seed: int) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Compare observed statistics with matched-set statistics and retain all null replicates.

    Args:
        universe: Validated, prepared genomic universe.
        features: Explicit quantitative columns to analyse in addition to spacing.
        n_permutations: Positive number of randomisations.
        seed: Non-negative reproducible seed.

    Returns:
        Summary with per-run BH values and complete per-replicate null statistics.

    Raises:
        ValueError: If inputs or permutation settings are invalid.
    """
    if n_permutations < 1 or seed < 0 or len(set(features)) != len(features):
        raise ValueError("Invalid permutation settings or duplicated feature names")
    if not set(features).issubset(universe):
        raise ValueError("Requested feature columns are missing")
    pools = compile_pools(universe=universe)
    target = np.flatnonzero(universe["is_target"].to_numpy())
    chromosome = universe["Chromosome"].to_numpy()
    midpoint = ((universe["Start"] + universe["End"]) / 2.0).to_numpy(dtype=float)
    observed_nn = nearest_distances(chromosome=chromosome[target], midpoint=midpoint[target])
    if not len(observed_nn):
        raise ValueError("No target chromosome contains two genes for nearest-neighbour testing")
    matrix = universe[list(features)].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)
    matrix[~np.isfinite(matrix)] = np.nan
    if features and np.isnan(matrix).any():
        raise ValueError(
            "Feature tests require a finite eligible universe; construct and document "
            "a feature-specific finite universe before preparing strata")
    observed = [float(np.median(observed_nn)), float(np.mean(observed_nn))]
    if features:
        observed.extend(np.nanmedian(matrix[target], axis=0).tolist())
    statistics = ["median_nearest_neighbour_bp", "mean_nearest_neighbour_bp"] + list(features)
    null = np.full((n_permutations, len(statistics)), np.nan)
    rng = np.random.default_rng(seed)
    for iteration in range(n_permutations):
        sample = draw_sample(pools=pools, rng=rng)
        distances = nearest_distances(chromosome=chromosome[sample], midpoint=midpoint[sample])
        if not len(distances):
            raise ValueError("Matched null has no nearest-neighbour distances")
        null[iteration, :2] = [np.median(distances), np.mean(distances)]
        if features:
            for column in range(len(features)):
                known = matrix[sample, column]
                known = known[np.isfinite(known)]
                null[iteration, column + 2] = np.median(known) if len(known) else np.nan
        if (iteration + 1) % 1000 == 0:
            LOGGER.info("Completed %s/%s random sets", iteration + 1, n_permutations)
    rows = []
    for index, statistic in enumerate(statistics):
        alternative = "less" if index < 2 else "two-sided"
        null_values = null[:, index]
        rows.append({
            "statistic": statistic, "observed": observed[index],
            "null_median": float(np.nanmedian(null_values)),
            "observed_minus_null_median": observed[index] - float(np.nanmedian(null_values)),
            "alternative": alternative,
            "empirical_p": empirical_p(observed=observed[index], null=null_values,
                                       alternative=alternative),
            "n_targets": len(target), "n_target_finite_nn": len(observed_nn),
            "n_target_unique_symbols": int(universe.loc[
                universe["is_target"], "gene_key"].astype(str).str.upper().nunique()),
            "n_universe": len(universe), "n_permutations": n_permutations,
            "n_finite_null": int(np.isfinite(null_values).sum()), "seed": seed,
            "null_design": "within_stratum_labels_all_eligible_units_without_replacement",
        })
    summary = pd.DataFrame(rows)
    summary["bh_q_within_run"] = adjust_bh(p_values=summary["empirical_p"])
    complete_null = pd.DataFrame(null, columns=statistics)
    complete_null.insert(0, "replicate", np.arange(1, n_permutations + 1))
    return summary, complete_null


def main(*, argv=None) -> int:
    """Run one explicitly configured gene-set analysis from named CLI arguments.

    Args:
        argv: Optional list of command-line arguments.

    Returns:
        Zero after successful analysis and complete null export.
    """
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--features-tsv", type=Path, required=True)
    parser.add_argument("--gene-list-tsv", type=Path, required=True)
    parser.add_argument("--gene-column", default="gene_key")
    parser.add_argument("--feature", action="append", default=[])
    parser.add_argument("--n-permutations", type=int, default=10000)
    parser.add_argument("--seed", type=int, default=20261106)
    parser.add_argument("--n-length-bins", type=int, default=10)
    parser.add_argument("--n-gc-bins", type=int, default=10)
    parser.add_argument("--match-on-gc", action="store_true")
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    frame = pd.read_csv(args.features_tsv, sep="\t", low_memory=False)
    genes = pd.read_csv(args.gene_list_tsv, sep="\t")
    if args.gene_column not in genes:
        raise ValueError("Requested gene column not found")
    universe = prepare_universe(frame=frame, target_genes=genes[args.gene_column].dropna(),
                                n_length_bins=args.n_length_bins, n_gc_bins=args.n_gc_bins,
                                match_on_gc=args.match_on_gc)
    summary, null = run_random_sets(universe=universe, features=args.feature,
                                   n_permutations=args.n_permutations, seed=args.seed)
    args.output_dir.mkdir(parents=True, exist_ok=False)
    summary.to_csv(args.output_dir / "matched_summary.tsv", sep="\t", index=False)
    null.to_csv(args.output_dir / "matched_null_complete.tsv.gz", sep="\t", index=False)
    strata = universe.groupby("match_key")["is_target"].agg(["size", "sum"]).reset_index()
    strata.columns = ["stratum", "n_eligible", "n_targets"]
    strata.to_csv(args.output_dir / "matching_strata.tsv", sep="\t", index=False)
    metadata = {key: str(value) if isinstance(value, Path) else value
                for key, value in vars(args).items()}
    metadata["version"] = "1.0.0"
    metadata["bh_family"] = "all summary statistics in this single run"
    (args.output_dir / "run_settings.json").write_text(json.dumps(metadata, indent=2) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
