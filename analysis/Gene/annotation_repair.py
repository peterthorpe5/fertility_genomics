"""Repair annotation flags from frozen source fields without querying external services."""

from __future__ import annotations

import argparse
import logging
from pathlib import Path
from typing import Dict, Tuple

import pandas as pd

VERSION = "1.0.0"
LOGGER = logging.getLogger(__name__)
MISSING = {"", "nan", "na", "n/a", "none", "null", "<na>", "not annotated"}
FLAG_FIELDS = (
    "has_signal_peptide", "has_transmembrane", "is_extracellular", "is_plasma_membrane",
    "is_membrane", "is_secreted", "is_cell_surface_candidate",
)


def clean_text(*, value: object) -> str:
    """Normalise a scalar annotation while recognising missing-value tokens.

    Args:
        value: Scalar value from an annotation table.

    Returns:
        Stripped lower-case text, or an empty string for a missing value.

    Raises:
        TypeError: If a non-scalar value is supplied.
    """
    if not pd.api.types.is_scalar(value):
        raise TypeError("Annotation values must be scalars")
    if pd.isna(value):
        return ""
    text = " ".join(str(value).strip().lower().split())
    return "" if text in MISSING else text


def feature_present(*, value: object, feature: str) -> bool:
    """Recognise an explicitly annotated signal peptide or transmembrane feature.

    Args:
        value: UniProt feature text or an explicit Boolean annotation.
        feature: Either signal_peptide or transmembrane.

    Returns:
        True only for a positive annotation. False means unsupported, not biologically absent.

    Raises:
        ValueError: If the feature name is unsupported.
    """
    tokens = {"signal_peptide": ("signal ", "signal peptide"),
              "transmembrane": ("transmem ", "transmembrane")}
    if feature not in tokens:
        raise ValueError("Unsupported feature: " + feature)
    text = clean_text(value=value)
    if text in {"true", "yes", "1", "1.0"}:
        return True
    return any(text.startswith(prefix) for prefix in tokens[feature])


def accessibility_score(*, flags: Dict[str, bool], target_class: str) -> int:
    """Apply the existing zero-to-eight accessibility heuristic with explicit bounds.

    Args:
        flags: Corrected cell-surface, secreted and membrane indicators.
        target_class: Existing broad class; no new functional classification is inferred.

    Returns:
        Integer heuristic score. It does not measure experimental druggability.
    """
    score = (5 if flags["is_cell_surface_candidate"] else
             4 if flags["is_secreted"] else 2 if flags["is_membrane"] else 0)
    category = clean_text(value=target_class)
    if category in {"gpcr", "ion_channel", "transporter", "receptor"}:
        score += 3
    elif category == "enzyme":
        score += 2
    return score


def repair_annotations(*, master: pd.DataFrame) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Recalculate flags and accessibility while retaining rows, identifiers and raw evidence.

    Args:
        master: Master table with frozen UniProt source fields and broad protein classes.

    Returns:
        Corrected table and a long-format record of every changed field.

    Raises:
        ValueError: If required columns or gene identifiers are missing.
    """
    required = {
        "gene_key", "uniprot_signal_peptide_raw", "uniprot_transmembrane_raw",
        "uniprot_subcellular_location", "uniprot_keywords", "uniprot_go_cc",
        "predicted_target_class",
    }
    absent = required.difference(master.columns)
    if absent:
        raise ValueError("Missing master columns: " + ", ".join(sorted(absent)))
    if master.empty or master["gene_key"].map(lambda v: clean_text(value=v)).eq("").any():
        raise ValueError("The master must contain non-empty gene identifiers")
    corrected = master.copy(deep=True)
    changes = []
    calculated = []
    for row_number, record in enumerate(master.to_dict(orient="records"), start=1):
        location = clean_text(value=record["uniprot_subcellular_location"])
        keywords = clean_text(value=record["uniprot_keywords"])
        ontology = clean_text(value=record["uniprot_go_cc"])
        flags = {
            "has_signal_peptide": feature_present(
                value=record["uniprot_signal_peptide_raw"], feature="signal_peptide"),
            "has_transmembrane": feature_present(
                value=record["uniprot_transmembrane_raw"], feature="transmembrane"),
            "is_extracellular": any(token in location for token in ["extracellular", "secreted"])
            or any(token in ontology for token in ["extracellular", "external side of plasma"]),
            "is_plasma_membrane": any(
                token in location + ";" + ontology
                for token in ["plasma membrane", "cell membrane", "cell surface"]),
        }
        flags["is_membrane"] = (flags["has_transmembrane"] or flags["is_plasma_membrane"]
                                or "membrane" in keywords or "membrane" in location
                                or "membrane" in ontology)
        flags["is_secreted"] = (flags["has_signal_peptide"] and
                                not flags["has_transmembrane"] and flags["is_extracellular"])
        flags["is_cell_surface_candidate"] = (flags["is_plasma_membrane"]
                                              and flags["is_extracellular"])
        values = dict(flags)
        values["biochemical_accessibility_score"] = accessibility_score(
            flags=flags, target_class=record["predicted_target_class"])
        values["biochemical_accessibility_score_norm"] = (
            values["biochemical_accessibility_score"] / 8.0)
        values["biochem_scaling_note"] = "fixed_divisor_8_submission_repair_v" + VERSION
        for field in (*FLAG_FIELDS, "biochemical_accessibility_score"):
            original = record.get(field)
            if field in FLAG_FIELDS:
                original_parsed = clean_text(value=original) in {"true", "1", "1.0", "yes"}
            else:
                original_parsed = original
            if pd.isna(original_parsed) or original_parsed != values[field]:
                changes.append({"source_row_number": row_number, "gene_key": record["gene_key"],
                                "field": field, "old_value": original, "new_value": values[field]})
        calculated.append(values)
    recalculated = pd.DataFrame(calculated, index=master.index)
    for column in recalculated:
        corrected[column] = recalculated[column]
    columns = ["source_row_number", "gene_key", "field", "old_value", "new_value"]
    change_table = pd.DataFrame(changes, columns=columns)
    LOGGER.info("Recalculated %s rows; %s changed annotations or raw scores",
                len(master), len(change_table))
    return corrected, change_table


def main(*, argv=None) -> int:
    """Run the frozen-table annotation correction from named command-line arguments.

    Args:
        argv: Optional argument list for testing.

    Returns:
        Zero after successful completion.
    """
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--master-tsv", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    table = pd.read_csv(args.master_tsv, sep="\t", low_memory=False)
    corrected, changes = repair_annotations(master=table)
    args.output_dir.mkdir(parents=True, exist_ok=False)
    corrected.to_csv(args.output_dir / "master_annotations_corrected.tsv.gz", sep="\t", index=False)
    changes.to_csv(args.output_dir / "annotation_changes.tsv.gz", sep="\t", index=False)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
