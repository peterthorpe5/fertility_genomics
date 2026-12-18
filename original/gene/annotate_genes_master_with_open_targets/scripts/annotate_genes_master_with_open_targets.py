#!/usr/bin/env python3
"""
Annotate a Genes_Master worksheet with Open Targets tractability data.

This utility updates the gene-level biochemical evidence workbook used in the
fertility genomics project. It preserves all worksheets from the input workbook,
adds or updates Open Targets tractability columns in the Genes_Master worksheet,
and writes a new Excel workbook.

The Open Targets data are expected in the project gene-context table:

    gene_context_features_universe_plus_tractability.tsv.zip

Only Open Targets-related columns are added by default. Existing Genes_Master
columns are preserved. If a gene has no matching Open Targets row, the added
Open Targets cells are left blank.
"""

from __future__ import annotations

import argparse
import logging
import math
import sys
import time
import zipfile
from contextlib import contextmanager
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, Iterator, List, Mapping, Optional, Sequence, Tuple

import pandas as pd
from openpyxl import load_workbook
from openpyxl.styles import Font, PatternFill
from openpyxl.utils import get_column_letter


DEFAULT_SHEET_CANDIDATES = (
    "Genes_Master",
    "Gene_Master",
    "Genes master",
    "Gene master",
)

DEFAULT_OPEN_TARGETS_COLUMNS = (
    "ot_any_small_molecule_tractable",
    "ot_any_antibody_tractable",
    "ot_any_protac_tractable",
    "ot_tractability_summary",
    "ot_approved_symbol",
)

DEFAULT_TRACTABILITY_KEY_COLUMNS = (
    "gene_key",
    "gene_name",
    "ot_approved_symbol",
)

DEFAULT_WORKBOOK_KEY_COLUMNS = (
    "gene_key",
    "Description",
    "hgnc_symbol",
    "gene_symbol",
    "gene_name",
    "Name",
)


@dataclass(frozen=True)
class Config:
    """
    Runtime configuration for workbook annotation.

    Attributes
    ----------
    input_xlsx
        Input workbook path.
    tractability_tsv_zip
        Open Targets tractability table as TSV or zipped TSV.
    output_xlsx
        Output workbook path.
    genes_sheet
        Optional explicit Genes_Master worksheet name.
    workbook_key_columns
        Candidate columns to use for gene-symbol matching in the workbook.
    tractability_key_columns
        Candidate columns to use for gene-symbol matching in the tractability
        table.
    open_targets_columns
        Open Targets columns to transfer from the tractability table.
    include_context_columns
        Whether to add all columns from the tractability table rather than only
        Open Targets columns.
    write_qc_sheet
        Whether to add/update an OpenTargets_QC worksheet.
    overwrite_existing
        Whether to update existing output columns if they already exist.
    log_path
        Optional log-file path.
    log_level
        Logging level.
    """

    input_xlsx: Path
    tractability_tsv_zip: Path
    output_xlsx: Path
    genes_sheet: Optional[str]
    workbook_key_columns: Tuple[str, ...]
    tractability_key_columns: Tuple[str, ...]
    open_targets_columns: Tuple[str, ...]
    include_context_columns: bool
    write_qc_sheet: bool
    overwrite_existing: bool
    log_path: Optional[Path]
    log_level: str


@contextmanager
def timed(*, logger: logging.Logger, label: str) -> Iterator[None]:
    """
    Log start, completion, and elapsed time for a code block.

    Parameters
    ----------
    logger
        Logger instance.
    label
        Human-readable label for the timed block.

    Yields
    ------
    Iterator[None]
        Context manager body.
    """
    start_time = time.time()
    logger.info("%s: started", label)
    try:
        yield
    except Exception:
        elapsed = time.time() - start_time
        logger.exception("%s: failed after %.1f seconds", label, elapsed)
        raise
    elapsed = time.time() - start_time
    logger.info("%s: completed in %.1f seconds", label, elapsed)


def setup_logging(*, log_level: str, log_path: Optional[Path]) -> logging.Logger:
    """
    Configure console and optional file logging.

    Parameters
    ----------
    log_level
        Logging level name.
    log_path
        Optional file path for the log.

    Returns
    -------
    logging.Logger
        Configured logger.
    """
    logger = logging.getLogger("annotate_genes_master_with_open_targets")
    logger.handlers = []
    logger.propagate = False
    logger.setLevel(getattr(logging, log_level.upper(), logging.INFO))

    formatter = logging.Formatter(
        fmt="%(asctime)s | %(levelname)s | %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S",
    )

    stream_handler = logging.StreamHandler(stream=sys.stdout)
    stream_handler.setFormatter(formatter)
    stream_handler.setLevel(getattr(logging, log_level.upper(), logging.INFO))
    logger.addHandler(stream_handler)

    if log_path is not None:
        log_path.parent.mkdir(parents=True, exist_ok=True)
        file_handler = logging.FileHandler(filename=log_path)
        file_handler.setFormatter(formatter)
        file_handler.setLevel(getattr(logging, log_level.upper(), logging.INFO))
        logger.addHandler(file_handler)

    return logger


def parse_csv_argument(*, value: Optional[str], default: Sequence[str]) -> Tuple[str, ...]:
    """
    Parse a comma-separated command-line argument.

    Parameters
    ----------
    value
        Optional comma-separated string.
    default
        Default values used when value is missing or blank.

    Returns
    -------
    tuple[str, ...]
        Parsed values.
    """
    if value is None or not value.strip():
        return tuple(default)
    return tuple(item.strip() for item in value.split(",") if item.strip())


def parse_args(argv: Optional[Sequence[str]] = None) -> Config:
    """
    Parse command-line arguments.

    Parameters
    ----------
    argv
        Optional command-line arguments. If omitted, sys.argv is used.

    Returns
    -------
    Config
        Runtime configuration.
    """
    parser = argparse.ArgumentParser(
        description=(
            "Annotate the Genes_Master worksheet with Open Targets "
            "tractability data while preserving all workbook tabs."
        )
    )
    parser.add_argument(
        "--input_xlsx",
        required=True,
        type=Path,
        help="Input SUMMARY_fertility_evidence.biochem.xlsx workbook.",
    )
    parser.add_argument(
        "--tractability_tsv_zip",
        required=True,
        type=Path,
        help=(
            "Gene-context plus Open Targets tractability table. This may be "
            "a plain TSV, TSV.GZ, or TSV.ZIP file."
        ),
    )
    parser.add_argument(
        "--output_xlsx",
        required=True,
        type=Path,
        help="Output workbook path.",
    )
    parser.add_argument(
        "--genes_sheet",
        default=None,
        help=(
            "Genes worksheet name. If omitted, common names such as "
            "Genes_Master are detected automatically."
        ),
    )
    parser.add_argument(
        "--workbook_key_columns",
        default=None,
        help=(
            "Comma-separated candidate key columns in Genes_Master. Default: "
            f"{','.join(DEFAULT_WORKBOOK_KEY_COLUMNS)}"
        ),
    )
    parser.add_argument(
        "--tractability_key_columns",
        default=None,
        help=(
            "Comma-separated candidate key columns in the tractability table. "
            f"Default: {','.join(DEFAULT_TRACTABILITY_KEY_COLUMNS)}"
        ),
    )
    parser.add_argument(
        "--open_targets_columns",
        default=None,
        help=(
            "Comma-separated Open Targets columns to add. Default: "
            f"{','.join(DEFAULT_OPEN_TARGETS_COLUMNS)}"
        ),
    )
    parser.add_argument(
        "--include_context_columns",
        action="store_true",
        help=(
            "Add all tractability-table columns rather than only Open "
            "Targets columns. This is off by default."
        ),
    )
    parser.add_argument(
        "--no_write_qc_sheet",
        action="store_true",
        help="Do not add/update the OpenTargets_QC worksheet.",
    )
    parser.add_argument(
        "--no_overwrite_existing",
        action="store_true",
        help=(
            "Do not overwrite existing Open Targets columns in Genes_Master. "
            "New columns are still added."
        ),
    )
    parser.add_argument(
        "--log_path",
        type=Path,
        default=None,
        help="Optional log-file path.",
    )
    parser.add_argument(
        "--log_level",
        default="INFO",
        help="Logging level. Default: INFO.",
    )

    args = parser.parse_args(argv)
    return Config(
        input_xlsx=args.input_xlsx,
        tractability_tsv_zip=args.tractability_tsv_zip,
        output_xlsx=args.output_xlsx,
        genes_sheet=args.genes_sheet,
        workbook_key_columns=parse_csv_argument(
            value=args.workbook_key_columns,
            default=DEFAULT_WORKBOOK_KEY_COLUMNS,
        ),
        tractability_key_columns=parse_csv_argument(
            value=args.tractability_key_columns,
            default=DEFAULT_TRACTABILITY_KEY_COLUMNS,
        ),
        open_targets_columns=parse_csv_argument(
            value=args.open_targets_columns,
            default=DEFAULT_OPEN_TARGETS_COLUMNS,
        ),
        include_context_columns=args.include_context_columns,
        write_qc_sheet=not args.no_write_qc_sheet,
        overwrite_existing=not args.no_overwrite_existing,
        log_path=args.log_path,
        log_level=args.log_level,
    )


def normalise_gene_key(*, value: object) -> str:
    """
    Normalise a gene symbol-like value for matching.

    Parameters
    ----------
    value
        Raw value from a workbook cell or table column.

    Returns
    -------
    str
        Uppercase stripped key, or an empty string for missing values.
    """
    if value is None:
        return ""
    if isinstance(value, float) and math.isnan(value):
        return ""
    text = str(value).strip()
    if not text or text.lower() in {"nan", "none", "na", "<na>"}:
        return ""
    return text.upper()


def clean_value_for_excel(*, value: object) -> object:
    """
    Convert pandas/numpy missing values into Excel blanks.

    Parameters
    ----------
    value
        Value to write to Excel.

    Returns
    -------
    object
        Excel-safe value.
    """
    if value is None:
        return None
    if pd.isna(value):
        return None
    if hasattr(value, "item"):
        try:
            return value.item()
        except ValueError:
            return value
    return value


def read_tractability_table(*, path: Path, logger: logging.Logger) -> pd.DataFrame:
    """
    Read a TSV, TSV.GZ, or TSV.ZIP tractability table.

    Parameters
    ----------
    path
        Input tractability table path.
    logger
        Logger instance.

    Returns
    -------
    pandas.DataFrame
        Loaded table.
    """
    if str(path).endswith(".zip"):
        with zipfile.ZipFile(path) as archive:
            tsv_members = [
                name for name in archive.namelist()
                if name.endswith(".tsv") or name.endswith(".txt")
            ]
            if len(tsv_members) != 1:
                raise ValueError(
                    "Expected exactly one TSV/TXT member in zip file. Found: "
                    f"{tsv_members}"
                )
            member_name = tsv_members[0]
            logger.info("Reading zipped member %s", member_name)
            with archive.open(member_name) as handle:
                dataframe = pd.read_csv(filepath_or_buffer=handle, sep="\t", low_memory=False)
    else:
        dataframe = pd.read_csv(filepath_or_buffer=path, sep="\t", low_memory=False)

    logger.info(
        "Loaded tractability table with %d rows x %d columns",
        dataframe.shape[0],
        dataframe.shape[1],
    )
    return dataframe


def choose_available_columns(
    *,
    dataframe: pd.DataFrame,
    requested_columns: Sequence[str],
    include_context_columns: bool,
) -> List[str]:
    """
    Choose which tractability columns should be added to Genes_Master.

    Parameters
    ----------
    dataframe
        Tractability table.
    requested_columns
        Requested Open Targets columns.
    include_context_columns
        Whether to include all tractability table columns.

    Returns
    -------
    list[str]
        Columns to transfer.
    """
    if include_context_columns:
        return list(dataframe.columns)

    selected = []
    for column in requested_columns:
        if column in dataframe.columns:
            selected.append(column)
    return selected


def find_sheet_name(*, workbook, explicit_sheet: Optional[str]) -> str:
    """
    Find the worksheet containing the gene-level master table.

    Parameters
    ----------
    workbook
        OpenPyXL workbook object.
    explicit_sheet
        Optional user-specified sheet name.

    Returns
    -------
    str
        Worksheet name.
    """
    if explicit_sheet is not None:
        if explicit_sheet not in workbook.sheetnames:
            raise ValueError(
                f"Requested sheet {explicit_sheet!r} not found. Available "
                f"sheets: {workbook.sheetnames}"
            )
        return explicit_sheet

    for candidate in DEFAULT_SHEET_CANDIDATES:
        if candidate in workbook.sheetnames:
            return candidate

    raise ValueError(
        "Could not find Genes_Master worksheet. Available sheets: "
        f"{workbook.sheetnames}"
    )


def read_header_map(*, worksheet, header_row: int = 1) -> Dict[str, int]:
    """
    Read worksheet headers and their 1-based column indices.

    Parameters
    ----------
    worksheet
        OpenPyXL worksheet.
    header_row
        Header row number.

    Returns
    -------
    dict[str, int]
        Header to column index mapping.
    """
    header_map = {}
    for cell in worksheet[header_row]:
        if cell.value is None:
            continue
        header = str(cell.value).strip()
        if header and header not in header_map:
            header_map[header] = cell.column
    return header_map


def first_existing_column(
    *,
    header_map: Mapping[str, int],
    candidates: Sequence[str],
) -> Optional[str]:
    """
    Return the first candidate column present in a header map.

    Parameters
    ----------
    header_map
        Header map from the worksheet.
    candidates
        Candidate column names in priority order.

    Returns
    -------
    Optional[str]
        First present column, or None if no candidate was found.
    """
    for candidate in candidates:
        if candidate in header_map:
            return candidate
    return None


def build_tractability_lookup(
    *,
    dataframe: pd.DataFrame,
    key_columns: Sequence[str],
    transfer_columns: Sequence[str],
    logger: logging.Logger,
) -> Tuple[Dict[str, Dict[str, object]], pd.DataFrame]:
    """
    Build a gene-key lookup from the tractability table.

    Parameters
    ----------
    dataframe
        Tractability table.
    key_columns
        Candidate key columns.
    transfer_columns
        Columns to transfer to the workbook.
    logger
        Logger instance.

    Returns
    -------
    tuple[dict[str, dict[str, object]], pandas.DataFrame]
        Lookup dictionary and duplicate-key summary.
    """
    available_key_columns = [
        column for column in key_columns if column in dataframe.columns
    ]
    if not available_key_columns:
        raise ValueError(
            "None of the requested tractability key columns were present. "
            f"Requested: {key_columns}; available columns include: "
            f"{list(dataframe.columns)[:20]}"
        )

    missing_transfer_columns = [
        column for column in transfer_columns if column not in dataframe.columns
    ]
    if missing_transfer_columns:
        logger.warning(
            "Requested transfer columns missing from tractability table: %s",
            missing_transfer_columns,
        )

    lookup: Dict[str, Dict[str, object]] = {}
    key_to_first_row_index: Dict[str, int] = {}
    duplicate_counts: Dict[str, int] = {}

    for row_index, row in dataframe.iterrows():
        row_dict = {
            column: row[column]
            for column in transfer_columns
            if column in dataframe.columns
        }
        row_keys = {
            normalise_gene_key(value=row.get(key_column))
            for key_column in available_key_columns
        }
        row_keys = {key for key in row_keys if key}

        for key in row_keys:
            if key in lookup:
                if key_to_first_row_index.get(key) != row_index:
                    duplicate_counts[key] = duplicate_counts.get(key, 1) + 1
                continue
            lookup[key] = row_dict
            key_to_first_row_index[key] = row_index

    duplicate_summary = pd.DataFrame(
        {
            "normalised_gene_key": list(duplicate_counts.keys()),
            "n_distinct_rows": list(duplicate_counts.values()),
        }
    ).sort_values("normalised_gene_key") if duplicate_counts else pd.DataFrame(
        columns=["normalised_gene_key", "n_distinct_rows"]
    )

    logger.info(
        "Built Open Targets lookup with %d unique keys using key columns: %s",
        len(lookup),
        ", ".join(available_key_columns),
    )
    if not duplicate_summary.empty:
        logger.warning(
            "Found %d duplicate/alias keys while building lookup",
            duplicate_summary.shape[0],
        )

    return lookup, duplicate_summary


def ensure_output_columns(
    *,
    worksheet,
    header_map: Dict[str, int],
    transfer_columns: Sequence[str],
    status_columns: Sequence[str],
) -> Dict[str, int]:
    """
    Ensure output columns exist in the Genes_Master worksheet.

    Parameters
    ----------
    worksheet
        OpenPyXL worksheet.
    header_map
        Current header map.
    transfer_columns
        Open Targets columns to add or update.
    status_columns
        Additional QC/status columns.

    Returns
    -------
    dict[str, int]
        Updated header map.
    """
    next_col = worksheet.max_column + 1
    for column in list(transfer_columns) + list(status_columns):
        if column in header_map:
            continue
        worksheet.cell(row=1, column=next_col, value=column)
        header_map[column] = next_col
        next_col += 1
    return header_map


def style_added_headers(
    *,
    worksheet,
    added_columns: Sequence[str],
    header_map: Mapping[str, int],
) -> None:
    """
    Apply simple styling to added Open Targets columns.

    Parameters
    ----------
    worksheet
        OpenPyXL worksheet.
    added_columns
        Added or updated column headers.
    header_map
        Header to column-index map.
    """
    header_fill = PatternFill(fill_type="solid", fgColor="D9EAF7")
    header_font = Font(bold=True)

    for column in added_columns:
        column_index = header_map[column]
        cell = worksheet.cell(row=1, column=column_index)
        cell.fill = header_fill
        cell.font = header_font
        worksheet.column_dimensions[get_column_letter(column_index)].width = min(
            max(len(column) + 2, 12),
            45,
        )


def update_genes_master_sheet(
    *,
    worksheet,
    tractability_lookup: Mapping[str, Mapping[str, object]],
    workbook_key_columns: Sequence[str],
    transfer_columns: Sequence[str],
    overwrite_existing: bool,
    logger: logging.Logger,
) -> pd.DataFrame:
    """
    Add Open Targets data to the Genes_Master worksheet.

    Parameters
    ----------
    worksheet
        Genes_Master worksheet.
    tractability_lookup
        Gene-key lookup for Open Targets values.
    workbook_key_columns
        Candidate key columns in Genes_Master.
    transfer_columns
        Open Targets columns to add or update.
    overwrite_existing
        Whether existing values in transfer columns should be overwritten.
    logger
        Logger instance.

    Returns
    -------
    pandas.DataFrame
        QC summary table.
    """
    header_map = read_header_map(worksheet=worksheet)
    available_workbook_key_columns = [
        column for column in workbook_key_columns if column in header_map
    ]
    if not available_workbook_key_columns:
        raise ValueError(
            "No workbook key columns were present in Genes_Master. Requested: "
            f"{workbook_key_columns}; observed headers include: "
            f"{list(header_map)[:30]}"
        )

    status_columns = (
        "ot_annotation_match_status",
        "ot_annotation_match_key",
        "ot_annotation_match_column",
    )
    existing_headers = set(header_map)
    header_map = ensure_output_columns(
        worksheet=worksheet,
        header_map=header_map,
        transfer_columns=transfer_columns,
        status_columns=status_columns,
    )
    added_headers = [
        column for column in list(transfer_columns) + list(status_columns)
        if column not in existing_headers or column in transfer_columns
    ]
    style_added_headers(
        worksheet=worksheet,
        added_columns=added_headers,
        header_map=header_map,
    )

    n_rows = max(worksheet.max_row - 1, 0)
    n_matched = 0
    n_unmatched = 0
    n_updated_cells = 0

    for row_index in range(2, worksheet.max_row + 1):
        matched_key = ""
        matched_column = ""
        matched_values: Optional[Mapping[str, object]] = None

        for key_column in available_workbook_key_columns:
            key_value = worksheet.cell(
                row=row_index,
                column=header_map[key_column],
            ).value
            candidate_key = normalise_gene_key(value=key_value)
            if candidate_key and candidate_key in tractability_lookup:
                matched_key = candidate_key
                matched_column = key_column
                matched_values = tractability_lookup[candidate_key]
                break

        if matched_values is None:
            n_unmatched += 1
            worksheet.cell(
                row=row_index,
                column=header_map["ot_annotation_match_status"],
                value=None,
            )
            worksheet.cell(
                row=row_index,
                column=header_map["ot_annotation_match_key"],
                value=None,
            )
            worksheet.cell(
                row=row_index,
                column=header_map["ot_annotation_match_column"],
                value=None,
            )
            continue

        n_matched += 1
        worksheet.cell(
            row=row_index,
            column=header_map["ot_annotation_match_status"],
            value="matched",
        )
        worksheet.cell(
            row=row_index,
            column=header_map["ot_annotation_match_key"],
            value=matched_key,
        )
        worksheet.cell(
            row=row_index,
            column=header_map["ot_annotation_match_column"],
            value=matched_column,
        )

        for column in transfer_columns:
            if column not in matched_values:
                continue
            cell = worksheet.cell(row=row_index, column=header_map[column])
            if cell.value not in (None, "") and not overwrite_existing:
                continue
            cell.value = clean_value_for_excel(value=matched_values[column])
            n_updated_cells += 1

    logger.info(
        "Updated Genes_Master: %d rows, %d matched, %d unmatched, %d cells updated",
        n_rows,
        n_matched,
        n_unmatched,
        n_updated_cells,
    )

    return pd.DataFrame(
        [
            {"metric": "genes_master_rows", "value": n_rows},
            {"metric": "matched_rows", "value": n_matched},
            {"metric": "unmatched_rows", "value": n_unmatched},
            {"metric": "updated_cells", "value": n_updated_cells},
            {
                "metric": "match_rate",
                "value": n_matched / n_rows if n_rows else 0,
            },
            {
                "metric": "workbook_key_columns_used",
                "value": ";".join(available_workbook_key_columns),
            },
            {
                "metric": "open_targets_columns_added_or_updated",
                "value": ";".join(transfer_columns),
            },
        ]
    )


def write_qc_sheet(
    *,
    workbook,
    qc_summary: pd.DataFrame,
    duplicate_summary: pd.DataFrame,
    sheet_name: str = "OpenTargets_QC",
) -> None:
    """
    Add or update a QC worksheet summarising the annotation merge.

    Parameters
    ----------
    workbook
        OpenPyXL workbook.
    qc_summary
        Merge summary table.
    duplicate_summary
        Duplicate-key summary from the tractability table.
    sheet_name
        QC worksheet name.
    """
    if sheet_name in workbook.sheetnames:
        del workbook[sheet_name]
    worksheet = workbook.create_sheet(title=sheet_name)

    worksheet.cell(row=1, column=1, value="Open Targets annotation QC")
    worksheet.cell(row=1, column=1).font = Font(bold=True, size=14)

    start_row = 3
    for col_index, column in enumerate(qc_summary.columns, start=1):
        worksheet.cell(row=start_row, column=col_index, value=column)
        worksheet.cell(row=start_row, column=col_index).font = Font(bold=True)
    for row_offset, (_, row) in enumerate(qc_summary.iterrows(), start=1):
        for col_index, column in enumerate(qc_summary.columns, start=1):
            worksheet.cell(
                row=start_row + row_offset,
                column=col_index,
                value=clean_value_for_excel(value=row[column]),
            )

    duplicate_start = start_row + qc_summary.shape[0] + 4
    worksheet.cell(
        row=duplicate_start,
        column=1,
        value="Duplicate or alias keys in tractability lookup",
    )
    worksheet.cell(row=duplicate_start, column=1).font = Font(bold=True)

    if duplicate_summary.empty:
        worksheet.cell(row=duplicate_start + 1, column=1, value="None detected")
    else:
        for col_index, column in enumerate(duplicate_summary.columns, start=1):
            worksheet.cell(row=duplicate_start + 1, column=col_index, value=column)
            worksheet.cell(row=duplicate_start + 1, column=col_index).font = Font(
                bold=True
            )
        for row_offset, (_, row) in enumerate(duplicate_summary.iterrows(), start=2):
            for col_index, column in enumerate(duplicate_summary.columns, start=1):
                worksheet.cell(
                    row=duplicate_start + row_offset,
                    column=col_index,
                    value=clean_value_for_excel(value=row[column]),
                )

    worksheet.freeze_panes = "A4"
    worksheet.column_dimensions["A"].width = 38
    worksheet.column_dimensions["B"].width = 60


def run(*, config: Config, logger: logging.Logger) -> None:
    """
    Run workbook annotation.

    Parameters
    ----------
    config
        Runtime configuration.
    logger
        Logger instance.
    """
    with timed(logger=logger, label="Load tractability table"):
        tractability = read_tractability_table(
            path=config.tractability_tsv_zip,
            logger=logger,
        )
        transfer_columns = choose_available_columns(
            dataframe=tractability,
            requested_columns=config.open_targets_columns,
            include_context_columns=config.include_context_columns,
        )
        if not transfer_columns:
            raise ValueError(
                "No Open Targets columns selected for transfer. Check column "
                "names or use --include_context_columns."
            )
        logger.info("Selected %d columns for transfer", len(transfer_columns))

        lookup, duplicate_summary = build_tractability_lookup(
            dataframe=tractability,
            key_columns=config.tractability_key_columns,
            transfer_columns=transfer_columns,
            logger=logger,
        )

    with timed(logger=logger, label="Load workbook"):
        workbook = load_workbook(filename=config.input_xlsx)
        genes_sheet_name = find_sheet_name(
            workbook=workbook,
            explicit_sheet=config.genes_sheet,
        )
        logger.info("Using genes worksheet: %s", genes_sheet_name)
        worksheet = workbook[genes_sheet_name]

    with timed(logger=logger, label="Annotate Genes_Master"):
        qc_summary = update_genes_master_sheet(
            worksheet=worksheet,
            tractability_lookup=lookup,
            workbook_key_columns=config.workbook_key_columns,
            transfer_columns=transfer_columns,
            overwrite_existing=config.overwrite_existing,
            logger=logger,
        )
        if config.write_qc_sheet:
            write_qc_sheet(
                workbook=workbook,
                qc_summary=qc_summary,
                duplicate_summary=duplicate_summary,
            )

    with timed(logger=logger, label="Save annotated workbook"):
        config.output_xlsx.parent.mkdir(parents=True, exist_ok=True)
        workbook.save(filename=config.output_xlsx)
        logger.info("Wrote annotated workbook to %s", config.output_xlsx)


def main() -> None:
    """Run the command-line entry point."""
    config = parse_args()
    logger = setup_logging(log_level=config.log_level, log_path=config.log_path)
    logger.info("Annotate Genes_Master with Open Targets data starting")
    logger.info("Input workbook: %s", config.input_xlsx)
    logger.info("Tractability table: %s", config.tractability_tsv_zip)
    logger.info("Output workbook: %s", config.output_xlsx)
    run(config=config, logger=logger)
    logger.info("Annotate Genes_Master with Open Targets data finished")


if __name__ == "__main__":
    main()
