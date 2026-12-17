#!/usr/bin/env python3

"""
Create and query genus-specific SQLite databases for MLST profile matching.

Each supported genus has a separate profile file and SQLite database under:

    <reference_file_path>/MLST/<Genus>/

The implementation supports exact profile matching and reports the closest
partial profile or tied profiles when an exact sequence type cannot be found.
"""

# Standard library imports
import logging
import os
import sqlite3
from typing import Any, TextIO

# Third-party imports
from olctools.accessoryFunctions.metadata import CustomBox
import pandas as pd


PROFILE_TABLE = "profiles"

ST_COLUMN_CANDIDATES = (
    "ST",
    "SequenceType",
    "Sequence Type",
    "sequence_type",
    "st",
)

NON_LOCUS_COLUMNS = {
    "st",
    "sequencetype",
    "sequence type",
    "sequence_type",
    "clonal_complex",
    "clonalcomplex",
    "clonal complex",
    "cc",
    "species",
    "genus",
    "notes",
}


def ensure_mlst_sqlite_database(
    *,
    genus_database_path: str,
    logger: logging.Logger,
    profile_path: str,
) -> str:
    """
    Ensure that a current genus-specific MLST SQLite database exists.

    The SQLite database is recreated when it does not exist or when the
    source profile file is newer than the existing database.

    Args:
        genus_database_path: Genus-specific MLST directory.
        logger: Logger used for status messages.
        profile_path: Tab-delimited MLST profile file.

    Returns:
        Path to the SQLite database.

    Raises:
        FileNotFoundError: If the profile file does not exist.
        ValueError: If the profile is invalid.
    """
    if not os.path.isfile(profile_path):
        raise FileNotFoundError(
            f"MLST profile file does not exist: {profile_path}"
        )

    sqlite_database = os.path.join(
        genus_database_path,
        "mlst.sqlite",
    )

    database_is_stale = (
        not os.path.isfile(sqlite_database)
        or os.path.getmtime(profile_path)
        > os.path.getmtime(sqlite_database)
    )

    if database_is_stale:
        create_mlst_sqlite_database(
            database_path=sqlite_database,
            logger=logger,
            profile_path=profile_path,
        )

    return sqlite_database


def create_mlst_sqlite_database(
    *,
    database_path: str,
    logger: logging.Logger,
    profile_path: str,
) -> None:
    """
    Create a SQLite database from a genus-specific MLST profile.

    All profile values are stored as strings. The sequence-type column is
    normalized to ``ST`` for consistent downstream querying.

    Args:
        database_path: Output SQLite database path.
        logger: Logger used for status messages.
        profile_path: Tab-delimited MLST profile file.

    Raises:
        ValueError: If the profile is empty, contains duplicate columns,
            lacks a recognized sequence-type column, or normalization would
            create duplicate ``ST`` columns.
    """
    logger.info(
        "Creating genus-specific MLST SQLite database: %s",
        database_path,
    )

    profiles = pd.read_csv(
        profile_path,
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )

    if profiles.empty:
        raise ValueError(
            f"MLST profile file contains no profiles: {profile_path}"
        )

    profile_columns = list(profiles.columns)
    duplicate_columns = _find_duplicate_columns(columns=profile_columns)

    if duplicate_columns:
        raise ValueError(
            "MLST profile contains duplicate columns: "
            f"{duplicate_columns}"
        )

    sequence_type_column = identify_sequence_type_column(
        columns=profile_columns
    )

    if sequence_type_column != "ST" and "ST" in profile_columns:
        raise ValueError(
            "MLST profile contains both an ST column and a second "
            f"sequence-type column named {sequence_type_column!r}."
        )

    if sequence_type_column != "ST":
        profiles = profiles.rename(
            columns={sequence_type_column: "ST"}
        )

    os.makedirs(
        os.path.dirname(database_path),
        exist_ok=True,
    )

    with sqlite3.connect(database_path) as connection:
        profiles.to_sql(
            PROFILE_TABLE,
            connection,
            if_exists="replace",
            index=False,
        )
        connection.execute(
            f'CREATE INDEX IF NOT EXISTS idx_mlst_st '
            f'ON {PROFILE_TABLE}("ST")'
        )
        connection.commit()

    logger.info(
        "Created MLST SQLite database with %d profiles",
        len(profiles),
    )


def identify_sequence_type_column(
    *,
    columns: list[str],
) -> str:
    """
    Identify the sequence-type column in an MLST profile.

    Exact candidate matches are preferred. If no exact match exists, a
    case-insensitive and whitespace-trimmed comparison is used while
    preserving the source column spelling.

    Args:
        columns: Profile column names.

    Returns:
        Name of the sequence-type column as it appears in the profile.

    Raises:
        ValueError: If no supported sequence-type column is present or if
            several columns match the supported names.
    """
    exact_matches = [
        candidate
        for candidate in ST_COLUMN_CANDIDATES
        if candidate in columns
    ]

    if len(exact_matches) == 1:
        return exact_matches[0]

    if len(exact_matches) > 1:
        raise ValueError(
            "The MLST profile contains multiple recognized sequence-type "
            f"columns: {exact_matches}."
        )

    normalized_candidates = {
        candidate.strip().casefold()
        for candidate in ST_COLUMN_CANDIDATES
    }
    normalized_matches = [
        column
        for column in columns
        if column.strip().casefold() in normalized_candidates
    ]

    if len(normalized_matches) == 1:
        return normalized_matches[0]

    if len(normalized_matches) > 1:
        raise ValueError(
            "The MLST profile contains multiple sequence-type columns after "
            f"case-insensitive normalization: {normalized_matches}."
        )

    raise ValueError(
        "The MLST profile does not contain a recognized sequence-type "
        f"column. Expected one of {ST_COLUMN_CANDIDATES}; observed "
        f"{columns}."
    )


def get_profile_columns(
    *,
    connection: sqlite3.Connection,
) -> list[str]:
    """
    Return column names from the MLST profiles table.

    Args:
        connection: Open SQLite connection.

    Returns:
        Ordered profile column names.

    Raises:
        ValueError: If the profiles table is absent or has no columns.
    """
    cursor = connection.cursor()
    cursor.execute(f"PRAGMA table_info({PROFILE_TABLE})")
    columns = [row[1] for row in cursor.fetchall()]

    if not columns:
        raise ValueError(
            f"SQLite table {PROFILE_TABLE!r} does not exist or has no columns."
        )

    return columns


def get_locus_columns(
    *,
    profile_columns: list[str],
) -> list[str]:
    """
    Extract MLST locus columns from profile columns.

    Metadata-column comparison is case-insensitive and ignores surrounding
    whitespace.

    Args:
        profile_columns: All columns in the MLST profile.

    Returns:
        Ordered locus columns.
    """
    return [
        column
        for column in profile_columns
        if column.strip().casefold() not in NON_LOCUS_COLUMNS
    ]


def get_mlst_profiles(
    *,
    connection: sqlite3.Connection,
    logger: logging.Logger,
    report: str,
    sample: CustomBox,
) -> CustomBox:
    """
    Find the best MLST profiles for a sample and update its metadata.

    An exact profile requires one unambiguous allele call at every MLST locus
    and exact agreement with the database profile. If no exact profile exists,
    all profiles tied for the largest positive number of matching loci are
    reported. No profile is returned when no loci were called or when the best
    profile has zero matching loci.

    Args:
        connection: Open genus-specific SQLite connection.
        logger: Logger used for status messages.
        report: Genus-specific combined MLST report path.
        sample: Sample metadata containing ``sample.mlst.allele_calls``.

    Returns:
        Updated sample metadata.

    Raises:
        ValueError: If the database has no loci or no profile rows.
    """
    profile_columns = get_profile_columns(connection=connection)
    locus_columns = get_locus_columns(profile_columns=profile_columns)

    if not locus_columns:
        raise ValueError(
            "No MLST locus columns were found in the profile database."
        )

    cursor = connection.cursor()
    cursor.execute(f"SELECT * FROM {PROFILE_TABLE}")
    profile_rows = cursor.fetchall()

    if not profile_rows:
        raise ValueError(
            "The MLST profiles table contains no profile rows."
        )

    matches = _score_profiles(
        allele_calls=sample.mlst.allele_calls,
        locus_columns=locus_columns,
        profile_columns=profile_columns,
        profile_rows=profile_rows,
    )

    sample.mlst.matches = {
        "sequence_types": [match["ST"] for match in matches],
        "match_details": matches,
    }

    _write_matching_profiles(
        locus_columns=locus_columns,
        matches=matches,
        report=report,
        sample=sample,
    )

    if matches:
        logger.info(
            "Sample %s MLST match: ST=%s; matches=%d/%d; exact=%s",
            sample.name,
            ",".join(str(match["ST"]) for match in matches),
            matches[0]["matches"],
            matches[0]["total"],
            matches[0]["exact"],
        )
    else:
        logger.warning(
            "No MLST profile with a positive locus match was found for "
            "sample %s",
            sample.name,
        )

    return sample


def _score_profiles(
    *,
    allele_calls: dict[str, list[str]],
    locus_columns: list[str],
    profile_columns: list[str],
    profile_rows: list[tuple[Any, ...]],
) -> list[dict[str, Any]]:
    """
    Score each MLST profile against observed allele calls.

    Ambiguous loci containing multiple observed alleles do not count as
    matches. Missing loci also do not count as matches. Profiles are returned
    only when at least one unambiguous observed allele matches.

    Args:
        allele_calls: Observed alleles grouped by locus.
        locus_columns: MLST locus columns.
        profile_columns: All profile columns.
        profile_rows: Rows loaded from SQLite.

    Returns:
        Profiles tied for the highest positive number of matching loci, or an
        empty list when no unambiguous allele calls or positive matches exist.
    """
    called_loci = {
        locus
        for locus in locus_columns
        if len(allele_calls.get(locus, [])) == 1
    }

    if not called_loci:
        return []

    best_match_count = 0
    best_profiles: list[dict[str, Any]] = []

    for profile_row in profile_rows:
        profile = dict(zip(profile_columns, profile_row))
        match_count = 0
        allele_details: dict[str, dict[str, Any]] = {}

        for locus in locus_columns:
            expected = str(profile.get(locus, ""))
            observed = [
                str(allele)
                for allele in allele_calls.get(locus, [])
            ]
            is_match = (
                len(observed) == 1
                and observed[0] == expected
            )

            if is_match:
                match_count += 1

            allele_details[locus] = {
                "expected": expected,
                "observed": observed,
                "match": is_match,
            }

        match = {
            "ST": str(profile["ST"]),
            "matches": match_count,
            "total": len(locus_columns),
            "called_loci": len(called_loci),
            "percent": (
                match_count / len(locus_columns) * 100
                if locus_columns
                else 0.0
            ),
            "called_percent": (
                match_count / len(called_loci) * 100
                if called_loci
                else 0.0
            ),
            "exact": (
                match_count == len(locus_columns)
                and len(called_loci) == len(locus_columns)
            ),
            "alleles": allele_details,
        }

        for column in profile_columns:
            if column != "ST" and column not in locus_columns:
                match[column] = profile.get(column, "")

        if match_count > best_match_count:
            best_match_count = match_count
            best_profiles = [match]
        elif match_count == best_match_count and match_count > 0:
            best_profiles.append(match)

    return best_profiles


def _write_matching_profiles(
    *,
    locus_columns: list[str],
    matches: list[dict[str, Any]],
    report: str,
    sample: CustomBox,
) -> None:
    """
    Append the best MLST profile matches to a genus-specific report.

    Args:
        locus_columns: Ordered MLST loci.
        matches: Best-scoring profile matches.
        report: Genus-specific combined report path.
        sample: Sample metadata.

    Raises:
        ValueError: If an existing report header does not match the expected
            genus-specific schema.
    """
    os.makedirs(os.path.dirname(report), exist_ok=True)

    header = [
        "Strain",
        "ReferenceGenus",
        "MLSTDatabase",
        "SequenceType",
        "Matches",
        "TotalLoci",
        "CalledLoci",
        "PercentMatch",
        "PercentCalledMatched",
        "ExactMatch",
        *locus_columns,
    ]

    report_exists = os.path.isfile(report)

    if report_exists:
        _validate_existing_report_header(
            expected_header=header,
            report=report,
        )

    with open(report, "a", encoding="utf-8") as report_file:
        if not report_exists:
            report_file.write("\t".join(header) + "\n")

        if not matches:
            _write_no_match_row(
                locus_columns=locus_columns,
                report_file=report_file,
                sample=sample,
            )
            return

        for match in matches:
            row = [
                sample.name,
                str(sample.general.reference_genus),
                str(sample.mlst.database_genus),
                str(match["ST"]),
                str(match["matches"]),
                str(match["total"]),
                str(match["called_loci"]),
                f'{match["percent"]:.1f}',
                f'{match["called_percent"]:.1f}',
                str(match["exact"]),
            ]

            for locus in locus_columns:
                detail = match["alleles"][locus]
                row.append(
                    format_allele_display(
                        expected=detail["expected"],
                        observed=detail["observed"],
                    )
                )

            report_file.write("\t".join(row) + "\n")


def _write_no_match_row(
    *,
    locus_columns: list[str],
    report_file: TextIO,
    sample: CustomBox,
) -> None:
    """
    Write a row for a sample with no positive profile match.

    Args:
        locus_columns: Ordered MLST loci.
        report_file: Open report handle.
        sample: Sample metadata.
    """
    called_loci = sum(
        1
        for locus in locus_columns
        if len(sample.mlst.allele_calls.get(locus, [])) == 1
    )

    row = [
        sample.name,
        str(sample.general.reference_genus),
        str(sample.mlst.database_genus),
        "NA",
        "0",
        str(len(locus_columns)),
        str(called_loci),
        "0.0",
        "0.0",
        "False",
        *[
            format_allele_display(
                expected="",
                observed=sample.mlst.allele_calls.get(locus, []),
            )
            for locus in locus_columns
        ],
    ]
    report_file.write("\t".join(row) + "\n")


def _validate_existing_report_header(
    *,
    expected_header: list[str],
    report: str,
) -> None:
    """
    Validate that an existing report has the expected schema.

    Args:
        expected_header: Expected report columns.
        report: Existing report path.

    Raises:
        ValueError: If the existing report is empty or has a different header.
    """
    with open(report, "r", encoding="utf-8") as report_file:
        observed_line = report_file.readline().rstrip("\n")

    if not observed_line:
        raise ValueError(
            f"Existing MLST report has an empty header: {report}"
        )

    observed_header = observed_line.split("\t")

    if observed_header != expected_header:
        raise ValueError(
            "Existing MLST report header does not match the expected "
            f"genus-specific schema. Report: {report}; observed: "
            f"{observed_header}; expected: {expected_header}."
        )


def format_allele_display(
    *,
    expected: str,
    observed: list[str],
) -> str:
    """
    Format expected and observed alleles for the combined report.

    Cases:

    - Exact match: ``10``
    - Multiple observed alleles: ``10 692 (expected 10)``
    - Missing observed allele: ``NA (expected 45)``
    - Mismatch: ``12 (expected 45)``

    Args:
        expected: Allele in the selected profile.
        observed: Alleles detected in the sample.

    Returns:
        Human-readable allele result.
    """
    normalized_observed = [str(allele) for allele in observed]

    if not normalized_observed:
        return f"NA (expected {expected})" if expected else "NA"

    observed_text = " ".join(normalized_observed)

    if len(normalized_observed) > 1:
        return (
            f"{observed_text} (expected {expected})"
            if expected
            else observed_text
        )

    if expected and normalized_observed[0] != str(expected):
        return f"{normalized_observed[0]} (expected {expected})"

    return normalized_observed[0]


def _find_duplicate_columns(
    *,
    columns: list[str],
) -> list[str]:
    """
    Find duplicate profile columns.

    Args:
        columns: Profile columns.

    Returns:
        Sorted duplicate column names.
    """
    return sorted(
        {
            column
            for column in columns
            if columns.count(column) > 1
        }
    )


__all__ = [
    "create_mlst_sqlite_database",
    "ensure_mlst_sqlite_database",
    "format_allele_display",
    "get_locus_columns",
    "get_mlst_profiles",
    "get_profile_columns",
    "identify_sequence_type_column",
]
