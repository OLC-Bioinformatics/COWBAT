#!/usr/bin/env python3

"""
Methods for rMLST typing using SQLite database
"""

# Standard imports
import logging
import os
import sqlite3
from typing import (
    Any,
    Dict,
    List,
    Tuple
)

# Third-party imports
from olctools.accessoryFunctions.accessoryFunctions import CustomBox

# Local imports
from cowbat.database_utils import (
    create_sqlite_database,
    define_output_columns,
    get_db_columns,
)

__author__ = 'adamkoziol'


def _sqlite_database(
    *,  # Enforce keyword arguments
    logger: logging.Logger,
    reference_file_path: str
) -> Tuple[str, str]:
    """
    Ensure that the SQLite reference database exists

    Args:
        logger (logging.Logger): Logger object
        reference_file_path (str): Path to the reference database

    Returns:
        Tuple[str, str]: Path to the SQLite database and the rMLST profile file
    """
    print("Entering _sqlite_database")
    # Set the path to the SQLite database
    sqlite_database = os.path.join(
        reference_file_path,
        'rmlst',
        'rmlst.sqlite'
    )

    # Set the path to the rMLST profile file
    profile_path = os.path.join(
        reference_file_path,
        'rmlst',
        'profile.txt'
    )

    # Ensure the directory structure exists
    os.makedirs(os.path.dirname(sqlite_database), exist_ok=True)

    # Ensure that the SQLite database exists
    if not os.path.isfile(sqlite_database):
        # Create the SQLite database
        create_sqlite_database(
            database_path=sqlite_database,
            logger=logger,
            profile_path=profile_path
        )
    return sqlite_database, profile_path


def _get_rmlst_profiles(
    *,  # Enforce keyword arguments
    conn: sqlite3.Connection,
    logger: logging.Logger,
    report: str,
    sample: CustomBox
) -> CustomBox:
    """
    Query rMLST profiles matching sample alleles.

    Args:
        conn: SQLite database connection
        logger: Logger object
        report: Path to the KMA rMLST report
        sample: Sample metadata object

    Returns:
        Updated sample object with matching profiles
    """
    cursor = conn.cursor()

    # Get column names
    db_columns = get_db_columns(cursor=cursor)
    print(f"db_columns: {db_columns}")

    # Define output column order
    output_columns = define_output_columns(db_columns=db_columns)
    print(f"output_columns: {output_columns}")

    # Create/check report file
    file_exists = os.path.isfile(report)
    mode = 'a' if file_exists else 'w'

    with open(report, mode, encoding='utf-8') as report:
        # Write header if new file
        if not file_exists:
            report.write('\t'.join(output_columns) + '\n')

        # Phase 1: Try perfect matches first
        perfect_matches = _find_perfect_matches(
            cursor=cursor,
            sample=sample,
            logger=logger
        )
        print(f"perfect_matches: {perfect_matches}")

        if perfect_matches:
            matches = _process_perfect_matches(
                perfect_matches=perfect_matches,
                db_columns=db_columns,
                sample=sample,
                logger=logger
            )
        else:
            # Phase 2: Find best partial matches
            matches = _find_best_partial_matches(
                cursor=cursor,
                sample=sample,
                db_columns=db_columns,
                logger=logger
            )
        print(f"matches: {matches}")

        # Write matching profiles
        _write_matching_profiles(
            matches=matches,
            bact_columns=[col for col in db_columns if col.startswith('BACT')],
            report=report,
            sample=sample,
            logger=logger
        )

    # Store results
    sample.rmlst.matches = {
        'rSTs': [m['rST'] for m in matches],
        'genus': list(set(m['genus'] for m in matches)),
        'species': list(set(m['species'] for m in matches)),
        'match_details': matches
    }

    logger.debug(
        'Sample %s matches rSTs: %s (best match: %d/%d = %.1f%%)',
        sample.name,
        sample.rmlst.matches['rSTs'],
        matches[0]['matches'],
        matches[0]['total'],
        matches[0]['percent']
    )

    return sample


def _find_perfect_matches(
    *,  # Enforce keyword arguments
    cursor: sqlite3.Cursor,
    sample: CustomBox,
    logger: logging.Logger
) -> List[Tuple]:
    """
    Find perfect matches for the sample alleles.

    Args:
        cursor: SQLite cursor object
        sample: Sample metadata object
        db_columns: List of database column names
        logger: Logger object

    Returns:
        List[Tuple]: List of perfect match rows
    """
    logger.debug("Finding perfect matches...")

    # Build query conditions
    conditions = []
    for locus, alleles in sample.rmlst.allele_calls.items():
        if len(alleles) == 1:
            conditions.append(
                f"({locus} = '{alleles[0]}' OR {locus} = 'N')"
            )
        else:
            conditions.append(f"{locus} = 'N'")

    query = f"""
    SELECT *
    FROM profiles
    WHERE {' AND '.join(conditions)}
    """

    cursor.execute(query)
    perfect_matches = cursor.fetchall()

    if perfect_matches:
        logger.debug("Found perfect matches!")
    return perfect_matches


def _process_perfect_matches(
    *,  # Enforce keyword arguments
    perfect_matches: List[Tuple],
    db_columns: List[str],
    sample: CustomBox,
    logger: logging.Logger
) -> List[Dict]:
    """
    Process perfect matches and create match dictionaries.

    Args:
        perfect_matches: List of perfect match rows
        db_columns: List of database column names
        sample: Sample metadata object
        logger: Logger object

    Returns:
        List[Dict]: List of match dictionaries
    """
    logger.debug("Processing perfect matches...")
    # Create a list to store match dictionaries
    matches = []
    for match in perfect_matches:
        profile_dict = dict(zip(db_columns, match))
        matches.append(
            {
                'rST': profile_dict['rST'],
                'genus': profile_dict['genus'],
                'species': profile_dict['species'],
                'subspecies': profile_dict.get('subspecies', ''),
                'lineage': profile_dict.get('lineage', ''),
                'sublineage': profile_dict.get('sublineage', ''),
                'other_designation': profile_dict.get('other_designation', ''),
                'notes': profile_dict.get('notes', ''),
                'matches': len(sample.rmlst.allele_calls),
                'total': len(sample.rmlst.allele_calls),
                'percent': 100.0,
                'alleles': {
                    col: (val, sample.rmlst.allele_calls.get(col, []))
                    for col, val in zip(db_columns, match)
                }
            }
        )
    return matches


def _find_best_partial_matches(
    *,  # Enforce keyword arguments
    cursor: sqlite3.Cursor,
    sample: CustomBox,
    db_columns: List[str],
    logger: logging.Logger
) -> List[Dict]:
    """
    Find best partial matches for the sample alleles.

    Args:
        cursor: SQLite cursor object
        sample: Sample metadata object
        db_columns: List of database column names
        logger: Logger object

    Returns:
        List[Dict]: List of best partial match dictionaries
    """
    logger.debug("No perfect matches, finding best partial matches...")
    cursor.execute("SELECT * FROM profiles")
    profiles = cursor.fetchall()

    best_count = 0
    matches = []

    for profile in profiles:
        match_count = 0
        profile_dict = dict(zip(db_columns, profile))
        allele_mapping = {}

        for locus, alleles in sample.rmlst.allele_calls.items():
            db_value = profile_dict[locus]
            allele_mapping[locus] = (db_value, alleles)
            if db_value == 'N' or any(
                str(allele) == str(db_value) for allele in alleles
            ):
                match_count += 1

        if match_count >= best_count:
            if match_count > best_count:
                matches = []  # Clear previous
                best_count = match_count
            matches.append({
                'rST': profile_dict['rST'],
                'genus': profile_dict['genus'],
                'species': profile_dict['species'],
                'subspecies': profile_dict.get('subspecies', ''),
                'lineage': profile_dict.get('lineage', ''),
                'sublineage': profile_dict.get('sublineage', ''),
                'other_designation': profile_dict.get('other_designation', ''),
                'notes': profile_dict.get('notes', ''),
                'matches': match_count,
                'total': len(sample.rmlst.allele_calls),
                'percent': (
                    match_count / len(sample.rmlst.allele_calls)
                ) * 100,
                'alleles': allele_mapping
            })
    return matches


def _write_matching_profiles(
    *,
    matches: List[Dict[str, Any]],
    bact_columns: List[str],
    report: Any,
    sample: CustomBox,
    logger: logging.Logger
) -> None:
    """
    Write matching profiles to the report file.

    Args:
        matches: List of matching profiles
        bact_columns: List of bacterial columns
        report: Report file handle
        sample: Sample metadata object
        logger: Logger object
    """
    for match in matches:
        row = [
            sample.name,
            str(sample.general.reference_genus),  # Genus
            match['genus'],
            match['species'],
            match.get('subspecies', ''),
            match.get('lineage', ''),
            match.get('sublineage', ''),
            match.get('other_designation', ''),
            match.get('notes', ''),
            match['rST'],
            match['matches']
        ]
        for col in bact_columns:
            row.append(match['alleles'][col][0])
        row_str = '\t'.join(map(str, row)) + '\n'
        logger.debug("Writing row: %s", row_str)
        report.write(row_str)


def _format_allele_display(
    *,  # Enforce keyword arguments
    observed: list,
    expected: str
) -> str:
    """
    Format allele display based on match type

    Args:
        observed (list): List of observed alleles
        expected (str): Expected allele

    Returns:
        str: Formatted allele display

    Cases:
    - Perfect match: "10"
    - Multiple alleles: "10 692 (N)"
    - Missing allele: "NA (45)"
    """
    if not observed:  # Missing allele
        return f"NA ({expected})"
    elif len(observed) > 1:  # Multiple alleles
        return f"{' '.join(map(str, observed))} (N)"
    elif str(observed[0]) != str(expected) and expected != 'N':  # Mismatch
        return f"{expected} ({observed[0]})"
    else:  # Perfect match or N
        return str(expected)
