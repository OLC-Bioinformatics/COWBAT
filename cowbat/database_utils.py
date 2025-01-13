#!/usr/bin/env python3

"""
Collection of functions for SQLite database creation and management.
"""

# Standard library imports
import logging
import sqlite3
from typing import List

# Third party imports
import pandas as pd

__author__ = 'adamkoziol'


def create_sqlite_database(
    *,  # Enforce keyword arguments
    database_path: str,
    logger: logging.Logger,
    profile_path: str,
) -> None:
    """
    Ensure SQLite database exists, create if needed.

    Args:
        database_path: Path to SQLite database
        logger: Logger object
        profile_path: Path to rMLST TSV profile file
    """
    logger.info('Creating SQLite database: %s', database_path)

    # Create database connection
    conn = sqlite3.connect(database_path)

    # Read and convert profiles
    profiles = read_profiles(
        logger=logger,
        profile_path=profile_path
    )

    # Create table
    create_profiles_table(
        conn=conn,
        logger=logger,
        profiles=profiles
    )

    # Create indexes
    create_database_indexes(
        conn=conn,
        logger=logger
    )

    conn.close()
    logger.info('Database creation complete')


def read_profiles(
    *,  # Enforce keyword arguments
    logger: logging.Logger,
    profile_path: str
) -> pd.DataFrame:
    """
    Read and convert profiles from TSV file.

    Args:
        logger: Logger object
        profile_path: Path to rMLST TSV profile file

    Returns:
        pd.DataFrame: DataFrame containing profile data
    """
    logger.debug('Reading profiles from TSV')
    profiles = pd.read_csv(
        profile_path,
        sep='\t'
    )
    return profiles


def create_profiles_table(
    *,  # Enforce keyword arguments
    conn: sqlite3.Connection,
    logger: logging.Logger,
    profiles: pd.DataFrame
) -> None:
    """
    Create profiles table in SQLite database.

    Args:
        conn: SQLite database connection
        logger: Logger object
        profiles: DataFrame containing profile data
    """
    logger.debug('Creating profiles table')
    profiles.to_sql(
        'profiles',
        conn,
        if_exists='replace',
        index=False
    )


def create_database_indexes(
    *,  # Enforce keyword arguments
    conn: sqlite3.Connection,
    logger: logging.Logger
) -> None:
    """Create indexes in SQLite database.

    Args:
        conn: SQLite database connection
        logger: Logger object
    """
    logger.debug('Creating database indexes')
    conn.execute('CREATE INDEX idx_rst ON profiles(rST)')
    conn.execute('CREATE INDEX idx_species ON profiles(species)')


def get_db_columns(cursor: sqlite3.Cursor) -> List[str]:
    """
    Get column names from the SQLite database.

    Args:
        cursor: SQLite database cursor

    Returns:
        List of column names
    """
    cursor.execute("PRAGMA table_info(profiles)")
    columns_info = cursor.fetchall()
    columns = [col[1] for col in columns_info]
    return columns


def define_output_columns(
    *,  # Enforce keyword arguments
    db_columns: List[str]
) -> List[str]:
    """
    Define the output column order.

    Args:
        db_columns: List of database column names

    Returns:
        List[str]: List of output column names
    """
    output_columns = [
        'Strain', 'Genus', 'rMLST_genus', 'species', 'subspecies', 'lineage',
        'sublineage', 'other_designation', 'notes', 'SequenceType', 'Matches'
    ]
    bact_columns = [col for col in db_columns if col.startswith('BACT')]
    output_columns.extend(bact_columns)
    return output_columns
