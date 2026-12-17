"""Unit tests for genus-specific MLST SQLite helpers."""

# Standard library imports
import logging
import sqlite3
from unittest.mock import patch

# Third-party imports
from olctools.accessoryFunctions.metadata import CustomBox
import pytest

# Local imports
from cowbat.mlst_sqlite import (
    create_mlst_sqlite_database,
    ensure_mlst_sqlite_database,
    format_allele_display,
    get_profile_columns,
    get_locus_columns,
    get_mlst_profiles,
    identify_sequence_type_column,
)


def test_create_database_normalizes_sequence_type_column(tmp_path):
    """Create a queryable SQLite profile database with an ST column."""
    profile = tmp_path / 'profiles.tsv'
    profile.write_text(
        'Sequence Type\tabc\tdef\tspecies\n'
        '7\t1\t2\tEscherichia\n'
    )
    database = tmp_path / 'MLST' / 'Escherichia' / 'mlst.sqlite'

    create_mlst_sqlite_database(
        database_path=str(database),
        logger=logging.getLogger('mlst-sqlite'),
        profile_path=str(profile),
    )

    with sqlite3.connect(database) as connection:
        columns = [row[1] for row in connection.execute(
            'PRAGMA table_info(profiles)'
        )]
        row = connection.execute(
            'SELECT ST, abc, def FROM profiles'
        ).fetchone()

    assert columns == ['ST', 'abc', 'def', 'species']
    assert row == ('7', '1', '2')


def test_profile_helpers_reject_ambiguous_sequence_type_columns():
    """Reject ambiguous schemas and identify locus columns correctly."""
    with pytest.raises(ValueError, match='multiple'):
        identify_sequence_type_column(columns=['ST', 'SequenceType'])
    assert get_locus_columns(
        profile_columns=['ST', 'abc', 'species', 'clonal_complex']
    ) == ['abc']


def test_sequence_type_column_normalization_and_missing_column():
    """Preserve a case/whitespace variant and reject unsupported schemas."""
    assert identify_sequence_type_column(columns=[' locus ', ' sequence type ']) \
        == ' sequence type '
    with pytest.raises(ValueError, match='does not contain'):
        identify_sequence_type_column(columns=['abc', 'def'])


def test_ensure_database_validates_profile_and_refreshes_stale_file(tmp_path):
    """Raise for missing profiles and recreate stale databases."""
    profile = tmp_path / 'profiles.tsv'
    profile.write_text('ST\tabc\n1\t2\n')
    with pytest.raises(FileNotFoundError):
        ensure_mlst_sqlite_database(
            genus_database_path=str(tmp_path),
            logger=logging.getLogger('mlst-sqlite'),
            profile_path=str(tmp_path / 'missing.tsv'),
        )

    database = tmp_path / 'mlst.sqlite'
    database.write_text('old')
    with patch('cowbat.mlst_sqlite.create_mlst_sqlite_database') as create:
        with patch('cowbat.mlst_sqlite.os.path.getmtime',
                   side_effect=[20, 10]):
            result = ensure_mlst_sqlite_database(
                genus_database_path=str(tmp_path),
                logger=logging.getLogger('mlst-sqlite'),
                profile_path=str(profile),
            )

    assert result == str(database)
    create.assert_called_once()


def test_profile_columns_reject_empty_schema():
    """Reject a connection without a usable profiles table."""
    connection = sqlite3.connect(':memory:')
    with pytest.raises(ValueError, match='does not exist'):
        get_profile_columns(connection=connection)
    connection.close()


def test_get_mlst_profiles_writes_exact_and_partial_matches(tmp_path):
    """Return exact matches and tied partial matches with report rows."""
    connection = sqlite3.connect(':memory:')
    connection.execute(
        'CREATE TABLE profiles '
        '(ST TEXT, abc TEXT, def TEXT, species TEXT)'
    )
    connection.executemany(
        'INSERT INTO profiles VALUES (?, ?, ?, ?)',
        [('7', '1', '2', 'coli'), ('8', '1', '3', 'coli')],
    )
    sample = CustomBox({
        'name': 'sample1',
        'general': CustomBox(reference_genus='Escherichia'),
        'mlst': CustomBox(
            allele_calls={'abc': ['1'], 'def': ['2']},
            database_genus='Escherichia',
        ),
    })
    report = tmp_path / 'mlst.tsv'

    result = get_mlst_profiles(
        connection=connection,
        logger=logging.getLogger('mlst-sqlite'),
        report=str(report),
        sample=sample,
    )

    assert result is sample
    assert sample.mlst.matches['sequence_types'] == ['7']
    assert sample.mlst.matches['match_details'][0]['exact'] is True
    assert report.read_text().splitlines()[1].split('\t')[3] == '7'

    sample.mlst.allele_calls = {'abc': ['1'], 'def': ['4']}
    partial_report = tmp_path / 'partial.tsv'
    get_mlst_profiles(
        connection=connection,
        logger=logging.getLogger('mlst-sqlite'),
        report=str(partial_report),
        sample=sample,
    )
    assert sample.mlst.matches['sequence_types'] == ['7', '8']
    assert len(partial_report.read_text().splitlines()) == 3
    connection.close()


def test_format_allele_display_handles_missing_mismatch_and_ambiguity():
    """Render MLST allele calls in the human-readable report format."""
    assert format_allele_display(expected='2', observed=[]) == 'NA (expected 2)'
    assert format_allele_display(expected='2', observed=['3']) == '3 (expected 2)'
    assert format_allele_display(expected='2', observed=['2', '3']) == (
        '2 3 (expected 2)'
    )


def test_get_mlst_profiles_writes_no_match_row(tmp_path):
    """Write an explicit NA row when no called allele matches a profile."""
    connection = sqlite3.connect(':memory:')
    connection.execute('CREATE TABLE profiles (ST TEXT, abc TEXT)')
    connection.execute('INSERT INTO profiles VALUES (?, ?)', ('7', '1'))
    sample = CustomBox({
        'name': 'sample1',
        'general': CustomBox(reference_genus='Escherichia'),
        'mlst': CustomBox(
            allele_calls={'abc': ['2', '3']}, database_genus='Escherichia'
        ),
    })
    report = tmp_path / 'no-match.tsv'

    get_mlst_profiles(
        connection=connection,
        logger=logging.getLogger('mlst-sqlite'),
        report=str(report),
        sample=sample,
    )

    assert sample.mlst.matches['sequence_types'] == []
    assert report.read_text().splitlines()[1].split('\t')[3] == 'NA'
    connection.close()


def test_get_mlst_profiles_rejects_empty_profiles_table():
    """Reject a valid schema with no profile rows."""
    connection = sqlite3.connect(':memory:')
    connection.execute('CREATE TABLE profiles (ST TEXT, abc TEXT)')
    sample = CustomBox({
        'name': 'sample1',
        'mlst': CustomBox(allele_calls={'abc': ['1']}),
    })
    with pytest.raises(ValueError, match='no profile rows'):
        get_mlst_profiles(
            connection=connection,
            logger=logging.getLogger('mlst-sqlite'),
            report='report.tsv',
            sample=sample,
        )
    connection.close()
