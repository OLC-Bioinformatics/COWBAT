"""
Unit tests for database utility functions in the Teacup COWBAT pipeline
"""

# Standard imports
import logging
import sqlite3
from unittest.mock import patch, MagicMock

# Third-party imports
import pandas as pd

# Local imports
from cowbat.database_utils import (
    create_sqlite_database,
    read_profiles,
    create_profiles_table,
    create_database_indexes,
    get_db_columns,
    define_output_columns
)


class TestDatabaseUtils:
    """
    Unit tests for Teacup COWBAT database utility functions
    """

    @classmethod
    def setup_class(cls):
        """
        Setup method to initialize any state before tests run.
        """
        cls.logger = logging.getLogger()
        cls.database_path = 'tests/testdata/rmlst.sqlite'
        cls.profile_path = 'tests/testdata/profile.txt'
        cls.conn = sqlite3.connect(':memory:')
        cls.cursor = cls.conn.cursor()
        cls.profiles = pd.DataFrame({
            'rST': [1, 2],
            'species': ['species1', 'species2'],
            'BACT1': ['allele1', 'allele2']
        })

    @patch('cowbat.database_utils.read_profiles')
    @patch('cowbat.database_utils.create_profiles_table')
    @patch('cowbat.database_utils.create_database_indexes')
    @patch('sqlite3.connect')
    def test_create_sqlite_database(
        self,
        mock_connect,
        mock_create_indexes,
        mock_create_table,
        mock_read_profiles
    ):
        """
        Test the create_sqlite_database function.
        """
        mock_connect.return_value = self.conn
        mock_read_profiles.return_value = self.profiles

        create_sqlite_database(
            database_path=self.database_path,
            logger=self.logger,
            profile_path=self.profile_path
        )

        mock_connect.assert_called_once_with(self.database_path)
        mock_read_profiles.assert_called_once_with(
            logger=self.logger,
            profile_path=self.profile_path
        )
        mock_create_table.assert_called_once_with(
            conn=self.conn,
            logger=self.logger,
            profiles=self.profiles
        )
        mock_create_indexes.assert_called_once_with(
            conn=self.conn,
            logger=self.logger
        )

    @patch('pandas.read_csv')
    def test_read_profiles(self, mock_read_csv):
        """
        Test the read_profiles function.
        """
        mock_read_csv.return_value = self.profiles

        profiles = read_profiles(
            logger=self.logger,
            profile_path=self.profile_path
        )

        mock_read_csv.assert_called_once_with(self.profile_path, sep='\t')
        assert profiles.equals(self.profiles)

    def test_create_profiles_table(self):
        """
        Test the create_profiles_table function.
        """
        # Ensure the connection is open
        with sqlite3.connect(':memory:') as conn:
            create_profiles_table(
                conn=conn,
                logger=self.logger,
                profiles=self.profiles
            )

            cursor = conn.cursor()
            cursor.execute("SELECT name FROM sqlite_master WHERE type='table'")
            tables = cursor.fetchall()
            assert ('profiles',) in tables

    def test_create_database_indexes(self):
        """
        Test the create_database_indexes function.
        """
        # Ensure the connection is open
        with sqlite3.connect(':memory:') as conn:
            cursor = conn.cursor()
            cursor.execute("CREATE TABLE profiles (rST INTEGER, species TEXT)")
            create_database_indexes(
                conn=conn,
                logger=self.logger
            )

            cursor.execute("PRAGMA index_list(profiles)")
            indexes = cursor.fetchall()
            assert len(indexes) == 2

    def test_get_db_columns(self):
        """
        Test the get_db_columns function.
        """
        # Ensure the connection is open
        with sqlite3.connect(':memory:') as conn:
            cursor = conn.cursor()
            cursor.execute("CREATE TABLE profiles (rST INTEGER, species TEXT)")
            columns = get_db_columns(cursor=cursor)
            assert columns == ['rST', 'species']

    def test_define_output_columns(self):
        """
        Test the define_output_columns function.
        """
        db_columns = ['rST', 'species', 'BACT1', 'BACT2']
        output_columns = define_output_columns(db_columns=db_columns)
        expected_columns = [
            'Strain', 'Genus', 'rMLST_genus', 'species', 'subspecies', 'lineage',
            'sublineage', 'other_designation', 'notes', 'SequenceType', 'Matches',
            'BACT1', 'BACT2'
        ]
        assert output_columns == expected_columns
