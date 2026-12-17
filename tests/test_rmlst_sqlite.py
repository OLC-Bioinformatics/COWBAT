"""
Unit tests for rMLST SQLite functions in the Teacup COWBAT pipeline
"""

# Standard imports
import logging
import os
from unittest.mock import (
    MagicMock,
    patch,
    mock_open
)

# Third-party imports
from olctools.accessoryFunctions.metadata import CustomBox

# Local imports
from cowbat.rmlst_sqlite import (
    _find_best_partial_matches,
    _find_perfect_matches,
    _format_allele_display,
    _get_rmlst_profiles,
    _process_perfect_matches,
    _sqlite_database,
    _write_matching_profiles
)


class TestSQLite:
    """
    Unit tests for Teacup COWBAT rMLST SQLite functions
    """

    @classmethod
    def setup_class(cls):
        """
        Setup method to initialize any state before tests run.
        """
        cls.logger = logging.getLogger()
        cls.reference_file_path = 'tests/testdata/reference'
        cls.conn = MagicMock()
        cls.cursor = cls.conn.cursor()
        cls.sample = CustomBox({
            'name': 'sample1',
            'general': {
                'output_directory': 'tests/testdata/output',
                'trimmed_corrected_fastq_files': [
                    'tests/testdata/sample1.fastq'
                ],
                'reference_genus': 'test_genus'
            },
            'commands': {},
            'rmlst': CustomBox({
                'allele_calls': {
                    'BACT1': ['allele1'],
                    'BACT2': ['allele2']
                }
            })
        })

    @patch('os.path.isfile')
    @patch('cowbat.rmlst_sqlite.create_sqlite_database')
    @patch(
        'builtins.open',
        new_callable=mock_open,
        read_data='rST,genus,species,BACT1,BACT2\n1,genus1,species1,allele1,'
        'allele2\n'
    )
    @patch('sqlite3.connect')
    def test_sqlite_database(
        self,
        mock_connect,
        _,
        mock_create_db,
        mock_isfile
    ):
        """
        Test the _sqlite_database function.
        """
        mock_isfile.return_value = False
        mock_conn = MagicMock()
        mock_connect.return_value = mock_conn
        mock_conn.cursor.return_value = self.cursor

        sqlite_db, profile_path = _sqlite_database(
            logger=self.logger,
            reference_file_path=self.reference_file_path
        )

        mock_isfile.assert_called_once_with(
            os.path.join(
                self.reference_file_path, 'rmlst', 'rmlst.sqlite'
            )
        )
        mock_create_db.assert_called_once_with(
            database_path=os.path.join(
                self.reference_file_path, 'rmlst', 'rmlst.sqlite'),
            logger=self.logger,
            profile_path=os.path.join(
                self.reference_file_path, 'rmlst', 'profile.txt'
            )
        )

        assert sqlite_db == os.path.join(
            self.reference_file_path, 'rmlst', 'rmlst.sqlite'
        )
        assert profile_path == os.path.join(
            self.reference_file_path, 'rmlst', 'profile.txt'
        )

    @patch('cowbat.rmlst_sqlite.get_db_columns')
    @patch('cowbat.rmlst_sqlite.define_output_columns')
    @patch('os.path.isfile')
    @patch(
        'builtins.open',
        new_callable=mock_open,
        read_data='rST,genus,species,BACT1,BACT2\n1,genus1,species1,allele1,'
        'allele2\n'
    )
    def test_get_rmlst_profiles(
        self,
        _,
        mock_isfile,
        mock_define_columns,
        mock_get_columns
    ):
        """
        Test the _get_rmlst_profiles function.
        """
        mock_isfile.return_value = False
        mock_get_columns.return_value = [
            'rST', 'genus', 'species', 'BACT1', 'BACT2'
        ]
        mock_define_columns.return_value = [
            'Strain', 'Genus', 'rMLST_genus', 'species', 'BACT1', 'BACT2'
        ]

        # Mock the cursor's fetchall method to return the expected column
        # information
        self.cursor.fetchall.return_value = [
            (0, 'rST', 'TEXT', 0, None, 0),
            (1, 'genus', 'TEXT', 0, None, 0),
            (2, 'species', 'TEXT', 0, None, 0),
            (3, 'BACT1', 'TEXT', 0, None, 0),
            (4, 'BACT2', 'TEXT', 0, None, 0)
        ]

        updated_sample = _get_rmlst_profiles(
            conn=self.conn,
            logger=self.logger,
            report='tests/testdata/report.tsv',
            sample=self.sample
        )

        mock_get_columns.assert_called_once_with(cursor=self.cursor)
        mock_define_columns.assert_called_once_with(
            db_columns=['rST', 'genus', 'species', 'BACT1', 'BACT2']
        )
        assert updated_sample == self.sample

    def test_find_perfect_matches(self):
        """
        Test the _find_perfect_matches function.
        """
        self.cursor.fetchall.return_value = [('match1',)]
        perfect_matches = _find_perfect_matches(
            cursor=self.cursor,
            sample=self.sample,
            logger=self.logger
        )
        assert perfect_matches == [('match1',)]

    def test_process_perfect_matches(self):
        """
        Test the _process_perfect_matches function.
        """
        perfect_matches = [
            ('match1', 'genus1', 'species1', 'allele1', 'allele2')
        ]
        db_columns = ['rST', 'genus', 'species', 'BACT1', 'BACT2']
        matches = _process_perfect_matches(
            perfect_matches=perfect_matches,
            db_columns=db_columns,
            sample=self.sample,
            logger=self.logger
        )
        assert matches[0]['rST'] == 'match1'
        assert matches[0]['genus'] == 'genus1'
        assert matches[0]['species'] == 'species1'
        assert matches[0]['matches'] == 2
        assert matches[0]['total'] == 2
        assert matches[0]['percent'] == 100.0

    def test_find_best_partial_matches(self):
        """
        Test the _find_best_partial_matches function.
        """
        self.cursor.fetchall.return_value = [
            ('match1', 'genus1', 'species1', 'allele1', 'allele2'),
            ('match2', 'genus2', 'species2', 'allele1', 'N')
        ]
        db_columns = ['rST', 'genus', 'species', 'BACT1', 'BACT2']
        matches = _find_best_partial_matches(
            cursor=self.cursor,
            sample=self.sample,
            db_columns=db_columns,
            logger=self.logger
        )
        assert matches[0]['rST'] == 'match1'
        assert matches[0]['genus'] == 'genus1'
        assert matches[0]['species'] == 'species1'
        assert matches[0]['matches'] == 2
        assert matches[0]['total'] == 2
        assert matches[0]['percent'] == 100.0

    @patch('builtins.open', new_callable=mock_open)
    def test_write_matching_profiles(self, mock_open_fix):
        """
        Test the _write_matching_profiles function.
        """
        matches = [{
            'rST': 'match1',
            'genus': 'genus1',
            'species': 'species1',
            'matches': 2,
            'total': 2,
            'percent': 100.0,
            'alleles': {
                'BACT1': ('allele1', ['allele1']),
                'BACT2': ('allele2', ['allele2'])
            }
        }]
        bact_columns = ['BACT1', 'BACT2']
        _write_matching_profiles(
            matches=matches,
            bact_columns=bact_columns,
            report=mock_open_fix(),
            sample=self.sample,
            logger=self.logger
        )
        mock_open_fix().write.assert_any_call(
            'sample1\ttest_genus\tgenus1\tspecies1\t\t\t\t\t\t'
            'match1\t2\tallele1\tallele2\n'
        )

    def test_format_allele_display(self):
        """
        Test the _format_allele_display function.
        """
        assert _format_allele_display(
            observed=['allele1'], expected='allele1'
        ) == 'allele1'
        assert _format_allele_display(
            observed=['allele1'], expected='allele2'
        ) == 'allele2 (allele1)'
        assert _format_allele_display(
            observed=[], expected='allele1'
        ) == 'NA (allele1)'
        assert _format_allele_display(
            observed=['allele1', 'allele2'], expected='N'
        ) == 'allele1 allele2 (N)'
