"""
Unit tests for contamination detection functions in the Teacup COWBAT pipeline
"""

# Standard imports
import logging
import os
from unittest.mock import (
    mock_open,
    patch
)

# Third-party imports
from olctools.accessoryFunctions.metadata import CustomBox
import pandas as pd
import pytest


# Local imports
from cowbat.contamination_detection import (
    contamination_finder,
    run_confindr,
    _prepare_confindr_database,
    _remove_incompatible_confindr_screen_cache,
    load_confindr_report,
    process_confindr_results,
    get_confindr_value,
    write_pipeline_report
)


class TestContaminationDetection:
    """
    Unit tests for Teacup COWBAT contamination detection functions
    """

    @classmethod
    def setup_class(cls):
        """
        Setup method to initialize any state before tests run.
        """
        cls.log_file = 'tests/testdata/log.txt'
        cls.logger = logging.getLogger()
        cls.logger.setLevel(logging.DEBUG)
        cls.database_path = 'tests/testdata/reference/ConFindr'
        cls.input_path = 'tests/testdata/input'
        cls.report_path = 'tests/testdata/report'
        cls.threads = 4
        cls.metadata = [
            CustomBox({
                'name': 'sample1',
                'general': {
                    'output_directory': 'tests/testdata/output',
                    'log_out': 'sample1_log_out.txt',
                    'log_err': 'sample1_log_err.txt'
                }
            })
        ]

    @patch('os.makedirs')
    @patch('os.path.isfile')
    @patch('cowbat.contamination_detection.run_confindr')
    @patch('cowbat.contamination_detection.load_confindr_report')
    @patch('cowbat.contamination_detection.process_confindr_results')
    @patch('cowbat.contamination_detection.write_pipeline_report')
    def test_contamination_finder(
        self, mock_write_report, mock_process_results, mock_load_report,
        mock_run_confindr, mock_isfile, mock_makedirs
    ):
        """
        Test the contamination_finder function.
        """
        # Set up mocks
        mock_isfile.return_value = False
        mock_load_report.return_value = {'sample1': {
            'Genus': 'TestGenus',
            'NumContamSNVs': 5,
            'ContamStatus': 'True',
            'PercentContam': 10.5,
            'PercentContamStandardDeviation': 1.2
        }}
        mock_process_results.return_value = self.metadata

        # Run the function
        result = contamination_finder(
            database_path=self.database_path,
            input_path=self.input_path,
            log_file=self.log_file,
            logger=self.logger,
            metadata=self.metadata,
            report_path=self.report_path,
            threads=self.threads
        )

        # Verify the calls
        mock_makedirs.assert_called_once_with(self.report_path, exist_ok=True)
        mock_run_confindr.assert_called_once_with(
            database_path=self.database_path,
            debug=False,
            log_file=self.log_file,
            logger=self.logger,
            input_path=self.input_path,
            reportpath=self.report_path,
            threads=self.threads,
        )
        mock_load_report.assert_called_once()
        mock_process_results.assert_called_once()
        mock_write_report.assert_called_once()
        assert result == self.metadata

    @patch('os.makedirs')
    @patch('cowbat.contamination_detection.run_subprocess')
    @patch('cowbat.contamination_detection.write_to_log_file')
    @patch('os.path.isfile', return_value=True)
    @patch(
        'cowbat.contamination_detection._prepare_confindr_database',
        return_value='tests/testdata/reference/ConFindr/.confindr'
    )
    def test_run_confindr(
        self, mock_prepare_database, mock_isfile, mock_write_to_log,
        mock_run_subprocess, _
    ):
        """
        Test the run_confindr function.
        """
        mock_run_subprocess.return_value = ('output', 'error')

        # Test with debug=False
        run_confindr(
            database_path=self.database_path,
            debug=False,
            log_file=self.log_file,
            input_path=self.input_path,
            logger=self.logger,
            reportpath=self.report_path,
            threads=self.threads
        )

        expected_cmd = (
            f'confindr.py -i {self.input_path} -o '
            f'{os.path.join(self.input_path, "confindr")} '
            f'-t {self.threads} --rmlst -d '
            'tests/testdata/reference/ConFindr/.confindr'
        )
        mock_run_subprocess.assert_called_once_with(command=expected_cmd)
        mock_prepare_database.assert_called_once_with(
            database_path=self.database_path
        )
        assert mock_write_to_log.call_count == 2
        mock_isfile.assert_called_with(
            os.path.join(self.input_path, 'confindr', 'confindr_report.csv')
        )

        # Test with debug=True
        mock_run_subprocess.reset_mock()
        mock_write_to_log.reset_mock()

        run_confindr(
            database_path=self.database_path,
            debug=True,
            log_file=self.log_file,
            input_path=self.input_path,
            logger=self.logger,
            reportpath=self.report_path,
            threads=self.threads
        )

        expected_cmd_debug = expected_cmd + ' -k'
        mock_run_subprocess.assert_called_once_with(
            command=expected_cmd_debug
        )
        assert mock_write_to_log.call_count == 2

    @patch('os.makedirs')
    @patch('cowbat.contamination_detection.run_subprocess')
    @patch('cowbat.contamination_detection.write_to_log_file')
    @patch('os.path.isfile', return_value=False)
    @patch(
        'cowbat.contamination_detection._prepare_confindr_database',
        return_value='tests/testdata/reference/ConFindr/.confindr'
    )
    def test_run_confindr_requires_report(
        self, _, __, mock_write_to_log, mock_run_subprocess, ___
    ):
        """A zero-exit ConFindr run must still produce its expected report."""
        mock_run_subprocess.return_value = ('output', 'error')

        with pytest.raises(FileNotFoundError, match='without creating its report'):
            run_confindr(
                database_path=self.database_path,
                debug=False,
                log_file=self.log_file,
                input_path=self.input_path,
                logger=self.logger,
                reportpath=self.report_path,
                threads=self.threads
            )

        mock_run_subprocess.assert_called_once()
        assert mock_write_to_log.call_count == 2

    def test_prepare_confindr_database_creates_compatibility_links(
        self, tmp_path
    ):
        """ConFindr receives its expected names without copying databases."""
        source_files = {
            'ConFindr/Escherichia_db_cgderived.fasta':
                'Escherichia_db_cgderived.fasta',
            'ConFindr/Listeria_db_cgderived.fasta':
                'Listeria_db_cgderived.fasta',
            'ConFindr/Salmonella_db_cgderived.fasta':
                'Salmonella_db_cgderived.fasta',
            'ConFindr/refseq.msh': 'refseq.msh',
            'rMLST/rMLST_combined.fasta': 'rMLST_combined.fasta',
        }
        for relative_source, _ in source_files.items():
            source_path = tmp_path / relative_source
            source_path.parent.mkdir(parents=True, exist_ok=True)
            source_path.write_text('test data')

        confindr_database_path = _prepare_confindr_database(
            database_path=str(tmp_path)
        )

        for relative_source, link_name in source_files.items():
            link_path = os.path.join(confindr_database_path, link_name)
            assert os.path.islink(link_path)
            assert os.path.realpath(link_path) == os.path.realpath(
                tmp_path / relative_source
            )

    def test_remove_incompatible_confindr_screen_cache(self, tmp_path):
        """Discard cached Mash rows with IDs that break ConFindr parsing."""
        output_path = tmp_path / 'confindr'
        sample_path = output_path / 'sample'
        sample_path.mkdir(parents=True)
        invalid_screen = sample_path / 'invalid_screen.tab'
        valid_screen = sample_path / 'valid_screen.tab'
        invalid_screen.write_text(
            '0.9\t100/1000\t20\t0\tGCF_000001.fna.gz\n',
            encoding='utf-8',
        )
        valid_screen.write_text(
            '0.9\t100/1000\t20\t0\t/path/to/genus/GCF_000001.fna.gz\n',
            encoding='utf-8',
        )

        _remove_incompatible_confindr_screen_cache(
            output_path=str(output_path),
            logger=self.logger,
        )

        assert not invalid_screen.exists()
        assert valid_screen.exists()

    @patch('pandas.read_csv')
    def test_load_confindr_report(self, mock_read_csv):
        """
        Test the load_confindr_report function.
        """
        mock_df = pd.DataFrame({
            'sample1': {
                'Genus': 'TestGenus',
                'NumContamSNVs': 5
            }
        })
        mock_read_csv.return_value = mock_df

        result = load_confindr_report(
            confindr_report='fake_report.csv'
        )

        mock_read_csv.assert_called_once_with('fake_report.csv', index_col=0)
        assert isinstance(result, dict)

    def test_process_confindr_results(self):
        """
        Test the process_confindr_results function.
        """
        confindr_results = {
            'sample1': {
                'Genus': 'TestGenus',
                'NumContamSNVs': 5,
                'ContamStatus': 'True',
                'PercentContam': 10.5,
                'PercentContamStandardDeviation': 1.2
            }
        }

        result = process_confindr_results(
            confindr_results=confindr_results,
            logger=self.logger,
            metadata=self.metadata
        )

        assert result[0].confindr.genus == 'TestGenus'
        assert result[0].confindr.num_contaminated_snvs == 5
        assert result[0].confindr.contamination_status == 'Contaminated'
        assert result[0].confindr.percent_contamination == 10.5
        assert result[0].confindr.percent_contamination_std == 1.2

        # Test with empty metadata
        result = process_confindr_results(
            confindr_results=confindr_results,
            logger=self.logger,
            metadata=[]
        )
        assert result == []

        # Test with empty results
        result = process_confindr_results(
            confindr_results={},
            logger=self.logger,
            metadata=self.metadata
        )
        assert result is self.metadata

    def test_process_confindr_boolean_status_and_processing_error(self):
        """Normalize boolean statuses and preserve failed analyses."""
        metadata = [
            CustomBox({'name': 'clean'}),
            CustomBox({'name': 'failed'}),
        ]
        confindr_results = {
            'clean': {
                'Genus': 'Citrobacter',
                'NumContamSNVs': 0,
                'ContamStatus': False,
                'PercentContam': 0,
                'PercentContamStandardDeviation': 0,
            },
            'failed': {
                'Genus': 'Error processing sample',
                'NumContamSNVs': 0,
                'ContamStatus': False,
                'PercentContam': 0,
                'PercentContamStandardDeviation': 0,
            },
        }

        process_confindr_results(
            confindr_results=confindr_results,
            logger=self.logger,
            metadata=metadata,
        )

        assert metadata[0].confindr.contamination_status == 'Clean'
        assert metadata[0].confindr.num_contaminated_snvs == 0
        assert metadata[1].confindr.contamination_status == 'Error'
        assert metadata[1].confindr.num_contaminated_snvs == 'ND'
        assert metadata[1].confindr.percent_contamination == 'ND'
        assert metadata[1].confindr.percent_contamination_std == 'ND'

    def test_get_confindr_value(self):
        """
        Test the get_confindr_value function.
        """
        result_line = {
            'ValidKey': 'ValidValue',
            'NumericKey': 42,
            'NanKey': float('nan')
        }

        # Test valid key
        assert get_confindr_value(
            result_line=result_line,
            key='ValidKey',
            default='default'
        ) == 'ValidValue'

        # Test numeric key
        assert get_confindr_value(
            result_line=result_line,
            key='NumericKey',
            default=0
        ) == 42

        # Test nan value
        assert get_confindr_value(
            result_line=result_line,
            key='NanKey',
            default=0
        ) == 0

        # Test missing key
        assert get_confindr_value(
            result_line=result_line,
            key='MissingKey',
            default='NotFound'
        ) == 'NotFound'

    @patch('builtins.open', new_callable=mock_open)
    def test_write_pipeline_report(self, mock_open_fix):
        """
        Test the write_pipeline_report function.
        """
        # Set up test data
        metadata = [
            CustomBox({
                'name': 'sample1',
                'confindr': CustomBox({
                    'genus': 'TestGenus',
                    'num_contaminated_snvs': 5,
                    'contamination_status': 'Contaminated',
                    'percent_contamination': 10.5,
                    'percent_contamination_std': 1.2
                })
            })
        ]

        # Call the function
        write_pipeline_report(
            metadata=metadata,
            pipeline_report='test_report.tsv'
        )

        # Check if the file was opened correctly
        mock_open_fix.assert_called_once_with(
            'test_report.tsv', 'w', encoding='utf-8'
        )

        # Check if the correct data was written
        handle = mock_open_fix()
        expected_data = (
            'Strain\tGenus\tNumContamSNVs\tContamStatus\tPercentContam\t'
            'PercentContamSTD\n'
            'sample1\tTestGenus\t5\tContaminated\t10.5\t1.2\n'
        )
        handle.write.assert_called_once_with(expected_data)
