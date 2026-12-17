"""
Unit tests for MetaPhlAn analysis functions in the Teacup COWBAT pipeline.
"""

# Standard imports
import logging
import os
import pytest
from unittest.mock import patch

# Third-party imports
from olctools.accessoryFunctions.metadata import CustomBox

# Local imports
from cowbat.metaphlan import (
    run_metaphlan_analyses,
    _set_metadata_attributes,
    _set_metaphlan_command
)


class TestMetaPhlAn:
    """
    Unit tests for Teacup COWBAT MetaPhlAn functions.
    """

    @classmethod
    def setup_class(cls):
        """
        Setup method to initialize any state before tests run.
        """
        cls.log_file = 'tests/testdata/log.txt'
        cls.logger = logging.getLogger()
        cls.logger.setLevel(logging.DEBUG)
        cls.error_logger = logging.getLogger('error_logger')
        cls.error_logger.setLevel(logging.ERROR)
        cls.file_format = 'fastq'
        cls.report_path = 'tests/testdata/report'
        cls.sequence_path = 'tests/testdata/sequences'
        cls.threads = 4
        cls.metadata = [
            CustomBox({
                'name': 'sample1',
                'general': {
                    'best_assembly_file': 'tests/testdata/sample1_assembly.fa',
                    'trimmed_corrected_fastq_files': [
                        'tests/testdata/sample1_R1.fastq.gz',
                        'tests/testdata/sample1_R2.fastq.gz'
                    ],
                    'output_directory': 'tests/testdata/output'
                },
                'commands': {},
                'metaphlan': CustomBox()
            })
        ]

    @patch('cowbat.metaphlan.write_metadata_to_file')
    @patch('cowbat.metaphlan.write_to_log_files')
    @patch('cowbat.metaphlan.run_subprocess')
    @patch('cowbat.metaphlan.os.path.isfile')
    @patch('cowbat.metaphlan.os.makedirs')
    def test_run_metaphlan_analyses(
        self,
        mock_makedirs,
        mock_isfile,
        mock_run_subprocess,
        mock_write_log_files,
        mock_write_metadata_to_file
    ):
        """
        Test run_metaphlan_analyses function.
        """
        # Setup mocks
        mock_makedirs.return_value = None

        # First run, then existing report
        mock_isfile.side_effect = [False, False, False, True]
        mock_run_subprocess.return_value = ('stdout', 'stderr')

        # Call the function
        result = run_metaphlan_analyses(
            error_logger=self.error_logger,
            file_format=self.file_format,
            log_file=self.log_file,
            logger=self.logger,
            metadata=self.metadata,
            report_path=self.report_path,
            sequence_path=self.sequence_path,
            threads=self.threads
        )

        # Assertions for the first sample
        sample = result[0]
        expected_report_dir = 'tests/testdata/output/metaphlan_fastq'
        expected_report = f'{expected_report_dir}/sample1.fastq.metaphlan.txt'
        assert sample.metaphlan.fastq.report_dir == expected_report_dir
        assert sample.metaphlan.fastq.report == expected_report
        expected_command = (
            'metaphlan '
            'tests/testdata/sample1_R1.fastq.gz,'
            'tests/testdata/sample1_R2.fastq.gz '
            '--input_type fastq '
            '--mapout '
            'tests/testdata/output/metaphlan_fastq/sample1.fastq.bowtie2.bz2 '
            '--nproc 4 '
            '-o '
            'tests/testdata/output/metaphlan_fastq/sample1.fastq.metaphlan.txt'
        )
        assert sample.commands.metaphlan.fastq == expected_command

        # Verify that run_subprocess was called since report did not exist
        mock_run_subprocess.assert_called_once_with(command=expected_command)
        # Verify that write_to_log_files was called
        mock_write_log_files.assert_called_once()
        # Verify that write_metadata_to_file was called
        mock_write_metadata_to_file.assert_called_once()
        # Verify that makedirs was called
        mock_makedirs.assert_any_call(self.report_path, exist_ok=True)
        mock_makedirs.assert_any_call(expected_report_dir, exist_ok=True)

        # Now simulate that the report already exists
        mock_run_subprocess.reset_mock()
        mock_write_log_files.reset_mock()
        mock_write_metadata_to_file.reset_mock()
        mock_isfile.return_value = True

        # Call the function again
        result = run_metaphlan_analyses(
            error_logger=self.error_logger,
            file_format=self.file_format,
            log_file=self.log_file,
            logger=self.logger,
            metadata=self.metadata,
            report_path=self.report_path,
            sequence_path=self.sequence_path,
            threads=self.threads
        )

        # Ensure run_subprocess was not called since report exists
        mock_run_subprocess.assert_not_called()
        mock_write_log_files.assert_not_called()
        mock_write_metadata_to_file.assert_called_once()

    @patch('cowbat.metaphlan.os.makedirs')
    def test_set_metadata_attributes(self, mock_makedirs):
        """
        Test _set_metadata_attributes function.
        """
        mock_makedirs.return_value = None

        sample = self.metadata[0]

        result = _set_metadata_attributes(
            file_format=self.file_format,
            sequence_path=self.sequence_path,
            sample=sample
        )

        expected_report_dir = os.path.join(
            sample.general.output_directory, f'metaphlan_{self.file_format}'
        )
        expected_report = os.path.join(
            expected_report_dir, f'{sample.name}.{self.file_format}.metaphlan.txt'
        )
        expected_bowtie2out = os.path.join(
            expected_report_dir, f'{sample.name}.{self.file_format}.bowtie2.bz2'
        )

        assert result.metaphlan.fastq.report_dir == expected_report_dir
        assert result.metaphlan.fastq.report == expected_report
        assert result.metaphlan.fastq.bowtie2out == expected_bowtie2out

        # Verify that os.makedirs was called
        mock_makedirs.assert_called_once_with(expected_report_dir, exist_ok=True)

    @patch('cowbat.metaphlan.os.path.isfile')
    def test_set_metaphlan_command_bowtie2out_exists(self, mock_isfile):
        """
        Test _set_metaphlan_command when bowtie2 output exists.
        """
        mock_isfile.return_value = True
        sample = self.metadata[0]
        sample.metaphlan.fastq.bowtie2out = 'tests/testdata/output/metaphlan_fastq/sample1.fastq.bowtie2.bz2'
        sample.metaphlan.fastq.report = 'tests/testdata/output/metaphlan_fastq/sample1.fastq.metaphlan.txt'

        result = _set_metaphlan_command(
            file_format=self.file_format,
            sample=sample,
            threads=self.threads
        )

        expected_command = (
            'metaphlan tests/testdata/output/metaphlan_fastq/sample1.fastq.bowtie2.bz2 '
            '--nproc 4 --input_type mapout '
            f'-o tests/testdata/output/metaphlan_fastq/sample1.fastq.metaphlan.txt'
        )
        assert result.commands.metaphlan.fastq == expected_command

    @patch('cowbat.metaphlan.os.path.isfile')
    def test_set_metaphlan_command_fastq(self, mock_isfile):
        """
        Test _set_metaphlan_command function for fastq format when bowtie2 output does not exist.
        """
        mock_isfile.return_value = False
        sample = self.metadata[0]
        sample.general.trimmed_corrected_fastq_files = [
            'tests/testdata/sample1_R1.fastq.gz',
            'tests/testdata/sample1_R2.fastq.gz'
        ]
        sample.metaphlan.fastq.bowtie2out = 'tests/testdata/output/metaphlan_fastq/sample1.fastq.bowtie2.bz2'
        sample.metaphlan.fastq.report = 'tests/testdata/output/metaphlan_fastq/sample1.fastq.metaphlan.txt'

        result = _set_metaphlan_command(
            file_format=self.file_format,
            sample=sample,
            threads=self.threads
        )

        expected_command = (
            'metaphlan tests/testdata/sample1_R1.fastq.gz,tests/testdata/sample1_R2.fastq.gz '
            '--input_type fastq '
            '--mapout tests/testdata/output/metaphlan_fastq/sample1.fastq.bowtie2.bz2 '
            '--nproc 4 '
            f'-o tests/testdata/output/metaphlan_fastq/sample1.fastq.metaphlan.txt'
        )
        assert result.commands.metaphlan.fastq == expected_command

    def test_set_metaphlan_command_invalid_format(self):
        """
        Test _set_metaphlan_command function with invalid file format.
        """
        sample = self.metadata[0]
        with patch('cowbat.metaphlan.os.path.isfile', return_value=False):
            with pytest.raises(
                ValueError, match='Invalid format: invalid_format'
            ):
                _set_metaphlan_command(
                    file_format='invalid_format',
                    sample=sample,
                    threads=self.threads
                )
