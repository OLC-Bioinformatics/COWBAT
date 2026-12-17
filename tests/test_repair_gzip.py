"""
Unit tests for repairing gzip issues in the Teacup COWBAT pipeline
"""

# Standard imports
from io import StringIO
import logging
from unittest.mock import patch

# Third-party imports
from olctools.accessoryFunctions.metadata import CustomBox
import pytest

# Local imports
from cowbat.repair_gzip import repair_gzip


class TestRepairGzip:
    """
    Unit tests for Teacup COWBAT repair gzip functions
    """
    @classmethod
    def setup_class(cls):
        """
        Setup method to initialize any state before tests run.
        """
        cls.log_file = 'tests/testdata/log.txt'
        cls.logger = logging.getLogger()
        cls.logger.setLevel(logging.DEBUG)
        cls.metadata = [
            CustomBox({
                'name': 'sample1',
                'general': {
                    'trimmed_corrected_fastq_files': [
                        'sample1_R1_trimmed_corrected.fastq.gz',
                        'sample1_R2_trimmed_corrected.fastq.gz'
                    ],
                    'output_directory': 'tests/testdata/output',
                    'log_out': 'sample1_log_out.txt',
                    'log_err': 'sample1_log_err.txt'
                }
            })
        ]

    @pytest.fixture
    def log_capture(self):
        """
        Fixture to capture log output.
        """
        log_stream = StringIO()
        stream_handler = logging.StreamHandler(log_stream)
        stream_handler.setLevel(logging.DEBUG)
        logger = logging.getLogger()
        logger.addHandler(stream_handler)
        yield log_stream
        logger.removeHandler(stream_handler)

    @patch('cowbat.repair_gzip.run_subprocess')
    @patch('cowbat.repair_gzip.write_to_log_file')
    def test_repair_gzip_success(
        self, mock_write_to_log_file, mock_run_subprocess, log_capture
    ):
        """
        Test that repair_gzip successfully processes samples.
        """
        # Mock run_subprocess to simulate successful execution
        mock_run_subprocess.return_value = ('stdout', 'stderr')

        # Call the function
        repair_gzip(
            log_file=self.log_file,
            logger=self.logger,
            metadata=self.metadata
        )

        # Get the log messages
        log_capture.seek(0)
        log_messages = log_capture.getvalue().splitlines()

        # Assertions
        assert 'Fixing BBMap gunzip issue' in log_messages
        assert 'Processing sample: sample1' in log_messages
        assert (
            'Running system call for forward read: gunzip -c '
            'sample1_R1_trimmed_corrected.fastq.gz > '
            'tests/testdata/output/sample1_tmp_R1.fastq && gzip -c '
            'tests/testdata/output/sample1_tmp_R1.fastq > '
            'sample1_R1_trimmed_corrected.fastq.gz && rm '
            'tests/testdata/output/sample1_tmp_R1.fastq'
        ) in log_messages
        assert (
            'Running system call for reverse read: gunzip -c '
            'sample1_R2_trimmed_corrected.fastq.gz > '
            'tests/testdata/output/sample1_tmp_R2.fastq && gzip -c '
            'tests/testdata/output/sample1_tmp_R2.fastq > '
            'sample1_R2_trimmed_corrected.fastq.gz && rm '
            'tests/testdata/output/sample1_tmp_R2.fastq'
        ) in log_messages
        assert 'Fixing BBMap gunzip issue complete!' in log_messages
        mock_write_to_log_file.assert_called()
        mock_run_subprocess.assert_called()

    @patch('cowbat.repair_gzip.run_subprocess')
    @patch('cowbat.repair_gzip.write_to_log_file')
    def test_repair_gzip_skips_samples_without_fastq_lists(
        self, mock_write_to_log_file, mock_run_subprocess
    ):
        """Skip samples with missing or malformed FASTQ metadata."""
        metadata = [
            CustomBox({'name': 'missing_general'}),
            CustomBox({
                'name': 'not_a_list',
                'general': CustomBox({
                    'trimmed_corrected_fastq_files': 'reads.fastq.gz'
                })
            })
        ]

        repair_gzip(
            log_file=self.log_file,
            logger=self.logger,
            metadata=metadata
        )

        mock_run_subprocess.assert_not_called()
        mock_write_to_log_file.assert_not_called()
