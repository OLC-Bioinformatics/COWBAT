# tests/test_error_correct.py

"""
Unit tests for FASTQ error correction in the Teacup COWBAT pipeline
"""

# Standard imports
import gzip
from io import StringIO
import logging
from subprocess import CalledProcessError
from unittest.mock import patch

# Third-party imports
from olctools.accessoryFunctions.metadata import CustomBox
from cowbat.error_correct import (
    _corrected_fastq_files_are_valid,
    error_correction,
)


class TestErrorCorrection:
    """
    Unit tests for Teacup COWBAT error correction functions
    """
    @classmethod
    def setup_class(cls):
        """
        Setup method to initialize any state before tests run.
        """
        cls.log_file = 'tests/testdata/log.txt'
        cls.logger = logging.getLogger()
        cls.logger.setLevel(logging.DEBUG)
        cls.threads = 4
        cls.metadata = [
            CustomBox({
                'name': 'sample1',
                'general': {
                    'fastq_files': [
                        'sample1_R1.fastq.gz', 'sample1_R2.fastq.gz'
                    ],
                    'trimmed_fastq_files': [
                        'sample1_R1_trimmed.fastq.gz',
                        'sample1_R2_trimmed.fastq.gz'
                    ],
                    'trimmed_corrected_fastq_files': [],
                    'log_out': 'sample1_log_out.txt',
                    'log_err': 'sample1_log_err.txt',
                    'output_directory': 'tests/testdata/output'
                },
                'commands': {}
            })
        ]

    def setup_log_stream(self):
        """
        Helper method to set up the log stream and handler.
        """
        log_stream = StringIO()
        stream_handler = logging.StreamHandler(log_stream)
        stream_handler.setLevel(logging.DEBUG)
        self.logger.addHandler(stream_handler)
        return log_stream

    @patch('cowbat.error_correct.write_to_log_file')
    @patch('genewrappers.biotools.bbtools.tadpole')
    @patch('os.path.isfile')
    def test_error_correction_success(
        self, mock_isfile, mock_tadpole, mock_write_to_log_file
    ):
        """
        Test that error_correction successfully processes samples.
        """
        # Mock os.path.isfile to return False (file does not exist)
        mock_isfile.return_value = False

        # Mock bbtools.tadpole to simulate successful execution
        mock_tadpole.return_value = ('stdout', 'stderr', 'cmd')

        # Set up the mock handlers for logging
        log_stream = self.setup_log_stream()

        # Call the function
        result = error_correction(
            log_file=self.log_file,
            logger=self.logger,
            metadata=self.metadata,
            threads=self.threads
        )

        # Assertions
        log_stream.seek(0)
        log_messages = log_stream.getvalue().splitlines()
        assert 'Error correcting reads' in log_messages
        assert 'Processing sample: sample1' in log_messages
        assert 'Running tadpole for sample: sample1' in log_messages
        assert 'Tadpole command: cmd' in log_messages

        mock_write_to_log_file.assert_called_once_with(
            out='stdout',
            err='stderr',
            log_file=self.log_file,
            sample_log='sample1_log_out.txt',
            sample_err='sample1_log_err.txt'
        )
        assert result[0].general.trimmed_corrected_fastq_files == [
            'sample1_R1_trimmed_corrected.fastq.gz',
            'sample1_R2_trimmed_corrected.fastq.gz'
        ]

    @patch(
        'cowbat.error_correct._corrected_fastq_files_are_valid',
        return_value=True
    )
    def test_error_correction_file_exists(self, mock_valid_files):
        """
        Test that error_correction skips samples with existing corrected files.
        """
        # Set up the mock handlers for logging
        log_stream = self.setup_log_stream()

        # Call the function
        result = error_correction(
            log_file=self.log_file,
            logger=self.logger,
            metadata=self.metadata,
            threads=self.threads
        )

        # Assertions
        log_stream.seek(0)
        log_messages = log_stream.getvalue().splitlines()
        assert (
            'Trimmed corrected FASTQ file already exists for sample: sample1'
        ) in log_messages

        assert result[0].general.trimmed_corrected_fastq_files == [
            'sample1_R1_trimmed_corrected.fastq.gz',
            'sample1_R2_trimmed_corrected.fastq.gz'
        ]

    def test_corrected_fastq_validation_rejects_truncated_gzip(self, tmp_path):
        """Do not reuse corrected reads left incomplete by an interrupted run."""
        fastq_file = tmp_path / 'corrected.fastq.gz'
        with gzip.open(fastq_file, 'wb') as fastq_handle:
            fastq_handle.write(b'@read\nACGT\n+\n!!!!\n')
        assert _corrected_fastq_files_are_valid(
            fastq_files=[str(fastq_file)]
        )

        fastq_file.write_bytes(fastq_file.read_bytes()[:-4])

        assert not _corrected_fastq_files_are_valid(
            fastq_files=[str(fastq_file)]
        )

    @patch('genewrappers.biotools.bbtools.tadpole')
    @patch('os.path.isfile')
    def test_error_correction_called_process_error(
        self, mock_isfile, mock_tadpole
    ):
        """
        Test that error_correction handles CalledProcessError.
        """
        # Mock os.path.isfile to return False (file does not exist)
        mock_isfile.return_value = False

        # Mock bbtools.tadpole to raise CalledProcessError
        mock_tadpole.side_effect = CalledProcessError(1, 'cmd')

        # Set up the mock handlers for logging
        log_stream = self.setup_log_stream()

        # Call the function
        result = error_correction(
            log_file=self.log_file,
            logger=self.logger,
            metadata=self.metadata,
            threads=self.threads
        )

        # Assertions
        log_stream.seek(0)
        log_messages = log_stream.getvalue().splitlines()
        assert (
            'CalledProcessError for sample: sample1 with error: '
            'Command \'cmd\' returned non-zero exit status 1.'
        ) in log_messages

        assert result[0].general.trimmed_corrected_fastq_files == [
            'sample1_R1_trimmed.fastq.gz',
            'sample1_R2_trimmed.fastq.gz'
        ]

    @patch('genewrappers.biotools.bbtools.tadpole')
    @patch('os.path.isfile')
    def test_error_correction_attribute_error(
        self, mock_isfile, mock_tadpole
    ):
        """
        Test that error_correction handles AttributeError.
        """
        # Mock os.path.isfile to return False (file does not exist)
        mock_isfile.return_value = False

        # Mock bbtools.tadpole to raise AttributeError
        mock_tadpole.side_effect = AttributeError('attribute error')

        # Set up the mock handlers for logging
        log_stream = self.setup_log_stream()

        # Call the function
        result = error_correction(
            log_file=self.log_file,
            logger=self.logger,
            metadata=self.metadata,
            threads=self.threads
        )

        # Assertions
        log_stream.seek(0)
        log_messages = log_stream.getvalue().splitlines()
        assert (
            'AttributeError for sample: sample1 with error: attribute error'
        ) in log_messages

        assert result[0].general.trimmed_corrected_fastq_files == []

    @patch('genewrappers.biotools.bbtools.tadpole')
    @patch('os.path.isfile')
    def test_error_correction_index_error(
        self, mock_isfile, mock_tadpole
    ):
        """
        Test that error_correction handles IndexError.
        """
        # Mock os.path.isfile to return False (file does not exist)
        mock_isfile.return_value = False

        # Mock bbtools.tadpole to raise IndexError
        mock_tadpole.side_effect = IndexError('index error')

        # Set up the mock handlers for logging
        log_stream = self.setup_log_stream()

        # Call the function
        result = error_correction(
            log_file=self.log_file,
            logger=self.logger,
            metadata=self.metadata,
            threads=self.threads
        )

        # Assertions
        log_stream.seek(0)
        log_messages = log_stream.getvalue().splitlines()
        assert (
            'IndexError for sample: sample1 with error: index error'
        ) in log_messages

        assert result[0].general.trimmed_corrected_fastq_files == []
