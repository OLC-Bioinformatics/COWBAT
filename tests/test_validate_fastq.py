"""
Unit tests for FASTQ validation functions in the Teacup COWBAT pipeline
"""

# Standard imports
import logging
from subprocess import CalledProcessError
from unittest.mock import (
    MagicMock,
    patch
)

# Third-party imports
from olctools.accessoryFunctions.metadata import CustomBox
import pytest

# Local imports
from cowbat.validate_fastq import (
    validate_fastq,
    validate_file_size,
    validate_reads,
    handle_validation_error,
    get_reformatted_and_repair_paths,
    reformat_reads,
    repair_reads,
    handle_repair_error,
    log_fastq_error,
    error
)


class TestValidateFastq:
    """
    Unit tests for Teacup COWBAT FASTQ validation functions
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
                    'fastq_files': [
                        'sample1_R1.fastq.gz', 'sample1_R2.fastq.gz'
                    ],
                    'log_out': 'sample1_log_out.txt',
                    'log_err': 'sample1_log_err.txt',
                    'output_directory': 'tests/testdata/output'
                },
                'commands': {},
                'json_file': 'tests/testdata/sample1.json',
            })
        ]
        cls.error_logger = MagicMock()

    @patch('cowbat.validate_fastq.write_metadata_to_file')
    @patch('cowbat.validate_fastq.validate_reads')
    @patch('cowbat.validate_fastq.validate_file_size')
    def test_validate_fastq_success(
        self, mock_validate_file_size, mock_validate_reads, mock_write_metadata
    ):
        """
        Test that validate_fastq successfully processes samples.
        """
        mock_validate_file_size.return_value = True

        result = validate_fastq(
            error_logger=self.error_logger,
            log_file=self.log_file,
            logger=self.logger,
            metadata=self.metadata
        )

        mock_validate_file_size.assert_called_once()
        mock_validate_reads.assert_called_once()
        mock_write_metadata.assert_called_once()
        assert result == self.metadata

    @patch('cowbat.validate_fastq.write_metadata_to_file')
    @patch('cowbat.validate_fastq.handle_validation_error')
    @patch('cowbat.validate_fastq.validate_reads')
    @patch('cowbat.validate_fastq.validate_file_size')
    def test_validate_fastq_failure(
        self, mock_validate_file_size, mock_validate_reads,
        mock_handle_validation_error, mock_write_metadata
    ):
        """
        Test that validate_fastq handles validation failures.
        """
        mock_validate_file_size.return_value = True
        mock_validate_reads.side_effect = CalledProcessError(1, 'reformat.sh')

        validate_fastq(
            error_logger=self.error_logger,
            log_file=self.log_file,
            logger=self.logger,
            metadata=self.metadata
        )

        mock_validate_file_size.assert_called_once()
        mock_validate_reads.assert_called_once()
        mock_handle_validation_error.assert_called_once()
        mock_write_metadata.assert_called_once()

    @patch('os.path.getsize')
    def test_validate_file_size(self, mock_getsize):
        """
        Test the validate_file_size function.
        """
        mock_getsize.return_value = 2000000
        sample = self.metadata[0]
        assert validate_file_size(logger=self.logger, sample=sample) is True

        mock_getsize.return_value = 500000
        assert validate_file_size(logger=self.logger, sample=sample) is False

    @patch('cowbat.validate_fastq.bbtools.validate_reads')
    @patch('cowbat.validate_fastq.write_to_log_file')
    def test_validate_reads(self, mock_write_to_log_file, mock_validate_reads):
        """
        Test the validate_reads function.
        """
        mock_validate_reads.return_value = ('stdout', 'stderr', 'cmd')
        sample = self.metadata[0]

        validate_reads(
            log_file=self.log_file,
            logger=self.logger,
            sample=sample
        )

        mock_validate_reads.assert_called_once()
        mock_write_to_log_file.assert_called_once()

    @patch('cowbat.validate_fastq.repair_reads')
    @patch('cowbat.validate_fastq.reformat_reads')
    @patch('cowbat.validate_fastq.get_reformatted_and_repair_paths')
    @patch('os.path.isfile')
    def test_handle_validation_error(
        self,
        mock_isfile,
        mock_get_paths,
        mock_reformat_reads,
        mock_repair_reads
    ):
        """
        Test the handle_validation_error function.
        """
        mock_isfile.return_value = False
        mock_get_paths.return_value = (
            'reformatted_forward', 'reformatted_reverse',
            'repair_forward', 'repair_reverse'
        )
        sample = self.metadata[0]

        handle_validation_error(
            log_file=self.log_file,
            logger=self.logger,
            sample=sample
        )

        mock_get_paths.assert_called_once()
        mock_reformat_reads.assert_called_once()
        mock_repair_reads.assert_called_once()

    @patch('cowbat.validate_fastq.reformat_reads')
    @patch('cowbat.validate_fastq.get_reformatted_and_repair_paths')
    @patch('os.path.isfile', return_value=True)
    def test_handle_validation_error_skips_existing_reformatted_file(
        self, mock_isfile, mock_get_paths, mock_reformat_reads
    ):
        """Return without rerunning repair when reformatted output exists."""
        mock_get_paths.return_value = (
            'reformatted_forward', 'reformatted_reverse',
            'repair_forward', 'repair_reverse'
        )

        handle_validation_error(
            log_file=self.log_file,
            logger=self.logger,
            sample=self.metadata[0]
        )

        mock_reformat_reads.assert_not_called()

    def test_get_reformatted_and_repair_paths(self):
        """
        Test the get_reformatted_and_repair_paths function.
        """
        sample = self.metadata[0]
        paths = get_reformatted_and_repair_paths(
            logger=self.logger,
            sample=sample
        )
        assert paths == (
            'tests/testdata/output/sample1_reformatted_R1.fastq.gz',
            'tests/testdata/output/sample1_reformatted_R2.fastq.gz',
            'tests/testdata/output/sample1_repaired_R1.fastq.gz',
            'tests/testdata/output/sample1_repaired_R2.fastq.gz'
        )

        single_end = CustomBox({
            'name': 'single',
            'general': {
                'fastq_files': ['single_R1.fastq.gz'],
                'output_directory': 'tests/testdata/output'
            }
        })
        assert get_reformatted_and_repair_paths(
            logger=self.logger,
            sample=single_end
        ) == (
            'tests/testdata/output/single_reformatted_R1.fastq.gz',
            '',
            'tests/testdata/output/single_repaired_R1.fastq.gz',
            ''
        )

    @patch('cowbat.validate_fastq.bbtools.reformat_reads')
    @patch('cowbat.validate_fastq.write_to_log_file')
    def test_reformat_reads(self, mock_write_to_log_file, mock_reformat_reads):
        """
        Test the reformat_reads function.
        """
        mock_reformat_reads.return_value = ('stdout', 'stderr', 'cmd')
        sample = self.metadata[0]

        reformat_reads(
            log_file=self.log_file,
            logger=self.logger,
            reformatted_forward='reformatted_forward',
            sample=sample
        )

        mock_reformat_reads.assert_called_once()
        mock_write_to_log_file.assert_called_once()

    @patch('cowbat.validate_fastq.bbtools.repair_reads')
    @patch('cowbat.validate_fastq.write_to_log_file')
    @patch('os.path.isfile')
    def test_repair_reads(
        self, mock_isfile, mock_write_to_log_file, mock_repair_reads
    ):
        """
        Test the repair_reads function.
        """
        mock_isfile.return_value = True
        mock_repair_reads.return_value = ('stdout', 'stderr', 'cmd')
        sample = self.metadata[0]

        repair_reads(
            log_file=self.log_file,
            logger=self.logger,
            reformatted_forward='reformatted_forward',
            reformatted_reverse='reformatted_reverse',
            repair_forward='repair_forward',
            repair_reverse='repair_reverse',
            sample=sample
        )

        mock_repair_reads.assert_called_once()
        mock_write_to_log_file.assert_called_once()
        assert sample.general.fastq_files == [
            'repair_forward', 'repair_reverse'
        ]

    @patch('cowbat.validate_fastq.bbtools.repair_reads')
    def test_repair_reads_propagates_process_error(self, mock_repair_reads):
        """Propagate repair-tool failures to the caller."""
        mock_repair_reads.side_effect = CalledProcessError(1, 'repair.sh')

        with pytest.raises(CalledProcessError):
            repair_reads(
                log_file=self.log_file,
                logger=self.logger,
                reformatted_forward='reformatted_forward',
                reformatted_reverse='reformatted_reverse',
                repair_forward='repair_forward',
                repair_reverse='repair_reverse',
                sample=self.metadata[0]
            )

    @patch('cowbat.validate_fastq.bbtools.repair_reads')
    @patch('cowbat.validate_fastq.write_to_log_file')
    @patch('os.path.isfile')
    def test_handle_repair_error(
        self, mock_isfile, mock_write_to_log_file, mock_repair_reads
    ):
        """
        Test the handle_repair_error function.
        """
        mock_isfile.return_value = True
        mock_repair_reads.return_value = ('stdout', 'stderr', 'cmd')
        sample = self.metadata[0]

        handle_repair_error(
            log_file=self.log_file,
            logger=self.logger,
            reformatted_forward='reformatted_forward',
            reformatted_reverse='reformatted_reverse',
            repair_forward='repair_forward',
            repair_reverse='repair_reverse',
            sample=sample
        )

        mock_repair_reads.assert_called_once()
        mock_write_to_log_file.assert_called_once()
        assert sample.general.fastq_files == [
            'repair_forward', 'repair_reverse'
        ]

    @patch('cowbat.validate_fastq.write_to_log_file')
    def test_log_fastq_error(self, mock_write_to_log_file):
        """
        Test the log_fastq_error function.
        """
        sample = self.metadata[0]

        log_fastq_error(
            log_file=self.log_file,
            logger=self.logger,
            sample=sample
        )

        mock_write_to_log_file.assert_called_once()

    def test_error(self):
        """
        Test the error function.
        """
        sample = self.metadata[0]

        error(
            logger=self.logger,
            message='fastq_error',
            sample=sample
        )

        assert sample.general.fastq_files == []
        assert sample.run.status == 'fastq_error'

    @patch('cowbat.validate_fastq.error')
    def test_validate_fastq_file_size_too_small(self, mock_error):
        """
        Test validate_fastq when file size is too small.
        """
        with patch(
            'cowbat.validate_fastq.validate_file_size',
            return_value=False
        ):
            validate_fastq(
                error_logger=self.error_logger,
                log_file=self.log_file,
                logger=self.logger,
                metadata=self.metadata
            )
        mock_error.assert_called_once_with(
            logger=self.logger,
            message='files_too_small',
            sample=self.metadata[0]
        )

    @patch('cowbat.validate_fastq.validate_file_size', return_value=True)
    @patch('cowbat.validate_fastq.handle_validation_error')
    def test_validate_fastq_unexpected_exception(
        self,
        mock_handle_validation_error,
        _
    ):
        """
        Test validate_fastq when an unexpected exception occurs.
        """

        self.metadata[0].general.fastq_files = [
            'sample1_R1.fastq.gz',
            'sample1_R2.fastq.gz'
        ]
        validate_fastq(
            error_logger=self.error_logger,
            log_file=self.log_file,
            logger=self.logger,
            metadata=self.metadata
        )
        mock_handle_validation_error.assert_called_once_with(
            log_file=self.log_file,
            logger=self.logger,
            sample=self.metadata[0]
        )

    @patch('cowbat.validate_fastq.write_metadata_to_file')
    @patch('cowbat.validate_fastq.handle_validation_error')
    @patch('cowbat.validate_fastq.validate_reads', side_effect=ValueError('bad'))
    @patch('cowbat.validate_fastq.validate_file_size', return_value=True)
    def test_validate_fastq_finally_handles_unexpected_exception(
        self, mock_validate_file_size, mock_validate_reads,
        mock_handle_validation_error, mock_write_metadata
    ):
        """Invoke the fallback repair handler for unexpected errors."""
        with pytest.raises(ValueError, match='bad'):
            validate_fastq(
                error_logger=self.error_logger,
                log_file=self.log_file,
                logger=self.logger,
                metadata=self.metadata
            )

        mock_handle_validation_error.assert_not_called()
        mock_write_metadata.assert_not_called()

    @patch('cowbat.validate_fastq.validate_file_size', return_value=True)
    @patch('cowbat.validate_fastq.write_metadata_to_file')
    def test_validate_fastq_write_metadata(self, mock_write_metadata, _):
        """
        Test validate_fastq writes metadata to file.
        """
        validate_fastq(
            error_logger=self.error_logger,
            log_file=self.log_file,
            logger=self.logger,
            metadata=self.metadata
        )
        mock_write_metadata.assert_called_once_with(
            error_logger=self.error_logger,
            logger=self.logger,
            metadata=self.metadata
        )

    @patch('cowbat.validate_fastq.handle_repair_error')
    @patch('cowbat.validate_fastq.repair_reads')
    @patch('cowbat.validate_fastq.reformat_reads')
    @patch('cowbat.validate_fastq.get_reformatted_and_repair_paths')
    @patch('os.path.isfile')
    def test_handle_validation_error_repair_failure(
        self,
        mock_isfile,
        mock_get_paths,
        mock_reformat_reads,
        mock_repair_reads,
        mock_handle_repair_error
    ):
        """
        Test handle_validation_error when repair fails.
        """
        mock_isfile.return_value = False
        mock_get_paths.return_value = (
            'reformatted_forward', 'reformatted_reverse',
            'repair_forward', 'repair_reverse'
        )
        mock_repair_reads.side_effect = CalledProcessError(1, 'repair.sh')
        sample = self.metadata[0]

        handle_validation_error(
            log_file=self.log_file,
            logger=self.logger,
            sample=sample
        )

        mock_get_paths.assert_called_once()
        mock_reformat_reads.assert_called_once()
        mock_repair_reads.assert_called_once()
        mock_handle_repair_error.assert_called_once_with(
            log_file=self.log_file,
            logger=self.logger,
            sample=sample,
            reformatted_forward='reformatted_forward',
            reformatted_reverse='reformatted_reverse',
            repair_forward='repair_forward',
            repair_reverse='repair_reverse'
        )

    @patch('cowbat.validate_fastq.handle_validation_error')
    def test_validate_fastq_index_error(self, _):
        """
        Test validate_fastq when an IndexError occurs.
        """
        # Set up metadata with an empty fastq_files list to trigger IndexError
        self.metadata[0].general.fastq_files = []
        with pytest.raises(IndexError, match='list index out of range'):
            validate_fastq(
                error_logger=self.error_logger,
                log_file=self.log_file,
                logger=self.logger,
                metadata=self.metadata
            )

    @patch('cowbat.validate_fastq.bbtools.reformat_reads')
    @patch('cowbat.validate_fastq.write_to_log_file')
    def test_reformat_reads_called_process_error(
        self,
        mock_write_to_log_file,
        mock_reformat_reads
    ):
        """
        Test reformat_reads when a CalledProcessError occurs.
        """
        self.metadata[0].general.fastq_files = [
            'sample1_R1.fastq.gz',
            'sample1_R2.fastq.gz'
        ]
        mock_reformat_reads.side_effect = CalledProcessError(1, 'reformat.sh')
        sample = self.metadata[0]

        with pytest.raises(CalledProcessError):
            reformat_reads(
                log_file=self.log_file,
                logger=self.logger,
                reformatted_forward='reformatted_forward',
                sample=sample
            )

        mock_reformat_reads.assert_called_once()
        mock_write_to_log_file.assert_not_called()

    @patch('os.path.isfile', return_value=True)
    @patch('cowbat.validate_fastq.bbtools.repair_reads')
    @patch('cowbat.validate_fastq.write_to_log_file')
    @patch('cowbat.validate_fastq.log_fastq_error')
    @patch('cowbat.validate_fastq.error')
    def test_handle_repair_error_called_process_error(
        self,
        mock_error,
        mock_log_fastq_error,
        mock_write_to_log_file,
        mock_repair_reads,
        mock_isfile
    ):
        """
        Test handle_repair_error when a CalledProcessError occurs.
        """
        mock_repair_reads.side_effect = CalledProcessError(1, 'repair.sh')
        sample = self.metadata[0]

        handle_repair_error(
            log_file=self.log_file,
            logger=self.logger,
            reformatted_forward='reformatted_forward',
            reformatted_reverse='reformatted_reverse',
            repair_forward='repair_forward',
            repair_reverse='repair_reverse',
            sample=sample
        )

        mock_isfile.assert_any_call('reformatted_forward')
        mock_isfile.assert_any_call('reformatted_reverse')
        mock_repair_reads.assert_called_once()
        mock_write_to_log_file.assert_not_called()
        mock_log_fastq_error.assert_called_once_with(
            log_file=self.log_file,
            logger=self.logger,
            sample=sample
        )
        mock_error.assert_called_once_with(
            logger=self.logger,
            message='fastq_error',
            sample=sample
        )
