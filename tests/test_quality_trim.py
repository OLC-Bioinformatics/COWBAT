# tests/test_quality_trim.py

"""
Unit tests for FASTQ quality trimming in the Teacup COWBAT pipeline
"""

# Standard imports
import logging
from subprocess import CalledProcessError
from unittest.mock import patch

# Third-party imports
from olctools.accessoryFunctions.metadata import CustomBox

# Local imports
from cowbat.quality_trim import trim_quality


class TestQualityTrim:
    """
    Unit tests for Teacup COWBAT quality trimming functions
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
                    'trimmed_fastq_files': [],
                    'log_out': 'sample1_log_out.txt',
                    'log_err': 'sample1_log_err.txt',
                    'output_directory': 'tests/testdata/output'
                },
                'run': {
                    'Reads': {
                        'forward_read_length': '150',
                        'reverse_read_length': '150'
                    }
                },
                'commands': {}
            })
        ]

    @patch('cowbat.quality_trim.bbtools.bbduk_trim')
    @patch('cowbat.quality_trim.write_to_log_file')
    @patch('cowbat.quality_trim.glob')
    @patch('os.path.isfile')
    def test_trim_quality_success(
        self, mock_isfile, mock_glob, mock_write_to_log_file, mock_bbduk_trim
    ):
        """
        Test that trim_quality successfully processes samples.
        """
        mock_isfile.return_value = False
        mock_glob.return_value = [
            'tests/testdata/output/sample1_R1_trimmed.fastq.gz',
            'tests/testdata/output/sample1_R2_trimmed.fastq.gz'
        ]
        mock_bbduk_trim.return_value = ('stdout', 'stderr', 'bbduk_call')

        result = trim_quality(
            log_file=self.log_file,
            logger=self.logger,
            metadata=self.metadata
        )

        mock_bbduk_trim.assert_called()
        mock_write_to_log_file.assert_called()
        assert result[0].general.trimmed_fastq_files == mock_glob.return_value

    @patch('os.path.isfile')
    def test_trim_quality_file_exists(self, mock_isfile):
        """
        Test that trim_quality skips samples with existing trimmed files.
        """
        mock_isfile.return_value = True

        result = trim_quality(
            log_file=self.log_file,
            logger=self.logger,
            metadata=self.metadata
        )
        assert result[0].general.trimmed_fastq_files == [
            'tests/testdata/output/sample1_R1_trimmed.fastq.gz',
            'tests/testdata/output/sample1_R2_trimmed.fastq.gz'
        ]

    @patch('cowbat.quality_trim.bbtools.bbduk_trim')
    @patch('os.path.isfile')
    def test_trim_quality_called_process_error(
        self, mock_isfile, mock_bbduk_trim
    ):
        """
        Test that trim_quality handles CalledProcessError.
        """
        mock_isfile.return_value = False
        mock_bbduk_trim.side_effect = CalledProcessError(1, 'cmd')

        result = trim_quality(
            log_file=self.log_file,
            logger=self.logger,
            metadata=self.metadata
        )

        assert result[0].general.trimmed_fastq_files == [
            'tests/testdata/output/sample1_R1_trimmed.fastq.gz',
            'tests/testdata/output/sample1_R2_trimmed.fastq.gz'
        ]

    @patch('cowbat.quality_trim.bbtools.bbduk_trim')
    @patch('os.path.isfile')
    def test_trim_quality_attribute_error(self, mock_isfile, mock_bbduk_trim):
        """
        Test that trim_quality handles AttributeError.
        """
        mock_isfile.return_value = False
        mock_bbduk_trim.side_effect = AttributeError('attribute error')

        result = trim_quality(
            log_file=self.log_file,
            logger=self.logger,
            metadata=self.metadata
        )

        assert result[0].general.trimmed_fastq_files == [
            'tests/testdata/output/sample1_R1_trimmed.fastq.gz',
            'tests/testdata/output/sample1_R2_trimmed.fastq.gz'
        ]

    @patch('cowbat.quality_trim.bbtools.bbduk_trim')
    @patch('os.path.isfile')
    def test_trim_quality_index_error(self, mock_isfile, mock_bbduk_trim):
        """
        Test that trim_quality handles IndexError.
        """
        mock_isfile.return_value = False
        mock_bbduk_trim.side_effect = IndexError('index error')

        result = trim_quality(
            log_file=self.log_file,
            logger=self.logger,
            metadata=self.metadata
        )

        assert result[0].general.trimmed_fastq_files == [
            'tests/testdata/output/sample1_R1_trimmed.fastq.gz',
            'tests/testdata/output/sample1_R2_trimmed.fastq.gz'
        ]

    @patch('cowbat.quality_trim.bbtools.bbduk_trim')
    @patch('cowbat.quality_trim.write_to_log_file')
    @patch('cowbat.quality_trim.glob', return_value=[])
    @patch('os.path.isfile', return_value=False)
    def test_trim_quality_reverse_only_and_invalid_length(
        self, mock_isfile, mock_glob, mock_write_to_log_file,
        mock_bbduk_trim
    ):
        """Trim reverse-only input and fall back on an invalid reverse length."""
        metadata = [CustomBox({
            'name': 'reverse_sample',
            'general': {
                'fastq_files': ['reverse_sample_R2.fastq.gz'],
                'output_directory': 'tests/testdata/output',
                'log_out': 'reverse_log_out.txt',
                'log_err': 'reverse_log_err.txt'
            },
            'run': {'Reads': {
                'forward_read_length': '75',
                'reverse_read_length': 'invalid'
            }}
        })]
        mock_bbduk_trim.return_value = ('stdout', 'stderr', 'bbduk_call')

        result = trim_quality(
            log_file=self.log_file,
            logger=self.logger,
            metadata=metadata
        )

        mock_bbduk_trim.assert_called_once_with(
            forward_in='reverse_sample_R2.fastq.gz',
            reverse_in=None,
            forward_out='tests/testdata/output/reverse_sample_R2_trimmed.fastq.gz',
            trimq=10,
            minlength=50,
            forcetrimleft=0,
            returncmd=True
        )
        assert result[0].general.trimmed_fastq_files == []

    @patch('cowbat.quality_trim.bbtools.bbduk_trim')
    @patch('cowbat.quality_trim.write_to_log_file')
    @patch('cowbat.quality_trim.glob', return_value=[])
    @patch('os.path.isfile', return_value=False)
    def test_trim_quality_uses_generated_single_end_lengths(
        self, mock_isfile, mock_glob, mock_write_to_log_file,
        mock_bbduk_trim
    ):
        """Use basic metadata's read lengths and ignore a zero reverse length."""
        metadata = [CustomBox({
            'name': 'single_sample',
            'general': {
                'fastq_files': ['single_sample_R1.fastq.gz'],
                'output_directory': 'tests/testdata/output',
                'log_out': 'single_log_out.txt',
                'log_err': 'single_log_err.txt'
            },
            'run': {'forward_length': 40, 'reverse_length': 0}
        })]
        mock_bbduk_trim.return_value = ('stdout', 'stderr', 'bbduk_call')

        trim_quality(
            log_file=self.log_file,
            logger=self.logger,
            metadata=metadata
        )

        mock_isfile.assert_called_once_with(
            'tests/testdata/output/single_sample_R1_trimmed.fastq.gz'
        )
        mock_glob.assert_called_once_with(
            'tests/testdata/output/*trimmed.fastq.gz'
        )
        assert mock_write_to_log_file.call_count == 2
        assert mock_bbduk_trim.call_args.kwargs['minlength'] == 40

    @patch('cowbat.quality_trim.bbtools.bbduk_trim')
    @patch('cowbat.quality_trim.write_to_log_file')
    @patch('cowbat.quality_trim.glob', return_value=[])
    @patch('os.path.isfile', return_value=True)
    def test_trim_quality_skips_existing_reverse_output(
        self, mock_isfile, mock_glob, mock_write_to_log_file,
        mock_bbduk_trim
    ):
        """Skip bbduk when the reverse-only output already exists."""
        metadata = [CustomBox({
            'name': 'reverse_sample',
            'general': {
                'fastq_files': ['reverse_sample_R2.fastq.gz'],
                'output_directory': 'tests/testdata/output',
                'log_out': 'reverse_log_out.txt',
                'log_err': 'reverse_log_err.txt'
            },
            'run': {'Reads': {
                'forward_read_length': '150',
                'reverse_read_length': '150'
            }}
        })]

        trim_quality(
            log_file=self.log_file,
            logger=self.logger,
            metadata=metadata
        )

        mock_bbduk_trim.assert_not_called()
        assert mock_write_to_log_file.call_count == 2

    def test_trim_quality_skips_non_list_fastq_metadata(self):
        """Skip samples whose FASTQ metadata is not a list."""
        metadata = [CustomBox({
            'name': 'invalid_sample',
            'general': {'fastq_files': None}
        })]

        result = trim_quality(
            log_file=self.log_file,
            logger=self.logger,
            metadata=metadata
        )

        assert result is metadata
