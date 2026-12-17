"""
Unit tests for FastQC functions in the Teacup COWBAT pipeline
"""

# Standard imports
import logging
import unittest
from unittest.mock import patch

# Third-party imports
from olctools.accessoryFunctions.metadata import CustomBox
from cowbat.fastqc import (
    fastqc,
    fastqc_threader,
    prepare_fastqc_call,
    get_reader_and_files,
    run_fastqc,
    _run_command,
    _log_fastqc_output,
    rename_fastqc_outputs,
    process_fastqc_queue,
)

# Configure logging
logging.basicConfig(level=logging.INFO)
logger = logging.getLogger()
logger.setLevel(logging.INFO)


class TestFastQC(unittest.TestCase):
    """
    Unit tests for FastQC analyses. Anything with queues is not covered, as
    the tests would just hang
    """

    @classmethod
    def setUpClass(cls):
        """
        Setup method to initialize any state before tests run.
        """
        cls.log_file = 'tests/testdata/log.txt'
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

    @patch('cowbat.fastqc.qc_queue')
    @patch('cowbat.fastqc.prepare_fastqc_call')
    def test_fastqc(self, mock_prepare_fastqc_call, mock_qc_queue):
        """
        Test that fastqc correctly prepares and processes FastQC calls.
        """
        mock_prepare_fastqc_call.return_value = (
            'fastqc_call', 'fastqc_reads'
        )
        mock_qc_queue.empty.return_value = True

        result = fastqc(
            level='trimmed',
            log_file=self.log_file,
            logger=logger,
            sample=self.metadata[0],
            threads=self.threads
        )

        mock_prepare_fastqc_call.assert_called_once()
        mock_qc_queue.put.assert_called_once()
        assert result == self.metadata[0]

    @patch('cowbat.fastqc.process_fastqc_queue')
    @patch('cowbat.fastqc.qc_queue')
    @patch('cowbat.fastqc.prepare_fastqc_call', return_value=('', ''))
    def test_fastqc_without_call(self, mock_prepare, mock_qc_queue,
                                 mock_process):
        """Return unchanged metadata when no reads are available."""
        mock_qc_queue.empty.side_effect = [False, True]
        result = fastqc(
            level='trimmed',
            log_file=self.log_file,
            logger=logger,
            sample=self.metadata[0],
            threads=self.threads
        )

        assert result == self.metadata[0]
        mock_process.assert_called_once_with()

    def test_prepare_fastqc_call(self):
        """
        Test that prepare_fastqc_call correctly prepares FastQC calls.
        """
        result = prepare_fastqc_call(
            level='trimmed',
            logger=logger,
            sample=self.metadata[0],
            threads=self.threads
        )

        assert result[0] != ''
        assert result[1] != ''
        assert '/dev/stdin' in result[0]
        assert '--outdir' in result[0]
        assert '--outdir' in result[1]
        assert ' -o ' not in result[0]
        assert ' -o ' not in result[1]

    def test_prepare_fastqc_call_missing_files(self):
        """Return empty calls when the requested read attribute is absent."""
        sample = CustomBox({'name': 'sample2', 'general': {
            'output_directory': 'tests/testdata/output'
        }})

        result = prepare_fastqc_call(
            level='trimmed_corrected',
            logger=logger,
            sample=sample,
            threads=self.threads
        )

        assert result == ('', '')

    def test_prepare_fastqc_call_single_and_invalid_counts(self):
        """Build single-read calls and reject unsupported read counts."""
        single_sample = CustomBox({'name': 'single', 'general': {
            'merged_reads': 'single.fastq.bz2',
            'output_directory': 'tests/testdata/output'
        }})
        single_result = prepare_fastqc_call(
            level='merged',
            logger=logger,
            sample=single_sample,
            threads=self.threads
        )
        assert single_result[0].startswith('bunzip2 --stdout single.fastq.bz2')
        assert '/dev/stdin' in single_result[0]
        assert '--outdir' in single_result[0]
        assert '--outdir' in single_result[1]
        assert single_result[1].endswith('-t 4')

        invalid_sample = CustomBox({'name': 'invalid', 'general': {
            'fastq_files': ['one.fastq', 'two.fastq', 'three.fastq'],
            'output_directory': 'tests/testdata/output'
        }})
        assert prepare_fastqc_call(
            level='raw',
            logger=logger,
            sample=invalid_sample,
            threads=self.threads
        ) == ('', '')

    def test_prepare_fastqc_call_normalised_non_list(self):
        """Reject a scalar normalised-read value instead of iterating it."""
        sample = CustomBox({'name': 'normalised', 'general': {
            'normalised_reads': 'reads.fastq',
            'output_directory': 'tests/testdata/output'
        }})

        assert prepare_fastqc_call(
            level='normalised',
            logger=logger,
            sample=sample,
            threads=self.threads
        ) == ('', '')

    def test_get_reader_and_files(self):
        """
        Test that get_reader_and_files correctly returns reader and files.
        """
        result = get_reader_and_files(
            attr='fastq_files',
            logger=logger,
            sample=self.metadata[0]
        )

        assert result[0] == 'gunzip --to-stdout'
        assert result[1] == self.metadata[0].general.fastq_files

    def test_get_reader_and_files_missing_attribute(self):
        """Fall back to an empty file list for missing metadata."""
        sample = CustomBox({'name': 'sample2', 'general': {}})
        assert get_reader_and_files(
            attr='missing_reads', logger=logger, sample=sample
        ) == ('cat', [])

    @patch('cowbat.fastqc._run_command')
    @patch('cowbat.fastqc._log_fastqc_output')
    def test_run_fastqc(self, mock_log_fastqc_output, mock_run_command):
        """
        Test that run_fastqc correctly runs FastQC commands.
        """
        mock_run_command.return_value = ('stdout', 'stderr')

        result = run_fastqc(
            fastqc_reads='fastqc_reads',
            level='trimmed',
            log_file=self.log_file,
            logger=logger,
            output_dir='tests/testdata/output',
            sample=self.metadata[0],
            system_call='system_call'
        )

        mock_run_command.assert_called()
        mock_log_fastqc_output.assert_called()
        assert result == ('stdout stdout', 'stderr stderr')

    @patch('cowbat.fastqc.os.path.isfile', return_value=True)
    @patch('cowbat.fastqc._run_command')
    def test_run_fastqc_skips_existing_output(self, mock_run_command, mock_isfile):
        """Skip FastQC only when both aggregate reports already exist."""
        result = run_fastqc(
            fastqc_reads='fastqc_reads',
            level='trimmed',
            log_file=self.log_file,
            logger=logger,
            output_dir='tests/testdata/output',
            sample=self.metadata[0],
            system_call='system_call'
        )

        assert result == ('', '')
        assert mock_isfile.call_count == 2
        mock_run_command.assert_not_called()

    @patch('cowbat.fastqc.run_subprocess')
    def test_run_command(self, mock_run_subprocess):
        """
        Test that _run_command correctly runs a subprocess command.
        """
        mock_run_subprocess.return_value = ('stdout', 'stderr')

        result = _run_command(
            command='command',
            logger=logger
        )

        mock_run_subprocess.assert_called_once_with(command='command')
        assert result == ('stdout', 'stderr')

    @patch('cowbat.fastqc.write_to_log_file')
    def test_log_fastqc_output(self, mock_write_to_log_file):
        """
        Test that _log_fastqc_output correctly logs FastQC output.
        """
        _log_fastqc_output(
            err_str='stderr',
            fastqc_reads='fastqc_reads',
            log_file=self.log_file,
            logger=logger,
            out_str='stdout',
            sample=self.metadata[0],
            system_call='system_call'
        )

        assert mock_write_to_log_file.call_count == 3

    @patch('cowbat.fastqc.shutil.move')
    def test_rename_fastqc_outputs(self, mock_shutil_move):
        """
        Test that rename_fastqc_outputs correctly renames FastQC output files.
        """
        rename_fastqc_outputs(
            level='trimmed',
            logger=logger,
            output_dir='tests/testdata/output',
            sample=self.metadata[0]
        )

        assert mock_shutil_move.call_count == 2

    @patch('cowbat.fastqc.shutil.move', side_effect=IOError('missing output'))
    def test_rename_fastqc_outputs_handles_io_error(self, mock_shutil_move):
        """Log and absorb rename failures from incomplete FastQC output."""
        rename_fastqc_outputs(
            level='trimmed',
            logger=logger,
            output_dir='tests/testdata/output',
            sample=self.metadata[0]
        )

        mock_shutil_move.assert_called_once()

    @patch('cowbat.fastqc.fastqc')
    @patch('cowbat.fastqc.qc_queue')
    def test_fastqc_threader(self, mock_qc_queue, mock_fastqc):
        """
        Test that fastqc_threader correctly runs FastQC in threads.
        """
        mock_fastqc.return_value = self.metadata[0]
        mock_qc_queue.empty.return_value = True

        result = fastqc_threader(
            level='trimmed',
            log_file=self.log_file,
            logger=logger,
            metadata=self.metadata,
            threads=self.threads
        )

        mock_fastqc.assert_called()
        assert result == self.metadata

    @patch('cowbat.fastqc.fastqc')
    @patch('cowbat.fastqc.qc_queue')
    def test_fastqc_threader_drains_queue(self, mock_qc_queue, mock_fastqc):
        """Drain completed queue items after worker futures finish."""
        mock_fastqc.return_value = self.metadata[0]
        mock_qc_queue.empty.side_effect = [False, True]

        result = fastqc_threader(
            level='trimmed',
            log_file=self.log_file,
            logger=logger,
            metadata=self.metadata,
            threads=self.threads
        )

        assert result == self.metadata
        mock_qc_queue.get.assert_called_once_with()
        mock_qc_queue.task_done.assert_called_once_with()

    @patch('cowbat.fastqc.run_fastqc')
    @patch('cowbat.fastqc.rename_fastqc_outputs')
    @patch('cowbat.fastqc.qc_queue')
    @patch('cowbat.fastqc.os.path.isfile', return_value=False)
    def test_process_fastqc_queue(
        self,
        mock_isfile,
        mock_qc_queue,
        mock_rename_fastqc_outputs,
        mock_run_fastqc
    ):
        """
        Test that process_fastqc_queue correctly processes the FastQC queue.
        """
        mock_isfile.side_effect = lambda path: path.endswith(
            'sample1_R1_fastqc.html'
        )
        mock_qc_queue.get.side_effect = [
            (
                self.metadata[0],
                'system_call',
                'fastqc_reads',
                self.log_file,
                'trimmed',
                logger
            ),
            (
                self.metadata[0],
                'system_call',
                'fastqc_reads',
                self.log_file,
                'trimmed',
                logger
            )
        ]
        mock_qc_queue.empty.side_effect = [False, False, True]

        process_fastqc_queue()

        mock_run_fastqc.assert_called()
        assert mock_run_fastqc.call_args.kwargs['output_dir'] == (
            'tests/testdata/output/fastqc/trimmed'
        )
        mock_rename_fastqc_outputs.assert_called()
        assert mock_rename_fastqc_outputs.call_args.kwargs['output_dir'] == (
            'tests/testdata/output/fastqc/trimmed'
        )
        mock_qc_queue.task_done.assert_called()
