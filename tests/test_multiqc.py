"""Unit tests for MultiQC helpers."""

# Standard library imports
import logging

# Third-party imports
from olctools.accessoryFunctions.metadata import CustomBox

# Local imports
from cowbat.multiqc import _clean_log_files, _prepare_command, multi_qc


def test_prepare_command_includes_report_and_ignore_options():
    """Build the expected MultiQC command line."""
    command = _prepare_command(
        report_path='/reports', sequence_path='/sequences'
    )
    assert command.startswith('multiqc /sequences --outdir /reports --force')
    assert '--ignore "trimmed*"' in command
    assert '--ignore-samples "stdin"' in command


def test_clean_log_files_removes_commas_only_from_n50_n90_lines(tmp_path):
    """Clean invalid comma-separated N50/N90 values without altering others."""
    log_file = tmp_path / 'sample.log'
    log_file.write_text('N50 = 557,735\nreads = 1,234\nN90 = 2,000\n')
    metadata = [CustomBox({
        'general': CustomBox(log_out=str(log_file)),
    })]

    _clean_log_files(metadata=metadata)

    assert log_file.read_text() == (
        'N50 = 557735\nreads = 1,234\nN90 = 2000\n'
    )


def test_multi_qc_runs_command_logs_output_and_returns_metadata(tmp_path):
    """Orchestrate cleaning, command execution, and output logging."""
    log_file = tmp_path / 'sample.log'
    log_file.write_text('N50 = 100,000\n')
    metadata = [CustomBox({
        'name': 'sample1',
        'general': CustomBox(log_out=str(log_file)),
    })]

    class FakeLogger:
        def __init__(self):
            self.messages = []

        def debug(self, *args):
            self.messages.append(args)

    logger = FakeLogger()

    from unittest.mock import patch
    with patch('cowbat.multiqc.run_subprocess',
               return_value=('out', 'err')) as run_command, \
         patch('cowbat.multiqc.write_to_log_file') as write_log:
        result = multi_qc(
            log_file=str(tmp_path / 'pipeline.log'),
            logger=logger,
            metadata=metadata,
            report_path='/reports',
            sequence_path='/sequences',
        )

    assert result == metadata
    run_command.assert_called_once()
    assert write_log.call_count == 1
