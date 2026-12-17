"""Unit tests for ECtyper result handling."""

# Standard library imports
import logging
import shlex
from unittest.mock import patch

# Third-party imports
from olctools.accessoryFunctions.metadata import CustomBox

# Local imports
from cowbat.ectyper import (
    _attribute_name,
    _format_serotype,
    _load_sample_result,
    _run_ectyper_command,
    _store_result,
)


def test_load_sample_result_matches_staged_filename(tmp_path):
    """Match ECtyper output using the staged input filename."""
    report = tmp_path / 'ectyper.tsv'
    report.write_text('Name\tO-type\tH-type\ninput.fasta\tO157\tH7\n')

    result = _load_sample_result(
        report=str(report),
        sample_name='sample1',
        staged_name='input.fasta',
    )

    assert result['O-type'] == 'O157'


def test_store_result_normalizes_no_calls_and_serotype():
    """Persist raw ECtyper values and produce the concise report row."""
    sample = CustomBox({'name': 'sample1', 'ectyper': CustomBox()})
    row = _store_result(
        result={
            'Name': 'sample1.fasta',
            'O-type': 'No O-type detected',
            'H-type': 'H7',
            'Extra Field': 'value',
        },
        sample=sample,
    )

    assert row == ['sample1', 'Escherichia', 'ND', 'H7', 'ND:H7', 'complete']
    assert sample.ectyper.raw_o_type == 'No O-type detected'
    assert sample.ectyper.o_type == 'ND'
    assert sample.ectyper.details[_attribute_name('Extra Field')] == 'value'


def test_run_ectyper_command_passes_shell_string(tmp_path):
    """Preserve ECtyper arguments when invoking the shell helper."""
    output_dir = tmp_path / 'output'
    command = [
        'ectyper',
        '-c',
        '4',
        '-i',
        str(tmp_path / 'assembly with spaces.fasta'),
        '-o',
        str(output_dir),
    ]
    sample = CustomBox({
        'name': 'sample1',
        'ectyper': {'run_output_dir': str(output_dir)},
        'commands': {'ectyper': command},
    })

    def create_report(*, command):
        output_dir.mkdir(parents=True)
        (output_dir / 'output.tsv').write_text(
            'Name\tO-type\tH-type\nsample1.fasta\tO157\tH7\n',
            encoding='utf-8',
        )
        return 'out', 'err'

    with patch(
        'cowbat.ectyper.run_subprocess',
        side_effect=create_report,
    ) as run, patch('cowbat.ectyper.write_to_log_files'):
        _run_ectyper_command(
            log_file='run.log',
            logger=logging.getLogger('ectyper'),
            sample=sample,
        )

    run.assert_called_once_with(command=shlex.join(command))
