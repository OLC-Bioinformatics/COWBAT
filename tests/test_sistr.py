"""Unit tests for SISTR result handling."""

# Standard library imports
import json
import logging
import shlex
from unittest.mock import patch

# Third-party imports
from olctools.accessoryFunctions.metadata import CustomBox

# Local imports
from cowbat.sistr import (
    _find_assembly_file,
    _get_reference_genus,
    _load_sistr_result,
    _normalize_result_value,
    _process_sample,
    _run_sistr_command,
    _set_metadata_attributes,
    _store_result,
    _write_combined_report,
    _write_sample_report,
)


def test_load_sistr_result_accepts_list_and_rejects_empty_list(tmp_path):
    """Load the first JSON result object from SISTR output."""
    result_file = tmp_path / 'result.json'
    result_file.write_text(json.dumps([{'serovar': 'Enteritidis'}]))
    assert _load_sistr_result(json_output=str(result_file)) == {
        'serovar': 'Enteritidis'
    }

    result_file.write_text('[]')
    try:
        _load_sistr_result(json_output=str(result_file))
    except ValueError as error:
        assert 'no result objects' in str(error)
    else:
        raise AssertionError('Expected empty SISTR output to fail')


def test_store_result_uses_sample_name_and_normalizes_values():
    """Store all SISTR fields while making the report joinable by sample."""
    sample = CustomBox({'name': 'sample1', 'sistr': CustomBox()})
    row = _store_result(
        result={'genome': 'input.fasta', 'serovar': None, 'h1': ['a', 'b']},
        sample=sample,
    )

    assert row[0] == 'sample1'
    assert sample.sistr.sistr_genome == 'input.fasta'
    assert sample.sistr.serovar == 'NA'
    assert _normalize_result_value({'b': 2, 'a': 1}) == '{"a":1,"b":2}'


def test_load_sistr_result_accepts_dict_and_rejects_invalid_shapes(tmp_path):
    """Accept object output and reject scalar or non-object list results."""
    result_file = tmp_path / 'result.json'
    result_file.write_text(json.dumps({'serovar': 'Typhi'}))
    assert _load_sistr_result(json_output=str(result_file)) == {
        'serovar': 'Typhi'
    }

    for value, message in [(42, 'list or dictionary'), ([1], 'first SISTR')]:
        result_file.write_text(json.dumps(value))
        with patch('builtins.open', wraps=open):
            try:
                _load_sistr_result(json_output=str(result_file))
            except (TypeError, ValueError) as error:
                assert message in str(error)
            else:
                raise AssertionError('Expected invalid JSON shape to fail')


def test_normalize_result_value_handles_scalar_and_structured_values():
    """Normalize booleans, whitespace, empty strings, and collections."""
    assert _normalize_result_value(True) == 'True'
    assert _normalize_result_value(None) == 'NA'
    assert _normalize_result_value('a\tb\r\nc') == 'a b  c'
    assert _normalize_result_value('') == 'NA'
    assert _normalize_result_value(['b', 'a']) == '["b","a"]'
    assert _normalize_result_value(('a', 'b')) == '["a","b"]'


def test_sistr_metadata_and_genus_fallbacks(tmp_path):
    """Build output paths and read current, legacy, and top-level genus fields."""
    assembly = tmp_path / 'assembly.fa'
    assembly.write_text('>contig\nACGT\n')
    sample = CustomBox({
        'name': 'sample1',
        'general': {'output_directory': str(tmp_path / 'output')},
    })
    _set_metadata_attributes(assembly_file=str(assembly), sample=sample)
    assert sample.sistr.status == 'prepared'
    assert sample.sistr.assembly_file == str(assembly)
    assert sample.sistr.json_output.endswith('sample1.json')

    assert _get_reference_genus(sample=CustomBox(
        general={'referencegenus': ' Salmonella '}
    )) == 'Salmonella'
    assert _get_reference_genus(sample=CustomBox(
        general={'closestrefseqgenus': 'Salmonella'}
    )) == 'Salmonella'
    assert _get_reference_genus(sample=CustomBox(
        general_reference_genus='Salmonella'
    )) == 'Salmonella'


def test_find_assembly_file_prefers_metadata_and_rejects_ambiguous_fallback(
    tmp_path
):
    """Use explicit assemblies first and ignore ambiguous filesystem matches."""
    assembly = tmp_path / 'assembly.fa'
    assembly.write_text('>contig\nACGT\n')
    sample = CustomBox({
        'general': {
            'best_assembly_file': str(assembly),
            'output_directory': str(tmp_path),
        }
    })
    assert _find_assembly_file(sample=sample) == str(assembly.resolve())

    sample.general.best_assembly_file = 'NA'
    second = tmp_path / 'second_assembly.fa'
    second.write_text('>contig\nACGT\n')
    assert _find_assembly_file(sample=sample) is None


def test_process_sample_skips_non_salmonella():
    """Do not run SISTR for samples outside the Salmonella genus."""
    sample = CustomBox({
        'name': 'sample1',
        'general': {'reference_genus': 'Escherichia'},
    })
    result = _process_sample(
        log_file='log', logger=logging.getLogger('sistr'), sample=sample,
        threads=1,
    )
    assert result is None
    assert sample.sistr.status == 'skipped'


def test_write_sistr_reports(tmp_path):
    """Write sample and combined SISTR TSV headers and rows."""
    row = ['sample1'] + ['NA'] * 13
    sample_report = tmp_path / 'sample.tsv'
    combined_report = tmp_path / 'combined.tsv'
    _write_sample_report(report=str(sample_report), row=row)
    _write_combined_report(report=str(combined_report), rows=[row])

    assert len(sample_report.read_text().splitlines()) == 2
    assert len(combined_report.read_text().splitlines()) == 2


def test_run_sistr_command_passes_shell_string(tmp_path):
    """Pass SISTR arguments intact to the shell-based subprocess helper."""
    json_output = tmp_path / 'result.json'
    command = [
        'sistr', '-f', 'json', '-o', str(json_output),
        str(tmp_path / 'assembly with spaces.fasta'),
    ]
    sample = CustomBox({
        'name': 'sample1',
        'sistr': {'json_output': str(json_output)},
        'commands': {'sistr': command},
    })

    def create_result(*, command):
        json_output.write_text('{}', encoding='utf-8')
        return 'out', 'err'

    with patch(
        'cowbat.sistr.run_subprocess',
        side_effect=create_result,
    ) as run, patch('cowbat.sistr.write_to_log_files'):
        _run_sistr_command(
            log_file='run.log',
            logger=logging.getLogger('sistr'),
            sample=sample,
        )

    run.assert_called_once_with(command=shlex.join(command))
