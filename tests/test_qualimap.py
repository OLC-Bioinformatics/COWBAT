"""Unit tests for Qualimap parsing and command preparation."""

# Standard library imports
import logging

# Third-party imports
from olctools.accessoryFunctions.metadata import CustomBox

# Local imports
from cowbat.qualimap import (
    _construct_qualimap_command,
    _initialize_sample_qualimap,
    _is_valid_sample,
    _parse_report_file,
    _update_sample_with_qualimap_dict,
    qualimap_analyze,
)


def test_qualimap_analyze_sanitizes_key_and_value():
    """Normalize Qualimap's human-readable key/value lines."""
    assert qualimap_analyze(
        line="number of mapped reads = 1,234\n"
    ) == ('MappedReads', '1234')
    assert qualimap_analyze(line='not a metric\n') == (None, None)


def test_parse_report_file_extracts_metrics_and_contig_coverage(tmp_path):
    """Parse metrics and coverage rows while ignoring malformed rows."""
    report = tmp_path / 'genome_results.txt'
    report.write_text(
        'number of mapped reads = 1,234\n'
        'mean coverage = 40.238X\n'
        'Coverage per contig\n'
        'header\tcontig1\t100\t200\t40X\t2X\n'
        'malformed\n'
    )
    sample = CustomBox({
        'name': 'sample1',
        'qualimap': CustomBox(
            report_file=str(report), length={}, bases={}, coverage={},
            std_dev={}
        ),
    })

    result = _parse_report_file(
        logger=logging.getLogger('qualimap'), sample=sample
    )

    assert result == {'MappedReads': '1234', 'MeanCoverage': '40.238X'}
    assert sample.qualimap.coverage['contig1'] == '40X'


def test_initialize_and_validate_qualimap_sample(tmp_path):
    """Initialize paths and construct the expected Qualimap command."""
    sample = CustomBox({
        'name': 'sample1',
        'general': CustomBox(
            output_directory=str(tmp_path), best_assembly_file='assembly.fasta'
        ),
        'quast': CustomBox(sorted_bam='sample.sorted.bam'),
        'commands': CustomBox(),
    })

    _initialize_sample_qualimap(sample=sample)
    assert _is_valid_sample(sample=sample) is True
    assert _construct_qualimap_command(sample=sample) == (
        f'qualimap bamqc -bam sample.sorted.bam '
        f'-outdir {tmp_path}/qualimap'
    )

    _update_sample_with_qualimap_dict(
        qualimap_dict={'MeanCoverage': '40X'}, sample=sample
    )
    assert sample.qualimap.MeanCoverage == '40'
