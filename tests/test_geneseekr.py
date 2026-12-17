"""Unit tests for GeneSeekr parsing helpers."""

# Standard library imports
import logging
import shlex
from pathlib import Path
from unittest.mock import patch

# Third-party imports
from olctools.accessoryFunctions.metadata import CustomBox

# Local imports
from cowbat.geneseekr import (
    _ensure_genus_database,
    _make_unique_identifier,
    _parse_results,
    _run_kma_command,
    _sanitize_identifier,
    _split_template_target,
)


def test_gene_identifier_helpers():
    """Normalize identifiers and preserve uniqueness deterministically."""
    assert _sanitize_identifier(value='gene|variant 1') == 'gene-variant-1'
    assert _make_unique_identifier(
        identifier='gene', used_ids={'gene', 'gene-dup2'}
    ) == 'gene-dup3'
    assert _split_template_target(
        target_names={'eae', 'eae_long'},
        template='eae_long_variant_1',
    ) == 'eae_long'


def test_parse_results_filters_and_selects_best_target_hit(tmp_path):
    """Retain passing hits and keep the strongest hit per target."""
    report = tmp_path / 'geneseekr.res'
    report.write_text(
        'template\tScore\tX\tLength\tIdentity\tCoverage\tQI\tQC\tDepth\tX\tP\n'
        'eae_a\t100\t0\t10\t98\t80\t99\t90\t4\t0\t1e-5\n'
        'eae_b\t200\t0\t10\t99\t80\t99\t90\t4\t0\t1e-5\n'
        'stx_a\t300\t0\t10\t89\t90\t99\t90\t4\t0\t1e-5\n'
    )
    sample = CustomBox({
        'name': 'sample1',
        'geneseekr': CustomBox(
            target_names=['eae', 'stx'],
            report=str(report),
        ),
    })

    _parse_results(
        coverage_cutoff=60,
        identity_cutoff=90,
        logger=logging.getLogger('geneseekr'),
        sample=sample,
    )

    assert len(sample.geneseekr.passing_hits) == 2
    assert sample.geneseekr.best_hits['eae'][0]['template'] == 'eae_b'
    assert sample.geneseekr.best_hits['stx'] == []


def test_ensure_genus_database_indexes_with_shell_command(tmp_path):
    """Create the normalized target index using a shell command string."""
    genus_path = tmp_path / 'Escherichia'
    genus_path.mkdir()
    (genus_path / 'eae.fasta').write_text(
        '>variant 1\nACGT\n',
        encoding='utf-8',
    )

    def create_index(*, command):
        parts = shlex.split(command)
        index_prefix = Path(parts[parts.index('-o') + 1])
        for suffix in ('.name', '.comp.b', '.length.b', '.seq.b'):
            Path(f'{index_prefix}{suffix}').write_text(
                'index',
                encoding='utf-8',
            )
        return 'out', 'err'

    with patch(
        'cowbat.geneseekr.run_subprocess',
        side_effect=create_index,
    ) as run:
        database = _ensure_genus_database(
            genus_path=str(genus_path),
            logger=logging.getLogger('geneseekr'),
        )

    assert database['index_prefix'] == str(
        genus_path / 'combined_targets'
    )
    run.assert_called_once_with(command=shlex.join([
        'kma',
        'index',
        '-i',
        str(genus_path / 'combined_targets.fasta'),
        '-o',
        str(genus_path / 'combined_targets'),
    ]))


def test_run_kma_command_passes_shell_string(tmp_path):
    """Pass GeneSeekr KMA arguments intact to the shell helper."""
    report = tmp_path / 'geneseekr.res'
    command = ['kma', '-ipe', 'reads with spaces.fastq', '-o', str(report)]
    sample = CustomBox({
        'name': 'sample1',
        'geneseekr': {'report': str(report)},
        'commands': {'geneseekr': command},
    })

    def create_report(*, command):
        report.write_text('report', encoding='utf-8')
        return 'out', 'err'

    with patch(
        'cowbat.geneseekr.run_subprocess',
        side_effect=create_report,
    ) as run, patch('cowbat.geneseekr.write_to_log_files'):
        _run_kma_command(
            log_file='run.log',
            logger=logging.getLogger('geneseekr'),
            sample=sample,
        )

    run.assert_called_once_with(command=shlex.join(command))
