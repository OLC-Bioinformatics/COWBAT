"""Unit tests for ResFinder parsing and report helpers."""

# Standard library imports
import logging
import shlex
from unittest.mock import patch

# Third-party imports
from olctools.accessoryFunctions.metadata import CustomBox
import pytest

# Local imports
from cowbat.resfinder import (
    _build_pipeline_results,
    _detail_row,
    _find_database_path,
    _load_phenotype_map,
    _prepare_database,
    _find_phenotype,
    _parse_kma_results,
    _process_sample,
    _parse_template_name,
    _select_best_hits,
    _run_kma,
    _set_skipped,
    _validate_percentage,
)


def test_parse_template_name_and_phenotype_lookup():
    """Parse common identifiers and prefer specific phenotype keys."""
    assert _parse_template_name(template='bla_CTX-M_15_AB123_1') == (
        'bla_CTX-M', '15'
    )
    assert _parse_template_name(template='qnrS') == ('qnrS', '')
    assert _find_phenotype(
        gene='bla_CTX-M',
        phenotype_map={'BLA_CTX-M': 'cephalosporin resistance'},
        template='bla_CTX-M_15_AB123_1',
    ) == 'cephalosporin resistance'


def test_parse_kma_results_filters_and_maps_annotations(tmp_path):
    """Retain passing KMA hits and attach class and phenotype metadata."""
    report = tmp_path / 'resfinder.res'
    report.write_text(
        'template\tScore\tX\tX\tIdentity\tCoverage\tX\tX\tDepth\tX\tP\n'
        '#bla_CTX-M_15_AB123_1\t100\t0\t0\t99\t80\t0\t0\t4\t0\t1e-5\n'
        'qnrS\t100\t0\t0\t89\t90\t0\t0\t4\t0\t1e-5\n'
    )

    hits = _parse_kma_results(
        class_map={'bla_CTX-M_15_AB123_1': 'beta-lactam'},
        coverage_cutoff=60,
        identity_cutoff=90,
        phenotype_map={'bla_CTX-M': 'cephalosporin resistance'},
        report=str(report),
    )

    assert len(hits) == 1
    assert hits[0]['display_gene'] == 'bla_CTX-M_15'
    assert hits[0]['resistance_class'] == 'beta-lactam'
    assert hits[0]['phenotype'] == 'cephalosporin resistance'


def test_select_best_hits_keeps_ties_and_pipeline_results():
    """Keep equal best alleles and format legacy pipeline results."""
    hits = [
        {
            'gene': 'bla', 'allele': '1', 'display_gene': 'bla_1',
            'resistance_class': 'beta-lactam', 'phenotype': 'resistance',
            'identity': 99, 'coverage': 90, 'score': 100, 'depth': 4,
        },
        {
            'gene': 'bla', 'allele': '2', 'display_gene': 'bla_2',
            'resistance_class': 'beta-lactam', 'phenotype': 'resistance',
            'identity': 99, 'coverage': 90, 'score': 100, 'depth': 4,
        },
        {
            'gene': 'tet', 'allele': '1', 'display_gene': 'tet_1',
            'resistance_class': 'tetracycline', 'phenotype': 'ND',
            'identity': 98, 'coverage': 90, 'score': 90, 'depth': 3,
        },
    ]

    selected = _select_best_hits(hits=hits)
    results = _build_pipeline_results(hits=selected)

    assert [hit['display_gene'] for hit in selected] == [
        'bla_1', 'bla_2', 'tet_1'
    ]
    assert results['beta-lactam'] == ['bla_1 (99.0%)', 'bla_2 (99.0%)']
    assert results['tetracycline'] == ['tet_1 (98.0%)']


def test_process_sample_reuses_existing_kma_report(tmp_path):
    """Parse a saved KMA report without invoking KMA again."""
    output = tmp_path / 'sample'
    result_dir = output / 'resfinder'
    result_dir.mkdir(parents=True)
    (result_dir / 'resfinder.res').write_text(
        'template\tScore\tX\tX\tIdentity\tCoverage\tX\tX\tDepth\tX\tP\n'
        'bla_CTX-M_15_AB123_1\t100\t0\t0\t99\t80\t0\t0\t4\t0\t1e-5\n'
    )
    sample = CustomBox({
        'name': 'sample1',
        'general': CustomBox(
            output_directory=str(output),
            trimmed_corrected_fastq_files=['r1.fastq.gz', 'r2.fastq.gz'],
        ),
    })
    database = {
        'class_map': {'bla_CTX-M_15_AB123_1': 'beta-lactam'},
        'combined_fasta': 'combinedtargets.fasta',
        'index_prefix': 'combinedtargets_kma',
        'phenotype_map': {'bla_CTX-M': 'cephalosporin resistance'},
    }

    with patch('cowbat.resfinder.run_subprocess') as mocked_run:
        detail_rows, summary_row = _process_sample(
            coverage_cutoff=60,
            database=database,
            identity_cutoff=90,
            log_file='log',
            logger=logging.getLogger('resfinder'),
            sample=sample,
            threads=1,
        )

    mocked_run.assert_not_called()
    assert detail_rows[0][1:5] == [
        'bla_CTX-M', '15', 'beta-lactam', 'cephalosporin resistance'
    ]
    assert summary_row == [
        'sample1', 'bla_CTX-M_15', 'beta-lactam',
        'cephalosporin resistance',
    ]
    assert sample.resfinder.status == 'complete'


def test_run_kma_quotes_command_and_checks_output(tmp_path):
    """Run KMA with a safely quoted shell command."""
    output = tmp_path / 'sample output'
    output.mkdir()
    report = output / 'resfinder.res'
    command = [
        'kma', '-ipe', 'forward reads.fastq.gz', 'reverse reads.fastq.gz',
        '-o', str(output / 'resfinder'),
    ]
    sample = CustomBox({
        'name': 'sample1',
        'resfinder': CustomBox(kma_report=str(report)),
        'commands': CustomBox(resfinder=command),
    })

    def fake_run_subprocess(*, command):
        assert command == shlex.join(sample.commands.resfinder)
        report.write_text('KMA output')
        return '', ''

    with (
        patch('cowbat.resfinder.run_subprocess',
              side_effect=fake_run_subprocess) as mocked_run,
        patch('cowbat.resfinder.write_to_log_files') as mocked_log,
    ):
        _run_kma(
            log_file='log',
            logger=logging.getLogger('resfinder'),
            sample=sample,
        )

    mocked_run.assert_called_once()
    mocked_log.assert_called_once()


def test_prepare_database_builds_fasta_index_and_annotations(tmp_path):
    """Build missing ResFinder database artifacts and load annotations."""
    database = tmp_path / 'resfinder db'
    database.mkdir()
    (database / 'beta_lactam.tfa').write_text(
        '>bla_CTX-M_15_AB123_1\nACGT\n'
    )
    (database / 'phenotypes.txt').write_text(
        'gene\tphenotype\n'
        'bla_CTX-M\tcephalosporin resistance\n'
    )

    def fake_index(*, command):
        command = shlex.split(command)
        prefix = command[command.index('-o') + 1]
        for suffix in ('.comp.b', '.length.b', '.name', '.seq.b'):
            (database / f'combinedtargets_kma{suffix}').write_text('index')
        return '', ''

    with patch(
        'cowbat.resfinder.run_subprocess', side_effect=fake_index
    ) as mocked_run:
        result = _prepare_database(
            database_path=str(database),
            logger=logging.getLogger('resfinder'),
        )

    mocked_run.assert_called_once()
    expected_command = shlex.join([
        'kma',
        'index',
        '-i',
        str(database / 'combinedtargets.fasta'),
        '-o',
        str(database / 'combinedtargets_kma'),
    ])
    mocked_run.assert_called_once_with(command=expected_command)
    assert result['class_map'] == {
        'bla_CTX-M_15_AB123_1': 'beta_lactam'
    }
    assert result['phenotype_map']['bla_CTX-M'] == (
        'cephalosporin resistance'
    )
    assert (database / 'combinedtargets.fasta').is_file()
    assert result['index_prefix'].endswith('combinedtargets_kma')


def test_resfinder_validation_and_database_lookup(tmp_path):
    """Validate cutoff bounds and support alternate database capitalization."""
    with pytest.raises(ValueError, match='between 0 and 100'):
        _validate_percentage(name='identity_cutoff', value=101)
    with pytest.raises(ValueError, match='between 0 and 100'):
        _validate_percentage(name='coverage_cutoff', value=-1)

    database = tmp_path / 'ResFinder'
    database.mkdir()
    assert _find_database_path(reference_file_path=str(tmp_path)) == str(database)
    with pytest.raises(FileNotFoundError, match='database directory'):
        _find_database_path(reference_file_path=str(tmp_path / 'missing'))


def test_load_phenotypes_skips_headers_comments_and_empty_fields(tmp_path):
    """Load both phenotype layouts while ignoring non-data rows."""
    (tmp_path / 'phenotypes.txt').write_text(
        '# comment\n'
        'gene\tphenotype\n'
        'bla\tAmpicillin\t\tBeta-lactam\n'
        'single\n'
    )
    result = _load_phenotype_map(database_path=str(tmp_path))
    assert result['bla'] == 'Ampicillin; Beta-lactam'


def test_process_sample_skips_unpaired_reads(tmp_path):
    """Record a skipped result when corrected reads are not paired."""
    sample = CustomBox({
        'name': 'sample1',
        'general': {
            'trimmed_corrected_fastq_files': ['only_R1.fastq.gz'],
            'output_directory': str(tmp_path),
        },
    })
    detail_rows, summary = _process_sample(
        coverage_cutoff=60,
        database={},
        identity_cutoff=90,
        log_file='log',
        logger=logging.getLogger('resfinder'),
        sample=sample,
        threads=1,
    )

    assert detail_rows == []
    assert summary == ['sample1', 'ND', 'ND', 'ND']
    assert sample.resfinder.status == 'skipped'


def test_detail_row_and_set_skipped_format_legacy_values():
    """Format detailed hit fields and initialize skipped metadata."""
    hit = {
        'gene': 'bla', 'allele': '', 'resistance_class': 'beta-lactam',
        'phenotype': 'ND', 'template': 'bla', 'identity': 99.5,
        'coverage': 88.25, 'depth': 4.0, 'score': 123.4, 'p_value': 0.001,
    }
    assert _detail_row(hit=hit, sample_name='sample1') == [
        'sample1', 'bla', 'NA', 'beta-lactam', 'ND', 'bla', '99.50',
        '88.25', '4.00', '123', '0.001',
    ]
    sample = CustomBox({'name': 'sample1'})
    _set_skipped(reason='no reads', sample=sample)
    assert sample.resfinder.status == 'skipped'
    assert sample.resfinder.reason == 'no reads'


def test_parse_kma_results_rejects_empty_report(tmp_path):
    """Raise a clear error for an empty KMA report."""
    report = tmp_path / 'empty.res'
    report.write_text('')
    with pytest.raises(ValueError, match='Empty ResFinder'):
        _parse_kma_results(
            class_map={}, coverage_cutoff=60, identity_cutoff=90,
            phenotype_map={}, report=str(report),
        )
