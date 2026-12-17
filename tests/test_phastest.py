"""Unit tests for PHASTEST orchestration helpers."""

# Standard library imports
import logging
import os
from unittest.mock import patch

# Third-party imports
from olctools.accessoryFunctions.metadata import CustomBox

# Local imports
from cowbat.phastest import (
    _build_compose_command,
    _container_name,
    _directory_has_files,
    _find_assembly_file,
    _is_valid_assembly_path,
    phastest,
)


def test_container_name_and_compose_command():
    """Create safe container names and include optional analysis flags."""
    assert _container_name(sample_name='sample A/1') == 'phastest-sample-A-1'
    sample = CustomBox({
        'name': 'sample1',
        'phastest': CustomBox(
            container_name='phastest-sample1',
            staged_assembly='/inputs/sample1.fasta',
            mode='deep',
            phage_only=True,
            compose_path='/docker-compose.yml',
        ),
    })

    command = _build_compose_command(
        compose_path=sample.phastest.compose_path,
        sample=sample,
    )

    assert command[-4:] == ['--yes', '-m', 'deep', '--phage-only']
    assert '/inputs/sample1.fasta' not in command
    assert command[command.index('-s') + 1] == 'sample1.fasta'


def test_find_assembly_file_and_path_validation(tmp_path):
    """Find the sole assembly candidate and reject empty or sentinel paths."""
    assembly = tmp_path / 'sample_assembly.fasta'
    assembly.write_text('>contig\nACGT\n')
    sample = CustomBox({
        'name': 'sample1',
        'general': CustomBox(output_directory=str(tmp_path)),
    })

    assert _find_assembly_file(sample=sample) == str(assembly)
    assert _is_valid_assembly_path(value=str(assembly))
    assert not _is_valid_assembly_path(value='ND')
    assert not _is_valid_assembly_path(value=tmp_path / 'missing.fasta')
    assert _directory_has_files(path=str(tmp_path))


def test_phastest_skips_sample_without_assembly(tmp_path):
    """Write a skipped inventory row when no assembly is available."""
    app_path = tmp_path / 'phastest-app'
    (app_path / 'DB').mkdir(parents=True)
    (app_path / 'JOBS').mkdir()
    (app_path / 'sub_programs' / 'ncbi-blast-2.3.0+').mkdir(
        parents=True
    )
    compose_path = tmp_path / 'docker-compose.yml'
    compose_path.write_text('services: {}\n')
    sample = CustomBox({
        'name': 'sample1',
        'general': CustomBox(output_directory=str(tmp_path / 'sample')),
    })
    report_path = tmp_path / 'reports'

    result = phastest(
        log_file='log',
        logger=logging.getLogger('phastest'),
        metadata=[sample],
        report_path=str(report_path),
        threads=1,
        phastest_app_path=str(app_path),
        compose_path=str(compose_path),
    )

    assert result == [sample]
    assert sample.phastest.status == 'skipped'
    assert sample.phastest.reason == 'No valid assembly FASTA was available.'
    assert (report_path / 'phastest.tsv').exists()


def test_phastest_reuses_results_and_creates_archive(tmp_path):
    """Reuse populated results and create the run-level completed row."""
    app_path = tmp_path / 'phastest-app'
    (app_path / 'DB').mkdir(parents=True)
    (app_path / 'JOBS').mkdir()
    (app_path / 'sub_programs' / 'ncbi-blast-2.3.0+').mkdir(
        parents=True
    )
    compose_path = tmp_path / 'docker-compose.yml'
    compose_path.write_text('services: {}\n')
    assembly = tmp_path / 'sample.fasta'
    assembly.write_text('>contig\nACGT\n')
    output = tmp_path / 'sample-output'
    results = output / 'phastest' / 'results'
    results.mkdir(parents=True)
    (results / 'summary.txt').write_text('complete\n')
    sample = CustomBox({
        'name': 'sample1',
        'general': CustomBox(
            output_directory=str(output),
            bestassemblyfile=str(assembly),
        ),
    })

    with patch('cowbat.phastest.run_subprocess') as mocked_run:
        phastest(
            log_file='log',
            logger=logging.getLogger('phastest'),
            metadata=[sample],
            report_path=str(tmp_path / 'reports'),
            threads=1,
            phastest_app_path=str(app_path),
            compose_path=str(compose_path),
        )

    mocked_run.assert_not_called()
    assert sample.phastest.status == 'complete'
    assert sample.phastest.result_file_count == 1
    assert (output / 'phastest' / 'sample1_phastest.zip').exists()
    report = (tmp_path / 'reports' / 'phastest.tsv').read_text()
    assert 'sample1\tcomplete' in report


def test_phastest_force_removes_and_replaces_results(tmp_path):
    """Force mode removes stale results before copying a fresh job tree."""
    app_path = tmp_path / 'phastest-app'
    (app_path / 'DB').mkdir(parents=True)
    (app_path / 'JOBS').mkdir()
    (app_path / 'sub_programs' / 'ncbi-blast-2.3.0+').mkdir(
        parents=True
    )
    compose_path = tmp_path / 'docker-compose.yml'
    compose_path.write_text('services: {}\n')
    assembly = tmp_path / 'sample.fasta'
    assembly.write_text('>contig\nACGT\n')
    output = tmp_path / 'sample-output'
    results = output / 'phastest' / 'results'
    results.mkdir(parents=True)
    (results / 'stale.txt').write_text('stale')
    sample = CustomBox({
        'name': 'sample1',
        'general': CustomBox(
            output_directory=str(output),
            bestassemblyfile=str(assembly),
        ),
    })

    def create_job(*, sample, **kwargs):
        os.makedirs(sample.phastest.job_dir, exist_ok=True)
        with open(
            os.path.join(sample.phastest.job_dir, 'fresh.txt'),
            'w',
            encoding='utf-8',
        ) as handle:
            handle.write('fresh')

    with patch(
        'cowbat.phastest._run_phastest', side_effect=create_job
    ) as mocked_run:
        phastest(
            log_file='log',
            logger=logging.getLogger('phastest'),
            metadata=[sample],
            report_path=str(tmp_path / 'reports'),
            threads=1,
            phastest_app_path=str(app_path),
            compose_path=str(compose_path),
            force=True,
        )

    mocked_run.assert_called_once()
    assert not (results / 'stale.txt').exists()
    assert (results / 'fresh.txt').read_text() == 'fresh'
    assert sample.phastest.result_file_count == 1
