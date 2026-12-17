"""Unit tests for Teacup raw-read virulence screening."""

# Standard library imports
import logging
import shlex
from unittest.mock import patch

# Third-party imports
import pytest

# Third-party imports
from olctools.accessoryFunctions.metadata import CustomBox

# Local imports
from cowbat.teacup_cleanup import cleanup_intermediate_files, _should_remove
from cowbat.virulence import (
    _prepare_database,
    _process_sample,
    _parse_results,
    _validate_percentage,
)


def test_parse_virulence_results(tmp_path):
    """Parse KMA results into legacy virulence fields."""
    report = tmp_path / 'virulence.res'
    report.write_text(
        'template\tScore\tX\tX\tIdentity\tCoverage\tX\tX\tDepth\tX\tP\n'
        '>eae:42:AF071034:1\t100\t0\t0\t99.9\t88\t0\t0\t12.5\t0\t1e-20\n'
    )

    hits = _parse_results(
        annotations={'eae': 'Intimin'},
        coverage_cutoff=60,
        identity_cutoff=90,
        report=str(report),
    )

    assert hits[0]['gene'] == 'eae'
    assert hits[0]['subtype'] == '42'
    assert hits[0]['accession'] == 'AF071034'
    assert hits[0]['description'] == 'Intimin'


def test_cleanup_preserves_reports_and_paired_reads(tmp_path):
    """Remove intermediates without deleting restart inputs or reports."""
    output = tmp_path / 'sample'
    output.mkdir()
    (output / 'temporary.bam').write_text('temporary')
    (output / 'sample_R1_trimmed_corrected.fastq.gz').write_text('reads')
    (output / 'virulence.csv').write_text('report')
    sample = CustomBox({
        'name': 'sample1',
        'general': CustomBox(output_directory=str(output)),
    })

    cleanup_intermediate_files(
        logger=logging.getLogger(__name__),
        metadata=[sample],
    )

    assert not (output / 'temporary.bam').exists()
    assert (output / 'sample_R1_trimmed_corrected.fastq.gz').exists()
    assert (output / 'virulence.csv').exists()


def test_parse_virulence_filters_and_selects_best_hit(tmp_path):
    """Reject below-cutoff hits and retain the strongest hit per gene."""
    report = tmp_path / 'virulence.res'
    report.write_text(
        'template\tScore\tX\tX\tIdentity\tCoverage\tX\tX\tDepth\tX\tP\n'
        'eae:1:A:1\t200\t0\t0\t98\t90\t0\t0\t10\t0\t1e-10\n'
        'eae:2:B:1\t300\t0\t0\t99\t90\t0\t0\t10\t0\t1e-10\n'
        'stx1:1:C:1\t500\t0\t0\t89\t99\t0\t0\t50\t0\t1e-10\n'
    )

    hits = _parse_results(
        annotations={},
        coverage_cutoff=60,
        identity_cutoff=90,
        report=str(report),
    )

    assert [(hit['gene'], hit['template']) for hit in hits] == [
        ('eae', 'eae:2:B:1')
    ]


def test_cleanup_preserves_analysis_directories(tmp_path):
    """Do not remove intermediate files from coregenome or prophages."""
    output = tmp_path / 'sample'
    for name in ('coregenome', 'prophages'):
        directory = output / name
        directory.mkdir(parents=True)
        (directory / 'temporary.bam').write_text('keep')
    sample = CustomBox({
        'name': 'sample1',
        'general': CustomBox(output_directory=str(output)),
    })

    cleanup_intermediate_files(
        logger=logging.getLogger(__name__),
        metadata=[sample],
    )

    assert (output / 'coregenome' / 'temporary.bam').exists()
    assert (output / 'prophages' / 'temporary.bam').exists()


def test_cleanup_skips_missing_directories_and_protected_names(tmp_path):
    """Ignore absent sample directories and protected intermediate names."""
    missing = CustomBox({
        'name': 'missing',
        'general': CustomBox(output_directory=str(tmp_path / 'missing')),
    })
    cleanup_intermediate_files(
        logger=logging.getLogger(__name__), metadata=[missing]
    )

    import re
    patterns = tuple(re.compile(pattern) for pattern in (
        r'\.fastq(?:\.gz)?$', r'\.bam$', r'\.bai$', r'\.bt2$',
        r'\.tab$', r'^before', r'^baitedtargets', r'\.fastg$',
        r'\.gfa$', r'\.sam$',
    ))
    assert _should_remove(
        filename='sample_trimmed_corrected.fastq.gz',
        directory=str(tmp_path), patterns=patterns
    ) is False
    assert _should_remove(
        filename='temporary.bam',
        directory=str(tmp_path / 'coregenome'), patterns=patterns
    ) is False


def test_cleanup_handles_remove_errors(tmp_path):
    """Continue cleanup when an intermediate file cannot be removed."""
    output = tmp_path / 'sample'
    output.mkdir()
    (output / 'temporary.bam').write_text('temporary')
    sample = CustomBox({
        'name': 'sample1',
        'general': CustomBox(output_directory=str(output)),
    })

    with patch('cowbat.teacup_cleanup.os.remove',
               side_effect=OSError('permission denied')):
        cleanup_intermediate_files(
            logger=logging.getLogger(__name__), metadata=[sample]
        )


@pytest.mark.parametrize('name, value', [
    ('identity_cutoff', -1),
    ('coverage_cutoff', 101),
])
def test_validate_percentage_rejects_invalid_cutoffs(name, value):
    """Reject KMA thresholds outside the inclusive percentage range."""
    with pytest.raises(ValueError, match=name):
        _validate_percentage(name, value)


def test_prepare_database_combines_fasta_and_builds_index(tmp_path):
    """Build a combined virulence FASTA and KMA index when absent."""
    database = tmp_path / 'virulence'
    database.mkdir()
    (database / 'targets.tfa').write_text('>eae:1:A:1\nACGT\n')
    (database / 'notes.txt').write_text('eae:Intimin\n')

    def fake_run_subprocess(*, command):
        command = shlex.split(command)
        prefix = command[command.index('-o') + 1]
        (tmp_path / 'virulence' / 'virulence_kma.name').write_text('index')
        return '', ''

    with patch('cowbat.virulence.run_subprocess', side_effect=fake_run_subprocess):
        result = _prepare_database(
            database_path=str(database),
            logger=logging.getLogger(__name__),
        )

    assert result['annotations'] == {'eae': 'Intimin'}
    assert 'eae:1:A:1' in (database / 'combinedtargets.fasta').read_text()
    assert result['index_prefix'].endswith('virulence_kma')


def test_process_sample_skips_without_paired_reads():
    """Do not invoke KMA when corrected paired reads are unavailable."""
    sample = CustomBox({
        'name': 'sample1',
        'general': CustomBox(trimmed_corrected_fastq_files=[]),
    })

    rows, details = _process_sample(
        coverage_cutoff=60,
        database={'annotations': {}, 'combined_fasta': '',
                  'index_prefix': ''},
        identity_cutoff=90,
        log_file='log',
        logger=logging.getLogger(__name__),
        sample=sample,
        threads=1,
    )

    assert rows == []
    assert details == []
    assert sample.virulence.status == 'skipped'


def test_process_sample_reuses_existing_kma_report(tmp_path):
    """Parse an existing KMA report without rerunning the command."""
    output = tmp_path / 'sample'
    output.mkdir()
    virulence_output = output / 'virulence'
    virulence_output.mkdir()
    report = virulence_output / 'virulence.res'
    report.write_text(
        'template\tScore\tX\tX\tIdentity\tCoverage\tX\tX\tDepth\tX\tP\n'
        'eae:1:A:1\t100\t0\t0\t99\t80\t0\t0\t4\t0\t1e-5\n'
    )
    sample = CustomBox({
        'name': 'sample1',
        'general': CustomBox(
            output_directory=str(output),
            trimmed_corrected_fastq_files=['r1.fastq.gz', 'r2.fastq.gz'],
        ),
    })
    database = {
        'annotations': {'eae': 'Intimin'},
        'combined_fasta': 'combinedtargets.fasta',
        'index_prefix': 'virulence_kma',
    }

    with patch('cowbat.virulence.run_subprocess') as mocked_run:
        rows, details = _process_sample(
            coverage_cutoff=60,
            database=database,
            identity_cutoff=90,
            log_file='log',
            logger=logging.getLogger(__name__),
            sample=sample,
            threads=1,
        )

    mocked_run.assert_not_called()
    assert rows[0][1:3] == ['eae', '1']
    assert details[0][1] == 'eae:1:A:1'
    assert sample.virulence.results == {'eae:1:A:1': '99.00'}
    assert sample.virulence.status == 'complete'


def test_process_sample_quotes_kma_command(tmp_path):
    """Execute KMA with a safely quoted shell command."""
    output = tmp_path / 'sample output'
    output.mkdir()
    sample = CustomBox({
        'name': 'sample1',
        'general': CustomBox(
            output_directory=str(output),
            trimmed_corrected_fastq_files=[
                'forward reads.fastq.gz', 'reverse reads.fastq.gz',
            ],
        ),
    })
    command_holder = {}

    def fake_run_subprocess(*, command):
        command_holder['command'] = command
        report = output / 'virulence' / 'virulence.res'
        report.write_text(
            'template\tScore\tX\tX\tIdentity\tCoverage\tX\tX\tDepth\tX\tP\n'
            'eae:1:A:1\t100\t0\t0\t99\t80\t0\t0\t4\t0\t1e-5\n'
        )
        return '', ''

    with (
        patch('cowbat.virulence.run_subprocess',
              side_effect=fake_run_subprocess),
        patch('cowbat.virulence.write_to_log_files'),
    ):
        _process_sample(
            coverage_cutoff=60,
            database={
                'annotations': {'eae': 'Intimin'},
                'combined_fasta': 'combined targets.fasta',
                'index_prefix': 'database index',
            },
            identity_cutoff=90,
            log_file='log',
            logger=logging.getLogger(__name__),
            sample=sample,
            threads=1,
        )

    assert command_holder['command'] == shlex.join(
        sample.commands.virulence
    )