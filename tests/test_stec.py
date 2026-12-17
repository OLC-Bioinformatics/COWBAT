"""Unit tests for the Teacup STEC wrapper."""

# Standard library imports
import logging
from types import SimpleNamespace
from unittest.mock import patch

# Third-party imports
from olctools.accessoryFunctions.metadata import CustomBox

# Local imports
from cowbat.stec import (
    _extract_reads_by_name,
    _map_reads_bwa,
    _write_novel_allele_sequences,
    _write_read_names_file,
    stec,
)


def _sample(name, genus, reads=True):
    """Create minimal STEC sample metadata."""
    general = CustomBox(
        reference_genus=genus,
        output_directory='/tmp/cowbat-tests',
        trimmed_corrected_fastq_files=(
            ['r1.fq.gz', 'r2.fq.gz'] if reads else []
        ),
    )
    return CustomBox({'name': name, 'general': general})


def test_stec_skips_non_escherichia_and_missing_database(tmp_path):
    """Skip non-target samples and return unchanged metadata without FASTA."""
    metadata = [
        _sample('salmonella', 'Salmonella'),
        _sample('empty', 'Escherichia', False),
    ]
    with patch('cowbat.stec.glob', return_value=[]):
        result = stec(
            log_file='log',
            logger=logging.getLogger('stec'),
            metadata=metadata,
            reference_file_path=str(tmp_path),
            report_path=str(tmp_path / 'reports'),
            threads=2,
        )

    assert result is metadata
    assert not metadata[0].key_exists('stec')
    assert not metadata[1].key_exists('stec')


def test_stec_runs_helpers_and_persists_profile(tmp_path):
    """Run all STEC helper stages and copy results to sample metadata."""
    metadata = [_sample('sample1', 'Escherichia')]
    sample_dict = {}

    def identity(*, sample_dict, **kwargs):
        return sample_dict

    def add_profile(*, sample_dict):
        sample_dict['sample1']['stx_profiles'] = [
            '1-1185', 'Stx1a', 'Stx2a', 'acrZ', 'adk',
        ]
        return sample_dict

    helper_names = (
        '_bait_reads_bbmap', '_reverse_bait_targets_bbmap',
        '_index_baited_sequences', '_map_allele_sequences_kma',
        '_parse_allele_reports', '_extract_allele_sequence',
        '_extract_kma_mapped_reads', '_write_read_names_file',
        '_extract_reads_by_name', '_map_reads_bwa',
        '_extract_consensus_insertions_and_sequence', '_find_best_hits',
        '_find_duplicate_alleles',
    )
    patches = [patch(f'cowbat.stec.{name}', side_effect=identity)
               for name in helper_names]
    patches.extend([
        patch('cowbat.stec._calculate_stx_profile', side_effect=add_profile),
        patch('cowbat.stec._write_novel_allele_sequences'),
        patch('cowbat.stec._write_report'),
        patch('cowbat.stec.glob', return_value=[str(tmp_path / 'stx.fasta')]),
    ])

    with patches[0] as first_mock:
        active = [first_mock]
        for patcher in patches[1:]:
            active.append(patcher.start())
        try:
            result = stec(
                log_file='log',
                logger=logging.getLogger('stec'),
                metadata=metadata,
                reference_file_path=str(tmp_path),
                report_path=str(tmp_path / 'reports'),
                threads=2,
            )
        finally:
            for patcher in patches[1:]:
                patcher.stop()

    assert result is metadata
    assert metadata[0].stec.stx_profiles == ['Stx1a', 'Stx2a']
    assert metadata[0].stec['stx_profiles'] == ['Stx1a', 'Stx2a']
    assert list(metadata[0].stec.keys()) == ['stx_profiles']
    assert first_mock.called


def test_stec_continues_after_global_runtime_error(tmp_path):
    """Convert a global helper failure into a logged, unchanged result."""
    metadata = [_sample('sample1', 'Escherichia')]
    with patch(
        'cowbat.stec.glob', return_value=[str(tmp_path / 'stx.fasta')]
    ), \
            patch(
                'cowbat.stec._bait_reads_bbmap',
                side_effect=RuntimeError('bait failed'),
            ):
        result = stec(
            log_file='log',
            logger=logging.getLogger('stec'),
            metadata=metadata,
            reference_file_path=str(tmp_path),
            report_path=str(tmp_path / 'reports'),
            threads=2,
        )

    assert result is metadata
    assert not metadata[0].key_exists('stec')


def test_stec_prefers_current_poresippr_database(tmp_path):
    """Prefer the pinned operon reference from the current shiga_toxin DB."""
    metadata = [_sample('sample1', 'Escherichia')]
    expected_fasta = str(
        tmp_path / 'shiga_toxin' / 'PoreSippRDB_240509.fasta'
    )
    with patch('cowbat.stec.os.path.isfile', return_value=True), \
            patch(
                'cowbat.stec._bait_reads_bbmap',
                side_effect=RuntimeError('stop after selecting database'),
            ) as bait_reads:
        stec(
            log_file='log',
            logger=logging.getLogger('stec'),
            metadata=metadata,
            reference_file_path=str(tmp_path),
            report_path=str(tmp_path / 'reports'),
            threads=2,
        )

    assert bait_reads.call_args.kwargs['db_fasta'] == expected_fasta


def test_stec_does_not_use_deprecated_verotoxin_directory(tmp_path):
    """Do not silently substitute the deprecated verotoxin dataset."""
    metadata = [_sample('sample1', 'Escherichia')]
    with patch('cowbat.stec.os.path.isfile', return_value=False), \
            patch('cowbat.stec.glob', return_value=[]), \
            patch('cowbat.stec._bait_reads_bbmap') as bait_reads:
        result = stec(
            log_file='log',
            logger=logging.getLogger('stec'),
            metadata=metadata,
            reference_file_path=str(tmp_path),
            report_path=str(tmp_path / 'reports'),
            threads=2,
        )

    assert result is metadata
    bait_reads.assert_not_called()


def test_stec_read_name_files_sanitize_allele_paths(tmp_path):
    """Use one safe filename for alleles whose identifiers contain slashes."""
    allele = 'O/O157-15-wzy-origin/1-1185'
    sample_dict = {
        'sample1': {
            'kma_sample_db': 'sample_db',
            'output_path': str(tmp_path),
            'mapped_reads': {allele: ['read1', 'read2']},
            'baited_reads': 'baited.fastq.gz',
        }
    }

    _write_read_names_file(sample_dict=sample_dict)

    allele_name = 'O_O157_15_wzy_origin_1_1185'
    read_names_file = tmp_path / allele_name / f'{allele_name}.names'
    assert read_names_file.read_text(encoding='utf-8') == 'read1\nread2\n'

    with patch(
        'cowbat.stec.run_command',
        return_value=SimpleNamespace(stdout='')
    ) as run_command:
        _extract_reads_by_name(sample_dict=sample_dict)

    extracted_reads = (
        tmp_path / allele_name / f'{allele_name}.fastq.gz'
    )
    assert sample_dict['sample1']['extracted_reads'][allele] == str(
        extracted_reads
    )
    assert run_command.call_args.kwargs['command'] == (
        f'filterbyname.sh in=baited.fastq.gz out={extracted_reads} '
        f'include=t names={read_names_file}'
    )
    assert run_command.call_args.kwargs['split'] is False


def test_stec_bwa_output_directories_contain_allele_paths(tmp_path):
    """Create safe nested directories for slash-containing allele IDs."""
    allele = 'O/O157-15-wzy-origin/1-1185'
    output_dir = tmp_path / 'O_O157_15_wzy_origin_1_1185'
    sample_dict = {
        'sample1': {
            'kma_sample_db': 'sample_db',
            'gene_output_dir': {allele: str(output_dir)},
            'allele_sequences': {allele: 'reference.fasta'},
        }
    }

    with patch('cowbat.stec._stec_map_reads_bwa', return_value=sample_dict) \
            as map_reads:
        result = _map_reads_bwa(sample_dict=sample_dict, threads=2)

    expected_parent = output_dir / 'O' / 'O157-15-wzy-origin'
    assert expected_parent.is_dir()
    assert result is sample_dict
    map_reads.assert_called_once_with(sample_dict=sample_dict, threads=2)


def test_stec_bwa_rejects_allele_paths_outside_output_directory(tmp_path):
    """Reject identifiers that would escape their per-allele directory."""
    allele = '../outside'
    sample_dict = {
        'sample1': {
            'kma_sample_db': 'sample_db',
            'gene_output_dir': {allele: str(tmp_path / 'allele')},
            'allele_sequences': {allele: 'reference.fasta'},
        }
    }

    with patch('cowbat.stec._stec_map_reads_bwa') as map_reads:
        try:
            _map_reads_bwa(sample_dict=sample_dict, threads=2)
        except ValueError as exc:
            assert 'outside its gene directory' in str(exc)
        else:
            raise AssertionError('Expected unsafe allele path to be rejected')

    map_reads.assert_not_called()


def test_stec_novel_allele_report_sanitizes_allele_filename(tmp_path):
    """Write amino-acid reports safely when allele IDs contain slashes."""
    allele = 'O/O157-15-wzy-origin/1-1185'
    sample_dict = {
        'sample1': {
            'kma_sample_db': 'sample_db',
            'output_path': str(tmp_path / 'sample1' / 'stec'),
            'percent_identity': {allele: 95.0},
            'consensus': {allele: 'ATG'},
            'aa_sequence': {allele: 'M'},
        }
    }

    _write_novel_allele_sequences(
        sample_dict=sample_dict
    )

    stec_output = tmp_path / 'sample1' / 'stec'
    assert (stec_output / 'sample1_1-1185_nucleotide.fasta').is_file()
    assert (
        stec_output
        / 'sample1_O_O157_15_wzy_origin_1_1185_amino_acid.fasta'
    ).is_file()