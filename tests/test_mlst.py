"""Unit tests for MLST helper logic."""

# Standard library imports
import logging
import shlex
from pathlib import Path
from unittest.mock import patch

import pytest
from olctools.accessoryFunctions.metadata import CustomBox

# Local imports
from cowbat.mlst import (
    _allele_sort_key,
    _append_individual_result,
    _find_allele_fasta,
    _find_assembly_file,
    _find_kma_database,
    _find_profile_file,
    _discover_genus_directories,
    _ensure_kma_database,
    _ensure_mlst_definition,
    _get_required_database_genera,
    _get_profile_loci,
    _get_reference_genus,
    _parse_kma_results,
    _refine_missing_loci_with_assembly,
    _run_kma_command,
    _set_metadata_attributes,
    _write_assembly_exact_match_audit,
    _process_sample,
    _format_observed_alleles,
    _format_profile_allele,
    _split_template_name,
    identify_sequence_type_column,
    mlst,
)


def test_identify_sequence_type_column_handles_common_headers():
    """Recognize standard and normalized sequence-type column names."""
    assert identify_sequence_type_column(columns=['gene', 'ST']) == 'ST'
    assert identify_sequence_type_column(
        columns=['gene', ' sequence type ']
    ) == ' sequence type '


def test_identify_sequence_type_column_rejects_ambiguous_headers():
    """Reject profiles containing multiple sequence-type columns."""
    with pytest.raises(ValueError, match='Multiple'):
        identify_sequence_type_column(columns=['ST', 'SequenceType'])
    with pytest.raises(ValueError, match='does not contain'):
        identify_sequence_type_column(columns=['gene', 'allele'])


def test_format_alleles_and_split_template_names():
    """Format missing/ambiguous calls and parse template identifiers."""
    assert _format_profile_allele(expected='3', observed=[]) == (
        'NA (expected 3)'
    )
    assert _format_profile_allele(expected='', observed=['1', '2']) == (
        '1 2 (ambiguous)'
    )
    assert _format_observed_alleles(observed=[]) == 'NA'
    assert _format_observed_alleles(observed=['1', '2']) == '1 2 (ambiguous)'
    assert _split_template_name(
        known_loci={'abc'}, template='abc_12'
    ) == ('abc', '12')
    assert _split_template_name(
        known_loci={'abc'}, template='abc'
    ) == (None, None)


def test_profile_and_database_file_discovery(tmp_path):
    """Find preferred MLST files and reject ambiguous fallbacks."""
    database = tmp_path / 'Escherichia'
    database.mkdir()
    profile = database / 'profile.tsv'
    profile.write_text('ST\tabc\tspecies\n1\t2\tcoli\n')
    allele = database / 'combinedtargets.fasta'
    allele.write_text('>abc_2\nACGT\n')
    index = database / 'mlst.name'
    index.write_text('index')

    assert _find_profile_file(genus_database_path=str(database)) == str(profile)
    assert _get_profile_loci(profile_path=str(profile)) == ['abc']
    assert _find_allele_fasta(genus_database_path=str(database)) == str(allele)
    assert _find_kma_database(genus_database_path=str(database)) == str(
        database / 'mlst'
    )

    (database / 'profile.tsv').unlink()
    (database / 'profile_a.txt').write_text('header')
    (database / 'profile_b.txt').write_text('header')
    with pytest.raises(ValueError, match='Several possible'):
        _find_profile_file(genus_database_path=str(database))


def test_profile_validation_and_missing_files(tmp_path):
    """Reject empty, duplicate, and missing profile or allele files."""
    database = tmp_path / 'database'
    database.mkdir()
    with pytest.raises(FileNotFoundError):
        _find_profile_file(genus_database_path=str(database))
    with pytest.raises(FileNotFoundError):
        _find_allele_fasta(genus_database_path=str(database))
    with pytest.raises(FileNotFoundError):
        _find_kma_database(genus_database_path=str(database))

    empty_profile = tmp_path / 'empty.tsv'
    empty_profile.write_text('')
    with pytest.raises(ValueError, match='empty header'):
        _get_profile_loci(profile_path=str(empty_profile))

    duplicate_profile = tmp_path / 'duplicate.tsv'
    duplicate_profile.write_text('ST\tabc\tabc\n1\t2\t3\n')
    with pytest.raises(ValueError, match='duplicate'):
        _get_profile_loci(profile_path=str(duplicate_profile))

    no_loci_profile = tmp_path / 'no_loci.tsv'
    no_loci_profile.write_text('ST\tspecies\n1\tcoli\n')
    with pytest.raises(ValueError, match='No MLST loci'):
        _get_profile_loci(profile_path=str(no_loci_profile))


def test_metadata_and_reference_genus_helpers(tmp_path):
    """Initialize per-sample MLST paths and read both genus metadata forms."""
    sample = CustomBox({
        'name': 'sample1',
        'general': {'output_directory': str(tmp_path)},
    })
    result = _set_metadata_attributes(
        database_genus='Escherichia',
        genus_database_path=str(tmp_path / 'db'),
        sample=sample,
        threads=4,
    )
    assert result is sample
    assert sample.mlst.status == 'prepared'
    assert sample.mlst.threads == 4
    assert sample.mlst.output_prefix.endswith('/mlst/mlst')

    assert _get_reference_genus(sample=CustomBox(
        general={'reference_genus': ' Salmonella '}
    )) == 'Salmonella'
    assert _get_reference_genus(sample=CustomBox(
        general_reference_genus='Listeria'
    )) == 'Listeria'
    assert _get_reference_genus(sample=CustomBox()) == ''


def test_parse_kma_results_accepts_exact_calls_and_skips_invalid_rows(tmp_path):
    """Parse exact KMA rows while ignoring malformed and partial hits."""
    report = tmp_path / 'mlst.res'
    report.write_text(
        'template\tq\tx\ty\tidentity\tcoverage\tz\tqcov\tdepth\n'
        'abc_10\tq\t0\t0\t100\t100\t0\t80\t3\n'
        'abc_11\tq\t0\t0\t99\t100\t0\t100\t4\n'
        'malformed\trow\n'
        'abc_12\tq\t0\t0\tbad\t100\t0\t100\t4\n'
    )
    sample = CustomBox({
        'name': 'sample1',
        'mlst': {
            'report': str(report),
            'loci': ['abc', 'def'],
        },
    })

    _parse_kma_results(logger=logging.getLogger('mlst'), sample=sample)

    assert sample.mlst.allele_calls == {'abc': ['10'], 'def': []}
    assert sample.mlst.results['abc']['10']['query_coverage'] == 80.0


def test_parse_kma_results_rejects_empty_report(tmp_path):
    """Reject an empty KMA report before attempting to parse rows."""
    report = tmp_path / 'empty.res'
    report.write_text('')
    sample = CustomBox({
        'name': 'sample1',
        'mlst': {'report': str(report), 'loci': ['abc']},
    })

    with pytest.raises(ValueError, match='report is empty'):
        _parse_kma_results(logger=logging.getLogger('mlst'), sample=sample)


def test_append_individual_result_writes_no_match_and_allele_formats(tmp_path):
    """Write a no-match report row with ambiguous observed alleles."""
    report = tmp_path / 'individual.tsv'
    sample = CustomBox({
        'name': 'sample1',
        'mlst': {
            'loci': ['abc'],
            'matches': {'match_details': []},
            'allele_calls': {'abc': ['1', '2']},
            'database_genus': 'Escherichia',
        },
    })

    _append_individual_result(report=str(report), sample=sample)

    assert 'sample1\tEscherichia\tNA\t0\t1 2 (ambiguous)' in (
        report.read_text()
    )
    assert _allele_sort_key('10') < _allele_sort_key('abc')


def test_refine_missing_locus_from_forward_and_reverse_assembly(tmp_path):
    """Recover an exact allele from an assembly and write its audit."""
    assembly = tmp_path / 'assembly.fa'
    assembly.write_text('>contig1\nTTTACGTAAA\n>contig2\nGGG\n')
    alleles = tmp_path / 'alleles.fa'
    alleles.write_text('>abc_1\nACGT\n>def_2\nCCC\n')
    output = tmp_path / 'mlst'
    output.mkdir()
    sample = CustomBox({
        'name': 'sample1',
        'general': {'best_assembly_file': str(assembly)},
        'mlst': {
            'loci': ['abc'],
            'allele_calls': {'abc': []},
            'results': {},
            'database_path': str(tmp_path),
            'output_dir': str(output),
        },
    })
    (tmp_path / 'combinedtargets.fasta').write_text(alleles.read_text())

    _refine_missing_loci_with_assembly(
        logger=logging.getLogger('mlst'),
        missing_loci=['abc'],
        sample=sample,
        threads=1,
    )

    assert sample.mlst.allele_calls['abc'] == ['1']
    assert sample.mlst.allele_sources['abc'] == 'assembly_exact_sequence'
    assert 'orientation=forward' in (
        output / 'assembly_exact_matches.aln'
    ).read_text()


def test_discover_required_genera_including_missing_database(tmp_path):
    """Resolve existing directories and retain genera that need downloading."""
    (tmp_path / 'Escherichia').mkdir()
    (tmp_path / 'Salmonella').mkdir()
    directories = _discover_genus_directories(mlst_root=str(tmp_path))
    assert directories == {
        'escherichia': 'Escherichia', 'salmonella': 'Salmonella'
    }

    supported = CustomBox({
        'name': 'supported',
        'general': {'reference_genus': 'Escherichia'},
    })
    unsupported = CustomBox({
        'name': 'unsupported',
        'general': {'reference_genus': 'Listeria'},
    })
    assert _get_required_database_genera(
        genus_directories=directories,
        metadata=[supported, unsupported],
    ) == {
        'escherichia': 'Escherichia',
        'listeria': 'Listeria',
    }

    _process_sample(
        database_errors={},
        genus_directories=directories,
        individual_report=str(tmp_path / 'report.tsv'),
        log_file='run.log',
        logger=logging.getLogger('mlst'),
        mlst_root=str(tmp_path),
        prepared_databases={},
        report_path=str(tmp_path),
        sample=unsupported,
        threads=1,
    )
    assert unsupported.mlst.status == 'skipped'


def test_process_sample_skips_single_read_and_database_errors(tmp_path):
    """Skip unpaired reads and surface database preparation failures."""
    base = {
        'name': 'sample1',
        'general': {
            'reference_genus': 'Escherichia',
            'trimmed_corrected_fastq_files': ['reads_1.fastq'],
        },
    }
    sample = CustomBox(base)
    _process_sample(
        database_errors={},
        genus_directories={'escherichia': 'Escherichia'},
        individual_report=str(tmp_path / 'report.tsv'),
        log_file='run.log',
        logger=logging.getLogger('mlst'),
        mlst_root=str(tmp_path),
        prepared_databases={'escherichia': str(tmp_path / 'mlst')},
        report_path=str(tmp_path),
        sample=sample,
        threads=1,
    )
    assert sample.mlst.status == 'skipped'
    assert 'paired-end' in sample.mlst.reason

    sample = CustomBox({
        'name': 'sample2',
        'general': {
            'reference_genus': 'Escherichia',
            'trimmed_corrected_fastq_files': ['r1.fastq', 'r2.fastq'],
        },
    })
    with pytest.raises(RuntimeError, match='could not be prepared'):
        _process_sample(
            database_errors={'escherichia': 'missing index'},
            genus_directories={'escherichia': 'Escherichia'},
            individual_report=str(tmp_path / 'report.tsv'),
            log_file='run.log',
            logger=logging.getLogger('mlst'),
            mlst_root=str(tmp_path),
            prepared_databases={},
            report_path=str(tmp_path),
            sample=sample,
            threads=1,
        )

    with pytest.raises(RuntimeError, match='was not prepared'):
        _process_sample(
            database_errors={},
            genus_directories={'escherichia': 'Escherichia'},
            individual_report=str(tmp_path / 'report.tsv'),
            log_file='run.log',
            logger=logging.getLogger('mlst'),
            mlst_root=str(tmp_path),
            prepared_databases={},
            report_path=str(tmp_path),
            sample=sample,
            threads=1,
        )


def test_ensure_kma_database_reuses_existing_index(tmp_path):
    """Return an existing KMA index without running the index command."""
    (tmp_path / 'mlst.name').write_text('index')

    with patch('cowbat.mlst.run_subprocess') as run_command:
        result = _ensure_kma_database(
            genus_database_path=str(tmp_path),
            logger=logging.getLogger('mlst'),
        )

    assert result == str(tmp_path / 'mlst')
    run_command.assert_not_called()


def test_process_sample_skips_supported_genus_without_reads(tmp_path):
    """Record a skip when a supported sample has no corrected reads."""
    sample = CustomBox({
        'name': 'sample1',
        'general': {
            'reference_genus': 'Escherichia',
            'trimmed_corrected_fastq_files': [],
        },
    })

    _process_sample(
        database_errors={},
        genus_directories={'escherichia': 'Escherichia'},
        individual_report=str(tmp_path / 'report.tsv'),
        log_file='run.log',
        logger=logging.getLogger('mlst'),
        mlst_root=str(tmp_path),
        prepared_databases={'escherichia': str(tmp_path / 'mlst')},
        report_path=str(tmp_path),
        sample=sample,
        threads=1,
    )

    assert sample.mlst.status == 'skipped'
    assert 'No corrected FASTQ' in sample.mlst.reason


def test_write_assembly_exact_match_audit_without_matches(tmp_path):
    """Write an explicit audit when no exact assembly allele is found."""
    audit = tmp_path / 'assembly_exact_matches.aln'
    _write_assembly_exact_match_audit(
        assembly_file='assembly.fa',
        audit_file=str(audit),
        matches=[],
        missing_loci=['abc', 'def'],
        sample_name='sample1',
    )

    text = audit.read_text()
    assert '# Loci without an exact assembly allele: abc,def' in text
    assert '# No complete exact allele sequence was found' in text


def test_profile_formatting_and_append_matching_profile(tmp_path):
    """Write selected exact matches and expected allele annotations."""
    report = tmp_path / 'individual.tsv'
    sample = CustomBox({
        'name': 'sample1',
        'mlst': {
            'loci': ['abc', 'def'],
            'matches': {'match_details': [{
                'ST': 42, 'matches': 2, 'exact': True,
                'alleles': {
                    'abc': {'expected': '1', 'observed': ['2']},
                    'def': {'expected': '3', 'observed': []},
                },
            }]},
            'allele_calls': {'abc': ['2'], 'def': []},
            'database_genus': 'Escherichia',
        },
    })

    _append_individual_result(report=str(report), sample=sample)

    text = report.read_text()
    assert 'sample1\tEscherichia\t42\t2\t2 (expected 1)\t' in text
    assert 'NA (expected 3)' in text
    assert _format_profile_allele(expected='1', observed=['1']) == '1'
    assert _format_profile_allele(expected='1', observed=['1', '2']) == (
        '1 2 (expected 1)'
    )


def test_ensure_kma_database_creates_index(tmp_path):
    """Create a KMA index from a combined allele FASTA."""
    fasta = tmp_path / 'combinedtargets.fasta'
    fasta.write_text('>abc_1\nACGT\n')

    def create_index(*, command):
        (tmp_path / 'mlst.name').write_text('index')
        return 'out', 'err'

    with patch('cowbat.mlst.run_subprocess', side_effect=create_index) as run:
        result = _ensure_kma_database(
            genus_database_path=str(tmp_path),
            logger=logging.getLogger('mlst'),
        )

    assert result == str(tmp_path / 'mlst')
    run.assert_called_once_with(command=shlex.join([
        'kma', 'index', '-i', str(fasta), '-o', str(tmp_path / 'mlst')
    ]))


def test_ensure_mlst_definition_downloads_citrobacter_scheme(tmp_path):
    """Download the supported Citrobacter scheme into its genus folder."""
    database = tmp_path / 'MLST' / 'Citrobacter'
    observed = {}

    def download(arguments):
        observed.update({
            'genus': arguments.genus,
            'repository_url': arguments.repository_url,
            'force_scheme_name': arguments.force_scheme_name,
            'path': arguments.path,
        })
        (tmp_path / 'MLST' / 'Citrobacter' / 'profiles_csv').write_text(
            'ST\tabc\tclonal_complex\n1\t2\t1\n'
        )
        (tmp_path / 'MLST' / 'Citrobacter' /
         'Citrobacter_freundii.fasta').write_text('>abc_2\nACGT\n')

    with patch('cowbat.mlst.get_mlst.main', side_effect=download) as mocked:
        _ensure_mlst_definition(
            genus='Citrobacter',
            genus_database_path=str(database),
            logger=logging.getLogger('mlst'),
        )

    mocked.assert_called_once()
    assert observed == {
        'genus': 'Citrobacter freundii',
        'repository_url': 'http://pubmlst.org/data/dbases.xml',
        'force_scheme_name': True,
        'path': str(database),
    }
    assert (database / 'complete').is_file()
    assert _find_profile_file(
        genus_database_path=str(database)
    ) == str(database / 'profiles_csv')
    assert _find_allele_fasta(
        genus_database_path=str(database)
    ) == str(database / 'Citrobacter_freundii.fasta')


def test_ensure_mlst_definition_reports_no_pubmlst_match(tmp_path):
    """Surface downloader output when no usable definition was downloaded."""
    database = tmp_path / 'MLST' / 'Unknown'

    def no_match(_arguments):
        print('No species matched your query.')

    with patch('cowbat.mlst.get_mlst.main', side_effect=no_match):
        with pytest.raises(
            RuntimeError,
            match='No species matched your query',
        ):
            _ensure_mlst_definition(
                genus='Unknown',
                genus_database_path=str(database),
                logger=logging.getLogger('mlst'),
            )


def test_run_kma_command_executes_argument_list_as_shell_command(tmp_path):
    """Pass a shell string to the shared subprocess helper."""
    report = tmp_path / 'mlst.res'
    command = [
        'kma', '-ipe', 'reads with spaces.fastq', '-o', str(tmp_path / 'mlst')
    ]
    sample = CustomBox({
        'name': 'sample1',
        'mlst': {'report': str(report)},
        'commands': {'mlst': command},
    })

    def create_report(*, command):
        report.write_text('report', encoding='utf-8')
        return 'out', 'err'

    with patch(
        'cowbat.mlst.run_subprocess',
        side_effect=create_report,
    ) as run, patch('cowbat.mlst.write_to_log_files'):
        _run_kma_command(
            log_file='run.log',
            logger=logging.getLogger('mlst'),
            sample=sample,
        )

    run.assert_called_once_with(command=shlex.join(command))


def test_run_kma_reuses_report_and_rejects_missing_output(tmp_path):
    """Reuse an existing KMA report and reject a command with no output."""
    sample = CustomBox({
        'name': 'sample1',
        'mlst': {'report': str(tmp_path / 'mlst.res')},
        'commands': {'mlst': ['kma', 'run']},
    })
    sample.mlst.report = str(tmp_path / 'mlst.res')
    sample.mlst.report_path = sample.mlst.report
    (tmp_path / 'mlst.res').write_text('report')
    with patch('cowbat.mlst.run_subprocess') as run:
        _run_kma_command(
            log_file='run.log', logger=logging.getLogger('mlst'), sample=sample
        )
    run.assert_not_called()

    (tmp_path / 'mlst.res').unlink()
    with patch('cowbat.mlst.run_subprocess', return_value=('out', 'err')):
        with patch('cowbat.mlst.write_to_log_files'):
            with pytest.raises(FileNotFoundError, match='expected MLST report'):
                _run_kma_command(
                    log_file='run.log', logger=logging.getLogger('mlst'),
                    sample=sample
                )


def test_mlst_rejects_invalid_threads_and_missing_reference_root(tmp_path):
    """Fail early for invalid resources and unavailable database roots."""
    with pytest.raises(ValueError, match='at least one'):
        mlst(
            log_file='run.log', logger=logging.getLogger('mlst'), metadata=[],
            reference_file_path=str(tmp_path), report_path=str(tmp_path / 'r'),
            threads=0,
        )
    with pytest.raises(FileNotFoundError, match='Reference database root'):
        mlst(
            log_file='run.log', logger=logging.getLogger('mlst'), metadata=[],
            reference_file_path=str(tmp_path / 'missing'),
            report_path=str(tmp_path / 'r'),
            threads=1,
        )


def test_mlst_orchestrates_database_errors_and_sample_failures(tmp_path):
    """Prepare required genera and record per-sample processing failures."""
    mlst_root = tmp_path / 'MLST'
    (mlst_root / 'Escherichia').mkdir(parents=True)
    report_path = tmp_path / 'reports'
    report_path.mkdir()
    stale_report = report_path / 'mlst_old.tsv'
    stale_report.write_text('stale')
    first = CustomBox({'name': 'first'})
    second = CustomBox({'name': 'second'})

    with patch('cowbat.mlst._discover_genus_directories',
               return_value={'escherichia': 'Escherichia'}), \
         patch('cowbat.mlst._get_required_database_genera',
               return_value={'escherichia': 'Escherichia'}), \
         patch('cowbat.mlst._ensure_kma_database',
               side_effect=RuntimeError('index failed')), \
         patch('cowbat.mlst._process_sample',
               side_effect=[None, ValueError('bad profile')]):
        result = mlst(
            log_file='run.log', logger=logging.getLogger('mlst'),
            metadata=[first, second],
            reference_file_path=str(tmp_path),
            report_path=str(report_path), threads=1,
        )

    assert result == [first, second]
    assert not stale_report.exists()
    assert second.mlst.status == 'failed'
    assert second.mlst.error == 'bad profile'


def test_process_sample_runs_kma_and_writes_complete_result(tmp_path):
    """Exercise command construction and completion for a valid sample."""
    mlst_root = tmp_path / 'MLST'
    database = mlst_root / 'Escherichia'
    database.mkdir(parents=True)
    sqlite_database = tmp_path / 'profiles.sqlite'
    sqlite_database.touch()
    sample = CustomBox({
        'name': 'sample1',
        'general': {
            'reference_genus': 'Escherichia',
            'output_directory': str(tmp_path / 'sample'),
            'trimmed_corrected_fastq_files': ['r1.fastq', 'r2.fastq'],
        },
    })

    with patch('cowbat.mlst._find_profile_file',
               return_value=str(database / 'profile.tsv')), \
         patch('cowbat.mlst._get_profile_loci', return_value=['abc']), \
         patch('cowbat.mlst._run_kma_command') as run_kma, \
         patch('cowbat.mlst._parse_kma_results') as parse_results, \
         patch('cowbat.mlst.ensure_mlst_sqlite_database',
               return_value=str(sqlite_database)), \
         patch('cowbat.mlst.get_mlst_profiles') as get_profiles, \
         patch('cowbat.mlst._append_individual_result') as append_result:
        def set_calls(*, logger, sample):
            sample.mlst.results = {'abc': {'1': {}}}
            sample.mlst.allele_calls = {'abc': ['1']}
            sample.mlst.matches = {'match_details': []}

        parse_results.side_effect = set_calls
        _process_sample(
            database_errors={},
            genus_directories={'escherichia': 'Escherichia'},
            individual_report=str(tmp_path / 'mlst.tsv'),
            log_file='run.log', logger=logging.getLogger('mlst'),
            mlst_root=str(mlst_root),
            prepared_databases={'escherichia': str(database / 'mlst')},
            report_path=str(tmp_path / 'reports'), sample=sample, threads=3,
        )

    run_kma.assert_called_once()
    get_profiles.assert_called_once()
    append_result.assert_called_once()
    assert sample.mlst.status == 'complete'
    assert sample.mlst.error == ''
    assert sample.commands.mlst == [
        'kma', '-ipe', 'r1.fastq', 'r2.fastq', '-o',
        str(tmp_path / 'sample' / 'mlst' / 'mlst'), '-t_db',
        str(database / 'mlst'), '-t', '3', '-ID', '50', '-ConClave', '2',
        '-mem_mode', '-a',
    ]
