"""Unit tests for MOB-recon report helpers."""

# Standard library imports
import logging
import shlex
from unittest.mock import patch

# Third-party imports
from olctools.accessoryFunctions.metadata import CustomBox
import pytest

# Local imports
from cowbat.mobrecon import (
    _aliases,
    _assembly,
    _clean,
    _contig_index,
    _docker_command,
    _exact_contig,
    _field,
    _join_amr,
    _incompatibilities,
    _mob_rows,
    _number,
    _pipeline_results,
    _process_sample,
    _read_report,
    _unplaced_rows,
    _validate_database,
    mobrecon,
)


def test_mobrecon_normalizes_aliases_and_numbers():
    """Support MOB-recon contig naming variants and numeric fields."""
    assert 'contig1' in _aliases('contig1_length=123')
    assert 'contig1' in _aliases('contig1_length_123')
    assert _number('98.456') == '98.46'
    assert _number('missing') == 'ND'


def test_mob_rows_and_pipeline_results_skip_chromosomes():
    """Report only plasmid-like contigs in plasmid summaries."""
    contigs = [
        {
            'molecule_type': 'chromosome',
            'contig_id': 'chromosome',
            'primary_cluster_id': 'chromosome',
        },
        {
            'molecule_type': 'plasmid',
            'contig_id': 'contig1',
            'primary_cluster_id': 'cluster1',
            'rep_type(s)': 'IncF, IncI',
            'rep_type_accession(s)': 'acc',
            'relaxase_type(s)': 'MOB',
            'mpf_type': 'MPF',
            'orit_type(s)': 'oriT',
            'predicted_mobility': 'conjugative',
            'size': '1000',
            'gc': '50.1',
        },
    ]

    rows = _mob_rows('sample1', contigs)
    assert len(rows) == 1
    assert rows[0][0:3] == ['sample1', 'cluster1', 'contig1']
    assert _pipeline_results(contigs) == {'cluster1': 'IncF, IncI'}
    assert _incompatibilities(contigs) == {
        'chromosome': set(),
        'cluster1': {'IncF', 'IncI'},
    }


def test_mobrecon_command_and_database_validation(tmp_path):
    """Build Docker arguments and validate initialized databases."""
    database = tmp_path / 'mob_suite'
    database.mkdir()
    (database / 'status.txt').write_text('ready')
    assembly = tmp_path / 'sample.fasta'
    assembly.write_text('>contig\nACGT\n')
    ca_bundle = tmp_path / 'ca.pem'
    ca_bundle.write_text('CERT')

    assert _validate_database(str(database)) == str(database)
    command = _docker_command(
        assembly=str(assembly), ca_bundle=str(ca_bundle),
        database_path=str(database), image='mob:image',
        output_dir=str(tmp_path / 'out'), threads=2
    )
    assert '--run_typer' not in command
    assert 'SSL_CERT_FILE=/certificates/ca-bundle.pem' in command
    assert command[-5:] == ['-o', '/output/mob_suite_output', '-n', '2',
                             '-d', '/database', '-f'][-5:]

    with pytest.raises(FileNotFoundError, match='database is missing'):
        _validate_database(str(tmp_path / 'missing'))
    uninitialized = tmp_path / 'uninitialized'
    uninitialized.mkdir()
    with pytest.raises(FileNotFoundError, match='status.txt'):
        _validate_database(str(uninitialized))


def test_mobrecon_parsing_and_amr_join(tmp_path):
    """Parse reports and place exact ResFinder sequences on contigs."""
    report = tmp_path / 'contig_report.txt'
    report.write_text(
        'contig_id\tmolecule_type\tprimary_cluster_id\trep_type(s)\n'
        'contig1\tplasmid\tcluster1\tIncF\n'
    )
    contigs = _read_report(str(report))
    assert contigs[0]['contig_id'] == 'contig1'
    assert _field(contigs[0], 'MOLECULE_TYPE') == 'plasmid'
    assert _clean(' NA ') == 'ND'

    assembly = tmp_path / 'assembly.fa'
    assembly.write_text('>contig1\nTTTACGTAAA\n')
    sample = CustomBox({
        'name': 'sample1',
        'resfinder': {'hits': [{
            'template': 'bla', 'gene': 'bla', 'allele': '1',
            'resistance_class': 'beta-lactam', 'phenotype': 'R',
            'identity': 99.9, 'coverage': 100,
        }]}
    })
    rows, placements = _join_amr(
        sample=sample, assembly=str(assembly), contigs=contigs,
        targets={'bla': 'ACGT'}
    )
    assert rows[0][7:10] == ['contig1', 'plasmid', 'cluster1']
    assert placements[0]['placement_method'] == 'exact_full_length_sequence'


def test_mobrecon_guards_and_unplaced_rows(tmp_path):
    """Handle missing assemblies, aliases, and unplaced AMR hits."""
    sample = CustomBox({
        'name': 'sample1',
        'general': {'best_assembly_file': 'NA'},
        'resfinder': {'hits': [{'gene': 'bla', 'identity': None}]},
    })
    assert _assembly(sample=sample) is None
    assert _unplaced_rows(sample=sample)[0][7:12] == [
        'ND', 'unresolved', 'ND', 'ND', 'no_assembly'
    ]
    assert _contig_index([{'contig_id': 'contig1_length=10'}])['contig1']
    assert _aliases('ND') == set()

    database = tmp_path / 'mob_suite'
    database.mkdir()
    (database / 'status.txt').write_text('ready')
    result = mobrecon(
        log_file='run.log', logger=logging.getLogger('mobrecon'),
        metadata=[sample], reference_file_path=str(tmp_path),
        report_path=str(tmp_path / 'reports'), database_path=str(database),
        threads=1
    )
    assert result[0].mobrecon.status == 'skipped'
    assert (tmp_path / 'reports' / 'mob_recon_summary.tsv').exists()


def test_process_sample_reuses_report_and_writes_summaries(tmp_path):
    """Process an existing MOB-recon report without rerunning Docker."""
    assembly = tmp_path / 'assembly.fasta'
    assembly.write_text('>contig1\nACGT\n')
    output = tmp_path / 'output' / 'mobrecon' / 'mob_suite_output'
    output.mkdir(parents=True)
    report = output / 'contig_report.txt'
    report.write_text(
        'contig_id\tmolecule_type\tprimary_cluster_id\trep_type(s)\n'
        'contig1\tplasmid\tcluster1\tIncF\n'
    )
    sample = CustomBox({
        'name': 'sample1',
        'general': {
            'best_assembly_file': str(assembly),
            'output_directory': str(tmp_path / 'output'),
        },
        'commands': {},
    })

    mob_rows, amr_rows = _process_sample(
        ca_bundle=None, database_path=str(tmp_path), force=False,
        image='mob:image', log_file='run.log',
        logger=logging.getLogger('mobrecon'), sample=sample, targets={},
        threads=1,
    )

    assert len(mob_rows) == 1
    assert amr_rows == []
    assert sample.mobrecon.status == 'complete'
    assert (tmp_path / 'output' / 'mobrecon' / 'amr_summary.tsv').exists()


def test_process_sample_quotes_docker_command(tmp_path):
    """Execute Docker with a safely quoted command and read its report."""
    assembly_dir = tmp_path / 'assembly files'
    assembly_dir.mkdir()
    assembly = assembly_dir / 'sample assembly.fasta'
    assembly.write_text('>contig1\nACGT\n')
    output_dir = tmp_path / 'output files'
    database = tmp_path / 'mob database'
    database.mkdir()
    output_dir.mkdir()
    sample = CustomBox({
        'name': 'sample1',
        'general': {
            'best_assembly_file': str(assembly),
            'output_directory': str(output_dir),
        },
        'commands': {},
    })
    command_holder = {}

    def fake_run_subprocess(*, command):
        command_holder['command'] = command
        report = (
            output_dir / 'mobrecon' / 'mob_suite_output'
            / 'contig_report.txt'
        )
        report.parent.mkdir(parents=True, exist_ok=True)
        report.write_text(
            'contig_id\tmolecule_type\tprimary_cluster_id\n'
            'contig1\tchromosome\tchromosome\n'
        )
        return '', ''

    with (
        patch('cowbat.mobrecon.run_subprocess',
              side_effect=fake_run_subprocess),
        patch('cowbat.mobrecon.write_to_log_files'),
    ):
        _process_sample(
            ca_bundle=None,
            database_path=str(database),
            force=False,
            image='mob:image',
            log_file='run.log',
            logger=logging.getLogger('mobrecon'),
            sample=sample,
            targets={},
            threads=1,
        )

    assert command_holder['command'] == shlex.join(
        sample.commands.mobrecon
    )


def test_mobrecon_records_per_sample_processing_failure(tmp_path):
    """Record a sample failure while still writing run-level reports."""
    database = tmp_path / 'mob_suite'
    database.mkdir()
    (database / 'status.txt').write_text('ready')
    sample = CustomBox({'name': 'sample1', 'general': {}})

    with patch(
        'cowbat.mobrecon._process_sample',
        side_effect=RuntimeError('container failed')
    ):
        result = mobrecon(
            log_file='run.log', logger=logging.getLogger('mobrecon'),
            metadata=[sample], reference_file_path=str(tmp_path),
            report_path=str(tmp_path / 'reports'),
            database_path=str(database), threads=1,
        )

    assert result[0].mobrecon.status == 'failed'
    assert result[0].mobrecon.error == 'container failed'
