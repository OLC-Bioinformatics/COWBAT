"""Unit tests for 16S parsing and reporting helpers."""

# Standard library imports
import logging
import shlex
from unittest.mock import patch

# Third-party imports
from olctools.accessoryFunctions.metadata import CustomBox

# Local imports
from cowbat.sixteens import (
    _bait_reads,
    _ensure_blast_db,
    _genus_from_reference_title,
    _map_to_genus,
    _mean_coverage,
    _parse_blast,
    _prepare_assembly_input,
    _reverse_bait_reads,
    _run_blast,
    _run_stage_parallel,
    _set_metadata_attributes,
    _subsample_reads,
    sixteens,
    _top_blast_identity,
    _write_reports,
)


def _blast_row(subject, positives, bits, slen=100, nident=None):
    """Build one row matching the module's 16-field BLAST format."""
    if nident is None:
        nident = positives
    fields = [
        'query', subject, str(positives), '0', '0', '1e-20', str(bits),
        str(slen), '90', '1', '90', 'A', '1', '90', 'A',
        str(nident),
    ]
    return '\t'.join(fields)


def test_genus_parser_supports_legacy_and_refseq_headers():
    """Keep legacy GI headers and new accession-pipe-title headers readable."""
    assert _genus_from_reference_title(
        'gi|123|ref|NR_000001.1| Escherichia coli 16S ribosomal RNA'
    ) == 'Escherichia'
    assert _genus_from_reference_title(
        'NR_000002.1|[Bacillus] cereus 16S ribosomal RNA'
    ) == '[Bacillus]'


def test_parse_blast_selects_genus_by_subject_quality_and_coverage(tmp_path):
    """Filter low-coverage subjects and select the strongest genus."""
    bait = tmp_path / 'bait.fasta'
    bait.write_text('>s1 Escherichia coli 16S\nACGT\n>s2 Salmonella enterica 16S\nACGT\n')
    report = tmp_path / 'blast.tsv'
    report.write_text(
        _blast_row('s1', 90, 100, nident=85) + '\n'
        + _blast_row('s2', 40, 200) + '\n'
    )
    sample = CustomBox({
        'name': 'sample1',
        'sixteens': CustomBox(
            baitfile=str(bait), blastreport=str(report), coverage_threshold=0.5
        ),
    })

    _parse_blast(sample=sample, logger=logging.getLogger('sixteens'))

    assert sample.sixteens.genus == 'Escherichia'
    assert sample.sixteens.sortedgenera == 'Escherichia'
    assert sample.sixteens.gene == 's1'
    assert sample.sixteens.sixteens_match == 's1 Escherichia coli 16S'
    assert sample.sixteens.percent_identity == (85 / 90) * 100


def test_parse_blast_reads_genus_after_pipe_in_refseq_header(tmp_path):
    """Parse the updated RefSeq accession|genus FASTA header format."""
    bait = tmp_path / 'bait.fasta'
    bait.write_text(
        '>NR_000001.1|Hippea jasoniae strain Mar08-272r 16S rRNA\n'
        'ACGTACGT\n',
        encoding='utf-8',
    )
    report = tmp_path / 'blast.tsv'
    report.write_text(
        _blast_row(
            'NR_000001.1|Hippea',
            90,
            100,
            nident=90,
        ) + '\n',
        encoding='utf-8',
    )
    sample = CustomBox({
        'name': 'sample1',
        'sixteens': CustomBox(
            baitfile=str(bait),
            blastreport=str(report),
            coverage_threshold=0.0,
        ),
    })

    _parse_blast(sample=sample, logger=logging.getLogger('sixteens'))

    assert sample.sixteens.genus == 'Hippea'
    assert sample.sixteens.gene == 'NR_000001.1|Hippea'


def test_top_blast_identity_and_mean_coverage(tmp_path):
    """Calculate fallback identity and mean mapped depth."""
    report = tmp_path / 'blast.tsv'
    report.write_text(_blast_row('s1', 80, 100) + '\n')
    bam = tmp_path / 'mapped.bam'
    bam.write_bytes(b'')
    sample = CustomBox({
        'name': 'sample1',
        'sixteens': CustomBox(
            blastreport=str(report), mapping_bam=str(bam)
        ),
    })

    assert _top_blast_identity(sample=sample) == (80 / 90) * 100
    with patch(
        'cowbat.sixteens.run_subprocess',
        return_value=('contig\t1\t10\ncontig\t2\t20\n', ''),
    ) as run_command:
        assert _mean_coverage(
            sample=sample, logger=logging.getLogger('sixteens')
        ) == 15.0
    run_command.assert_called_once_with(
        command=shlex.join(['samtools', 'depth', str(bam)]),
    )


def test_write_reports_writes_tsv_and_reference_sequence(tmp_path):
    """Write 16S results and export the selected genus reference sequence."""
    genus_dir = tmp_path / 'sixteens_full' / 'genera' / 'Escherichia'
    genus_dir.mkdir(parents=True)
    (genus_dir / 'reference.fasta').write_text('>ref\nACGTACGT\n')
    sample = CustomBox({
        'name': 'sample1',
        'sixteens': CustomBox(
            percent_identity=99.5,
            gene='s1',
            genus='Escherichia',
            fold_coverage=12.25,
            target_path=str(tmp_path / 'sixteens_full'),
        ),
    })

    _write_reports(
        logger=logging.getLogger('sixteens'),
        metadata=[sample],
        report_path=str(tmp_path / 'reports'),
    )

    report = (tmp_path / 'reports' / 'sixteens.tsv').read_text()
    sequence = (tmp_path / 'reports' / 'sixteens_sequences.fa').read_text()
    assert 'sample1\ts1\t99.50\tEscherichia\t12.25' in report
    assert '>sample1_16S' in sequence


def test_set_metadata_attributes_without_bait(tmp_path):
    """Create all derived paths and retain ND defaults without references."""
    sample = CustomBox({
        'name': 'sample1',
        'general': {'output_directory': str(tmp_path / 'output')},
    })

    _set_metadata_attributes(
        logger=logging.getLogger('sixteens'),
        reference_file_path=str(tmp_path / 'references'),
        sample=sample,
    )

    assert sample.sixteens.baitfile == ''
    assert sample.sixteens.genus == 'ND'
    assert sample.sixteens.baited_fastq.endswith('sixteens_targetMatches.fastq')
    assert (tmp_path / 'output' / 'sixteens').is_dir()


def test_prepare_assembly_input_uses_best_assembly(tmp_path):
    """Use the best assembly directly as the 16S BLAST query."""
    assembly = tmp_path / 'best.fasta'
    assembly.write_text('>contig\nACGT\n')
    sample = CustomBox({
        'name': 'sample1',
        'general': {'best_assembly_file': str(assembly)},
        'sixteens': {'assembly_file': ''},
    })

    _prepare_assembly_input(sample=sample, logger=logging.getLogger('sixteens'))

    assert sample.sixteens.assembly_file == str(assembly)


def test_prepare_assembly_input_warns_when_best_assembly_is_missing(
    caplog, tmp_path
):
    """Do not fall back to reads when a best assembly is unavailable."""
    sample = CustomBox({
        'name': 'sample1',
        'general': {'best_assembly_file': 'NA'},
        'sixteens': {'assembly_file': 'stale.fasta'},
    })

    _prepare_assembly_input(sample=sample, logger=logging.getLogger('sixteens'))

    assert sample.sixteens.assembly_file == ''
    assert 'No best assembly for 16S BLAST: sample1' in caplog.text


@patch('cowbat.sixteens.run_subprocess')
@patch('cowbat.sixteens.os.path.isfile', return_value=False)
def test_bait_reads_builds_paired_command(mock_isfile, mock_run, tmp_path):
    """Use paired input flags when baiting paired corrected reads."""
    sample = CustomBox({
        'name': 'sample1',
        'general': {'trimmed_corrected_fastq_files': ['r1.fq.gz', 'r2.fq.gz']},
        'sixteens': {'baited_fastq': str(tmp_path / 'baited.fq'),
                     'baitfile': 'bait.fa'},
    })

    _bait_reads(sample=sample, logger=logging.getLogger('sixteens'))

    command = mock_run.call_args.kwargs['command']
    args = shlex.split(command)
    assert args[:4] == [
        'bbduk.sh', 'in1=r1.fq.gz', 'in2=r2.fq.gz',
        f'outm={tmp_path / "baited.fq"}',
    ]
    assert 'ref=bait.fa' in args


@patch('cowbat.sixteens.run_subprocess')
@patch('cowbat.sixteens.os.path.isfile')
def test_reverse_bait_reads_updates_output(mock_isfile, mock_run, tmp_path):
    """Run reverse baiting once and point metadata at its output."""
    baited = tmp_path / 'baited.fq'
    mock_isfile.side_effect = [True, False]
    sample = CustomBox({
        'name': 'sample1',
        'sixteens': {
            'baited_fastq': str(baited),
            'output_dir': str(tmp_path),
            'baitfile': 'bait.fa',
        },
    })

    _reverse_bait_reads(sample=sample, logger=logging.getLogger('sixteens'))

    assert sample.sixteens.baited_fastq.endswith(
        'sixteens_targetMatches_rev.fastq'
    )
    assert mock_run.called


@patch('cowbat.sixteens.run_subprocess')
@patch('cowbat.sixteens.os.path.isfile')
def test_subsample_reads_uses_corrected_reads_when_bait_missing(
    mock_isfile, mock_run, tmp_path
):
    """Fall back to the first corrected read when bait output is absent."""
    fasta = tmp_path / 'subsampled.fa'
    mock_isfile.side_effect = [False, False, True]
    sample = CustomBox({
        'name': 'sample1',
        'general': {'trimmed_corrected_fastq_files': ['reads.fastq']},
        'sixteens': {
            'fasta': str(fasta),
            'baited_fastq': str(tmp_path / 'missing.fq'),
        },
    })

    _subsample_reads(sample=sample, logger=logging.getLogger('sixteens'))

    command = mock_run.call_args.kwargs['command']
    assert shlex.split(command)[:3] == [
        'reformat.sh', 'in=reads.fastq', f'out={fasta}'
    ]


@patch('cowbat.sixteens.run_subprocess')
@patch('cowbat.sixteens.os.path.isfile', side_effect=[True, False, True])
@patch('cowbat.sixteens.glob', return_value=['bait.fa'])
def test_ensure_blast_db_creates_missing_index(
    mock_glob, mock_isfile, mock_run, tmp_path
):
    """Build the BLAST database when the index is missing."""
    _ensure_blast_db(
        logger=logging.getLogger('sixteens'),
        reference_file_path=str(tmp_path),
    )

    mock_run.assert_called_once_with(
        command=shlex.join(
            ['makeblastdb', '-in', 'bait.fa', '-dbtype', 'nucl']
        ),
    )


@patch('cowbat.sixteens.run_subprocess')
@patch('cowbat.sixteens.os.path.isfile', return_value=True)
@patch('cowbat.sixteens.glob', return_value=['bait.fa'])
def test_ensure_blast_db_recognizes_fasta_index(
    mock_glob, mock_isfile, mock_run, tmp_path
):
    """Reuse the BLAST index whose filename retains the FASTA extension."""
    _ensure_blast_db(
        logger=logging.getLogger('sixteens'),
        reference_file_path=str(tmp_path),
    )

    assert mock_isfile.call_args_list[1].args == ('bait.fa.nin',)
    mock_run.assert_not_called()


@patch('cowbat.sixteens.run_subprocess')
@patch(
    'cowbat.sixteens.os.path.isfile',
    side_effect=[False, True, True, True],
)
def test_run_blast_builds_command(mock_isfile, mock_run, tmp_path):
    """Run BLAST only when the FASTA exists and bait DB is available."""
    sample = CustomBox({
        'name': 'sample1',
        'sixteens': {
            'blastreport': str(tmp_path / 'blast.tsv'),
            'assembly_file': str(tmp_path / 'assembly.fasta'),
            'baitfile': 'bait.fa',
        },
    })

    _run_blast(sample=sample, logger=logging.getLogger('sixteens'))

    command = mock_run.call_args.kwargs['command']
    args = shlex.split(command)
    assert args[0:3] == [
        'blastn', '-query', str(tmp_path / 'assembly.fasta')
    ]
    assert args[args.index('-outfmt') + 1].endswith('nident')
    assert args[-2:] == ['-out', str(tmp_path / 'blast.tsv')]
    mock_run.assert_called_once_with(command=command)


def test_map_to_genus_skips_undetermined_sample(tmp_path):
    """Do not invoke mapping when BLAST did not determine a genus."""
    sample = CustomBox({
        'name': 'sample1',
        'sixteens': {'genus': 'ND', 'target_path': str(tmp_path)},
    })

    with patch('cowbat.sixteens.run_subprocess') as mock_run:
        _map_to_genus(sample=sample, logger=logging.getLogger('sixteens'))

    mock_run.assert_not_called()


@patch('cowbat.sixteens._write_reports')
@patch('cowbat.sixteens._run_stage_parallel')
@patch('cowbat.sixteens._ensure_blast_db')
def test_sixteens_runs_all_stages(
    mock_ensure_db, mock_stage, mock_write, tmp_path
):
    """Run each named 16S stage and write the final reports."""
    metadata = []
    result = sixteens(
        log_file='run.log',
        logger=logging.getLogger('sixteens'),
        metadata=metadata,
        reference_file_path=str(tmp_path / 'references'),
        report_path=str(tmp_path / 'reports'),
        threads=3,
        allow_soft_clips=True,
        coverage_threshold=0.25,
    )

    assert result is metadata
    mock_ensure_db.assert_called_once()
    assert [call.kwargs['stage_name'] for call in mock_stage.call_args_list] == [
        'prepare_assembly', 'blast', 'parse_blast', 'mapping'
    ]
    assert mock_stage.call_args_list[-1].kwargs['threads'] == 3
    mock_write.assert_called_once()


def test_run_stage_parallel_logs_worker_errors(caplog):
    """Log a worker exception while allowing other stages to continue."""
    sample = CustomBox({'name': 'sample1'})

    def failing_stage(*, sample, logger):
        raise RuntimeError('stage failed')

    _run_stage_parallel(
        logger=logging.getLogger('sixteens'),
        metadata=[sample],
        stage_name='test',
        func=failing_stage,
        threads=1,
    )

    assert 'Stage test error: stage failed' in caplog.text


def test_parse_blast_missing_report_sets_nd(tmp_path):
    """Set neutral results when a BLAST report is unavailable."""
    sample = CustomBox({
        'name': 'sample1',
        'sixteens': {
            'blastreport': str(tmp_path / 'missing.tsv'),
            'genus': 'OldGenus',
            'sortedgenera': 'OldGenus',
        },
    })

    _parse_blast(sample=sample, logger=logging.getLogger('sixteens'))

    assert sample.sixteens.genus == 'ND'
    assert sample.sixteens.sortedgenera == 'ND'


def test_top_identity_and_mean_coverage_handle_invalid_inputs(tmp_path):
    """Return None for missing identity data and malformed depth output."""
    sample = CustomBox({
        'name': 'sample1',
        'sixteens': {
            'blastreport': str(tmp_path / 'missing.tsv'),
            'mapping_bam': 'mapped.bam',
        },
    })
    bam = tmp_path / 'mapped.bam'
    bam.write_bytes(b'')
    sample.sixteens.mapping_bam = str(bam)

    assert _top_blast_identity(sample=sample) is None
    with patch(
        'cowbat.sixteens.run_subprocess',
        return_value=('contig\t1\tnot-a-number\n', ''),
    ):
        assert _mean_coverage(
            sample=sample, logger=logging.getLogger('sixteens')
        ) is None
