"""Unit tests for sample-sheet parsing and metadata setup."""

# Standard library imports
import logging
from unittest.mock import patch

# Third-party imports
from olctools.accessoryFunctions.metadata import CustomBox

# Local imports
from cowbat.set_run_metadata import (
    calculate_read_length,
    basic_metadata_populate,
    decode_bytes,
    determine_and_parse_sample_sheet,
    parse_miseq_sample_sheet,
    populate_metadata,
    parse_nextseq_sample_sheet,
    read_first_1000_lines,
    read_length,
    sample_sheet_metadata_populate,
    sample_namer,
)


def test_sample_namer_matches_illumina_safe_name_rules():
    """Replace separators and remove unsupported sample-name characters."""
    assert sample_namer(
        logger=logging.getLogger('metadata'),
        raw_sample_name=' A+B/C=1## '
    ) == '-AB-C-1'


def test_parse_miseq_sample_sheet_extracts_sections(tmp_path):
    """Parse MiSeq headers, read lengths, settings, and sample rows."""
    sheet = tmp_path / 'SampleSheet.csv'
    sheet.write_text(
        '[Header]\n'
        'IEMFileVersion,4\n'
        '[Reads]\n'
        '151\n'
        '151\n'
        '[Settings]\n'
        'Adapter,AGAT\n'
        '[Data]\n'
        'Sample_ID,Sample_Name\n'
        'S1,Sample One\n'
    )

    result = parse_miseq_sample_sheet(
        file_path=str(sheet), logger=logging.getLogger('metadata')
    )

    assert result['Header'] == {'IEMFileVersion': '4'}
    assert result['Reads'] == {
        'forward_read_length': 151, 'reverse_read_length': 151
    }
    assert result['Settings']['Adapter'] == 'AGAT'
    assert result['Data'] == [{'Sample_ID': 'S1', 'Sample_Name': 'Sample One'}]


def test_parse_nextseq_sample_sheet_extracts_reads_and_cloud_plate(tmp_path):
    """Parse NextSeq read cycles and derive the sample plate."""
    sheet = tmp_path / 'SampleSheet.csv'
    sheet.write_text(
        '[Header]\n'
        'FileFormatVersion,2\n'
        '[Reads]\n'
        'Read1Cycles,151\n'
        'Read2Cycles,151\n'
        '[Cloud_Data]\n'
        'Sample_ID,ProjectName\n'
        'S1,Plate-1\n'
    )

    result = parse_nextseq_sample_sheet(
        file_path=str(sheet), logger=logging.getLogger('metadata')
    )

    assert result['Reads']['forward_read_length'] == 151
    assert result['Reads']['reverse_read_length'] == 151
    assert result['Cloud_Data'] == [{
        'Sample_ID': 'S1', 'ProjectName': 'Plate-1', 'Sample_Plate': 'Plate-1'
    }]


def test_determine_sample_sheet_type_and_reject_unknown(tmp_path):
    """Dispatch recognized sheets and reject files without a platform marker."""
    miseq = tmp_path / 'miseq.csv'
    miseq.write_text('Local Run Manager Analysis Id,run1\n')
    with patch('cowbat.set_run_metadata.parse_miseq_sample_sheet') as parse:
        parse.return_value = {'type': 'miseq'}
        assert determine_and_parse_sample_sheet(
            file_path=str(miseq), logger=logging.getLogger('metadata')
        ) == {'type': 'miseq'}

    unknown = tmp_path / 'unknown.csv'
    unknown.write_text('Sample_ID,S1\n')
    with patch('cowbat.set_run_metadata.parse_nextseq_sample_sheet'):
        try:
            determine_and_parse_sample_sheet(
                file_path=str(unknown), logger=logging.getLogger('metadata')
            )
        except ValueError as error:
            assert str(error) == 'Unable to determine the sample sheet type.'
        else:
            raise AssertionError('Unknown sample sheet should be rejected')


def test_sample_sheet_metadata_populate_handles_miseq_data(tmp_path):
    """Copy run metadata and select the matching MiSeq data row."""
    result = sample_sheet_metadata_populate(
        commit='abc123',
        data={
            'Header': {'Project': 'Project1'},
            'Data': [
                {'Sample_ID': 'S1', 'Sample_Name': 'Sample One'},
                {'Sample_ID': 'S2', 'Sample_Name': 'Sample Two'},
            ],
        },
        logger=logging.getLogger('metadata'),
        sample_name='S2',
        sequence_path=str(tmp_path),
        sample_number=1,
    )

    assert result.name == 'S2'
    assert result.general.pipeline_commit == 'abc123'
    assert result.run.Data == {
        'Sample_ID': 'S2', 'Sample_Name': 'Sample Two'
    }
    assert result.run.SampleNumber == 1


@patch('cowbat.set_run_metadata.read_metadata')
def test_populate_metadata_refreshes_saved_sample_sheet_row(
    mock_read_metadata, tmp_path
):
    """Refresh row identity while retaining saved analysis metadata."""
    saved = CustomBox({
        'name': 'S2',
        'run': {'Data': {'Sample_ID': 'S1'}},
        'general': {'output_directory': str(tmp_path / 'S2')},
        'quast': {'N50': 12345},
    })
    mock_read_metadata.return_value = saved

    result = populate_metadata(
        basic_assembly=False,
        commit='abc123',
        fastq_name='S2',
        logger=logging.getLogger('metadata'),
        samples=[],
        sequence_path=str(tmp_path),
        data={
            'Data': [
                {'Sample_ID': 'S1', 'Sample_Plate': 'Plate1'},
                {'Sample_ID': 'S2', 'Sample_Plate': 'Plate2'},
            ],
        },
        sample_number=1,
    )

    assert result[0].run.Data == {
        'Sample_ID': 'S2', 'Sample_Plate': 'Plate2'
    }
    assert result[0].quast.N50 == 12345


@patch('cowbat.set_run_metadata.read_metadata', return_value=None)
@patch('cowbat.set_run_metadata.sample_sheet_metadata_populate')
@patch('cowbat.set_run_metadata.make_path')
def test_populate_metadata_uses_sample_sheet_metadata(
    mock_make_path, mock_sheet_populate, mock_read_metadata, tmp_path
):
    """Populate new metadata through the sample-sheet branch."""
    populated = object()
    mock_sheet_populate.return_value = populated
    samples = []

    result = populate_metadata(
        basic_assembly=False,
        commit='abc123',
        fastq_name='sample1',
        logger=logging.getLogger('metadata'),
        samples=samples,
        sequence_path=str(tmp_path),
        data={'Header': {}},
        sample_number=1,
    )

    assert result == [populated]
    mock_make_path.assert_called_once()
    mock_sheet_populate.assert_called_once()
    mock_read_metadata.assert_called_once()


@patch('cowbat.set_run_metadata.read_length')
def test_basic_metadata_sets_log_paths_using_pipeline_field_names(
    mock_read_length, tmp_path
):
    """Expose per-sample log paths under the fields used by pipeline stages."""
    sample = CustomBox({
        'name': 'sample1',
        'general': {'output_directory': str(tmp_path / 'sample1')},
    })

    populated = basic_metadata_populate(
        commit='abc123',
        fastq_name='sample1',
        logger=logging.getLogger('metadata'),
        metadata=sample,
        output_dir=str(tmp_path / 'sample1'),
        sequence_path=str(tmp_path),
    )

    assert populated.general.log_out == str(
        tmp_path / 'sample1' / 'sample1_log_out.txt'
    )
    assert populated.general.log_err == str(
        tmp_path / 'sample1' / 'sample1_log_err.txt'
    )
    mock_read_length.assert_called_once()


def test_read_length_decode_and_calculate_helpers(tmp_path):
    """Handle plain FASTQ reads, decoding failures, and empty content."""
    fastq = tmp_path / 'reads.fastq'
    fastq.write_text('@r1\nACGT\n+\n!!!!\n')
    assert read_first_1000_lines(
        file_path=str(fastq), logger=logging.getLogger('metadata')
    ) == b'@r1\nACGT\n+\n!!!!\n'
    assert calculate_read_length(
        logger=logging.getLogger('metadata'), reads='@r1\nACGT\n+\n!!!!\n'
    ) == 4
    assert calculate_read_length(
        logger=logging.getLogger('metadata'), reads=None
    ) == 0
    assert calculate_read_length(
        logger=logging.getLogger('metadata'), reads=''
    ) == 0

    sample = CustomBox({'name': 'sample1', 'run': {}})
    assert decode_bytes(
        attr='forward_length', data=b'ACGT',
        logger=logging.getLogger('metadata'), sample=sample
    ) == 'ACGT'
    assert decode_bytes(
        attr='forward_length', data=b'\xff',
        logger=logging.getLogger('metadata'), sample=sample
    ) is None
    assert sample.run.forward_length == 0


def test_read_length_sets_single_end_reverse_length(tmp_path):
    """Set reverse length to zero for a single-end FASTQ sample."""
    sample = CustomBox({
        'name': 'sample1',
        'general': {'fastq_files': [str(tmp_path / 'reads.fastq')]},
        'run': {},
    })
    with patch(
        'cowbat.set_run_metadata.read_first_1000_lines',
        return_value=b'@r1\nACGT\n+\n!!!!\n',
    ):
        read_length(logger=logging.getLogger('metadata'), sample=sample)

    assert sample.run.forward_length == 4
    assert sample.run.reverse_length == 0
