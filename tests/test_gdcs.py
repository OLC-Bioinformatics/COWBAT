"""Unit tests for GDCS completeness calculations."""

# Standard library imports
import logging

# Third-party imports
from olctools.accessoryFunctions.metadata import CustomBox
import pytest

# Local imports
from cowbat.gdcs import (
    _apply_legacy_mismatches,
    _calculate_analysis_tally,
    _count_fasta_records,
    _count_loci_in_path,
    _discover_genus_directories,
    _find_case_insensitive_directory,
    _find_case_insensitive_fasta,
    _format_tally,
    _get_database_totals,
    _get_reference_genus,
    _has_unambiguous_call,
    _resolve_database_root,
    _write_report,
    gdcs,
)


def test_calculate_analysis_tally_counts_unambiguous_alleles():
    """Count one-call loci while excluding missing and ambiguous calls."""
    metadata = CustomBox({
        'allele_calls': {
            'abc': '1',
            'def': 'NA',
            'ghi': ['1', '2'],
            'jkl': {'allele': '4'},
        }
    })

    assert _calculate_analysis_tally(
        analysis_metadata=metadata,
        database_total=10,
    ) == (2, 4)
    assert _has_unambiguous_call(value='1') is True
    assert _has_unambiguous_call(value='NA') is False
    assert _has_unambiguous_call(value=['1', '2']) is False


def test_calculate_analysis_tally_supports_legacy_mismatches():
    """Apply legacy missing-locus semantics to the expected total."""
    metadata = CustomBox({
        'combined_metadata_results': ['abc', 'def', 'ghi'],
        'mismatchestosequencetype': [
            {'abc': 'NA (N)'},
            {'def': 'NA (1)'},
        ],
    })

    assert _calculate_analysis_tally(
        analysis_metadata=metadata,
        database_total=None,
    ) == (1, 2)


def test_format_tally_is_stable():
    """Format detected and expected locus counts for TSV output."""
    assert _format_tally((3, 7)) == '3/7'


def test_calculate_analysis_tally_supports_results_and_explicit_counts():
    """Use result maps and explicit present/total metadata as fallbacks."""
    results_metadata = CustomBox({
        'loci': ['abc', 'def', 'ghi'],
        'results': {'abc': {'1': {}}, 'def': {}, 'ghi': '1'},
    })
    assert _calculate_analysis_tally(
        analysis_metadata=results_metadata, database_total=9
    ) == (2, 3)

    explicit = CustomBox({'called_loci': '2', 'total_loci': '5'})
    assert _calculate_analysis_tally(
        analysis_metadata=explicit, database_total=9
    ) == (2, 5)

    missing = CustomBox({'genes_present': 'bad', 'genes_total': None})
    assert _calculate_analysis_tally(
        analysis_metadata=missing, database_total=4
    ) == (0, 4)
    assert _calculate_analysis_tally(
        analysis_metadata=None, database_total=6
    ) == (0, 6)


def test_unambiguous_call_and_legacy_mismatch_variants():
    """Handle scalar, mapping, iterable, and legacy mismatch values."""
    assert _has_unambiguous_call(value={'a': 1}) is True
    assert _has_unambiguous_call(value={}) is False
    assert _has_unambiguous_call(value=(1,)) is True
    assert _has_unambiguous_call(value=None) is False
    assert _has_unambiguous_call(value=' none ') is False

    assert _apply_legacy_mismatches(
        analysis_metadata={'mismatches_to_sequence_type': [
            {'abc': 'NA (N)'}, {'def': 'NA (1)'}, {'ghi': '2'}
        ]},
        present=3,
        expected=3,
    ) == (1, 2)


def test_resolve_database_layout_and_discover_genera(tmp_path):
    """Prefer the outer GDCS layout and support the nested legacy layout."""
    outer = tmp_path / 'GDCS'
    outer.mkdir()
    (outer / 'Salmonella').mkdir()
    assert _resolve_database_root(reference_file_path=str(tmp_path)) == str(outer)
    assert _discover_genus_directories(database_root=str(outer)) == {
        'salmonella': str(outer / 'Salmonella')
    }

    nested_root = tmp_path / 'nested' / 'GDCS' / 'GDCS'
    nested_root.mkdir(parents=True)
    (nested_root / 'Escherichia').mkdir()
    assert _resolve_database_root(
        reference_file_path=str(tmp_path / 'nested')
    ) == str(nested_root)

    empty = tmp_path / 'empty'
    empty.mkdir()
    with pytest.raises(FileNotFoundError, match='No GDCS'):
        _resolve_database_root(reference_file_path=str(empty))


def test_database_totals_support_directories_files_and_prefixed_fastas(tmp_path):
    """Count loci from analysis directories, named FASTAs, and prefixed files."""
    genus = tmp_path / 'Salmonella'
    genus.mkdir()
    mlst_dir = genus / 'MLST'
    mlst_dir.mkdir()
    (mlst_dir / 'abc.fa').write_text('>a\nAC\n>b\nGT\n')
    (genus / 'rMLST.fasta').write_text('>r1\nAC\n>r2\nGT\n')
    (genus / 'cgMLST_1.fa').write_text('>c\nAC\n')
    (genus / 'cgMLST_2.fa').write_text('>d\nGT\n')

    assert _get_database_totals(genus_path=str(genus)) == {
        'mlst': 2, 'rmlst': 2, 'cgmlst': 2
    }
    assert _find_case_insensitive_directory(
        parent=str(genus), name='mlst'
    ) == str(mlst_dir)
    assert _find_case_insensitive_fasta(
        parent=str(genus), stem='rmlst'
    ) == str(genus / 'rMLST.fasta')
    assert _count_fasta_records(path=str(genus / 'rMLST.fasta')) == 2
    assert _count_loci_in_path(path=str(mlst_dir)) == 2


def test_gdcs_processes_sample_and_writes_report(tmp_path):
    """Calculate totals and emit the run-level GDCS report."""
    root = tmp_path / 'GDCS' / 'Salmonella'
    (root / 'MLST').mkdir(parents=True)
    (root / 'MLST' / 'loci.fa').write_text('>a\nAC\n>b\nGT\n')
    report_dir = tmp_path / 'reports'
    sample = CustomBox({
        'name': 'sample1',
        'general': {'reference_genus': 'Salmonella'},
        'mlst': {'allele_calls': {'a': ['1'], 'b': []}},
    })

    result = gdcs(
        logger=logging.getLogger('gdcs'),
        metadata=[sample],
        reference_file_path=str(tmp_path),
        report_path=str(report_dir),
    )

    assert result == [sample]
    assert sample.gdcs.core_results == '1/2'
    assert (report_dir / 'gdcs.tsv').read_text().splitlines()[1] == (
        'sample1\tSalmonella\t1/2\t1/2\t0/0\t0/0'
    )


def test_write_report_and_reference_genus_fallback(tmp_path):
    """Write headers and support legacy reference-genus metadata."""
    report = tmp_path / 'gdcs.tsv'
    _write_report(report=str(report), rows=[['s', 'ND', '0/0', '0/0', '0/0', '0/0']])
    assert len(report.read_text().splitlines()) == 2
    assert _get_reference_genus(sample=CustomBox(
        general={'closestrefseqgenus': 'Listeria'}
    )) == 'Listeria'
