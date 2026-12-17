"""Tests for the full COWBAT final report adapter."""

import csv
import logging

from olctools.accessoryFunctions.metadata import CustomBox

from cowbat.cowbat_report import FULL_REPORT_HEADERS, write_cowbat_report
from cowbat.teacup_report import LEGACY_HEADERS


def test_write_cowbat_report_uses_full_pipeline_filenames(tmp_path):
    """Create combinedMetadata-compatible report filenames."""
    report_path = tmp_path / 'reports'
    database_path = tmp_path / 'cowbat-261014'
    database_path.mkdir()
    (database_path / 'download_date').write_text('2024-01-02\n')

    sample = CustomBox({
        'name': 'sample1',
        'rmlst': {
            'allele_calls': {'BACT1': ['1']},
            'matches': {
                'rSTs': ['8019'],
                'match_details': [{'matches': 1, 'total': 53}],
            },
        },
        'mlst': {'matches': {'sequence_types': ['42']}},
        'resfinder': {
            'resistance_genes': ['blaTEM'],
            'pipelineresults': ['blaTEM'],
            'predicted_phenotypes': ['ampicillin-resistant'],
        },
        'mobrecon': {'pipelineresults': ['IncF']},
        'phastest': {'status': 'complete'},
        'seqsero2': {
            'status': 'complete',
            'o_antigen_prediction': '9',
            'predicted_antigenic_profile': '9:g:-',
            'predicted_serotype': 'Typhimurium',
        },
        'virulence': {'results': ['stx1']},
    })
    metadata = write_cowbat_report(
        logger=logging.getLogger('cowbat-report'),
        metadata=[sample],
        reference_file_path=str(database_path),
        report_path=str(report_path),
    )

    assert metadata[0].name == 'sample1'
    tsv_lines = (report_path / 'combinedMetadata.tsv').read_text().splitlines()
    assert tsv_lines[0].split('\t') == list(FULL_REPORT_HEADERS)
    full_row = dict(zip(FULL_REPORT_HEADERS, tsv_lines[1].split('\t')))
    assert full_row['RMLSTSequenceType'] == '8019'
    assert full_row['RMLSTMatchingAlleles'] == '1/53'
    assert full_row['Database'] == '261014'
    assert full_row['ResFinderGenes'] == 'blaTEM'
    assert full_row['MOBReconPlasmids'] == 'IncF'
    assert full_row['PhastestStatus'] == 'complete'
    assert not any(header.startswith('SeqSero2') for header in FULL_REPORT_HEADERS)
    assert full_row['VirulenceGenes'] == 'stx1'
    with open(
        report_path / 'combinedMetadata.csv',
        newline='',
        encoding='utf-8',
    ) as legacy_file:
        legacy_rows = list(csv.reader(legacy_file))
    assert legacy_rows[0] == list(LEGACY_HEADERS)
    legacy_values = dict(zip(LEGACY_HEADERS, legacy_rows[1]))
    assert legacy_values['rMLST_Result'] == '8019'
    assert legacy_values['MLST_Result'] == '42'
    assert 'BACT1=1' not in legacy_rows[1]
    assert legacy_values['AMR_Profile'] == 'blaTEM'
    assert legacy_values['AMR Resistant/Sensitive'] == 'Resistant'
    assert legacy_values['PlasmidProfile'] == 'IncF'
    assert not (report_path / 'teacup_report.tsv').exists()
    assert not (report_path / 'legacy_combinedMetadata.csv').exists()
