#!/usr/bin/env python3

"""
Create the final summary report for the Teacup COWBAT pipeline.

The older assembly pipeline reporter depends on metadata objects and field
names that are not used by Teacup.  This module therefore reads the fields
created by the Teacup stages directly and tolerates analyses that were
skipped or did not produce a result.
"""

# Standard library imports
import csv
import logging
import os
from datetime import datetime
from typing import Any, Iterable, List

# Third-party imports
from olctools.accessoryFunctions.metadata import CustomBox

# Local imports
__author__ = 'adamkoziol'


REPORT_HEADERS = (
    'SeqID',
    'SampleName',
    'SamplePlate',
    'ReferenceGenus',
    'MASHReference',
    'MASHHashes',
    'SixteensMatch',
    'SixteensPercentID',
    'ConfindrContamination',
    'N50',
    'NumContigs',
    'TotalLength',
    'MeanInsertSize',
    'InsertSizeSTD',
    'AverageCoverageDepth',
    'CoverageDepthSTD',
    'PercentGC',
    'PredictedGenes',
    'PredictedGenesOver3000bp',
    'PredictedGenesOver1000bp',
    'PredictedGenesOver500bp',
    'PredictedGenesUnder500bp',
    'RMLSTSequenceType',
    'RMLSTMatchingAlleles',
    'MLSTStatus',
    'MLSTSequenceTypes',
    'MLSTAlleles',
    'GeneSeekrStatus',
    'GeneSeekrPresence',
    'ECTyperSerotype',
    'SISTRSerovar',
    'SISTRSerogroup',
    'SISTRH1',
    'SISTRH2',
    'SISTRSerovarCgMLST',
    'STECProfile',
    'GDCS',
    'AssemblyDate',
    'PipelineVersion',
    'Database',
    'DatabaseDownloadDate',
    'ConfindrStatus',
)

LEGACY_HEADERS = (
    'SeqID', 'SampleName', 'Genus', 'SequencingDate', 'Analyst',
    'SamplePurity', 'N50', 'NumContigs', 'TotalLength', 'MeanInsertSize',
    'InsertSizeSTD', 'AverageCoverageDepth', 'CoverageDepthSTD', 'PercentGC',
    'MASH_ReferenceGenome', 'MASH_NumMatchingHashes', '16S_result',
    '16S_PercentID', 'rMLST_Result', 'MLST_Result', 'MLST_gene_1_allele',
    'MLST_gene_2_allele', 'MLST_gene_3_allele', 'MLST_gene_4_allele',
    'MLST_gene_5_allele', 'MLST_gene_6_allele', 'MLST_gene_7_allele',
    'CoreGenesPresent', 'E_coli_Serotype', 'SISTR_serovar_antigen',
    'SISTR_serovar_cgMLST', 'SISTR_serogroup', 'SISTR_h1', 'SISTR_h2',
    'SISTR_serovar', 'GeneSeekr_Profile', 'Vtyper_Profile', 'AMR_Profile',
    'AMR Resistant/Sensitive', 'PlasmidProfile', 'TotalPredictedGenes',
    'PredictedGenesOver3000bp', 'PredictedGenesOver1000bp',
    'PredictedGenesOver500bp', 'PredictedGenesUnder500bp', 'NumClustersPF',
    'PercentReadsPhiX', 'ErrorRate', 'LengthForwardRead',
    'LengthReverseRead', 'RealTimeStrain', 'Flowcell', 'MachineName',
    'PipelineVersion', 'AssemblyDate', 'ConfindrContamSNVs',
    'cgMLST_Result', 'Database', 'DatabaseDownloadDate',
)


def _get_value(source: Any, *attributes: str, default: Any = 'ND') -> Any:
    """Return the first available attribute from ``source``."""
    for attribute in attributes:
        if source is None:
            return default
        try:
            source = getattr(source, attribute)
        except AttributeError:
            return default
    return source if source not in (None, '') else default


def _get_first_value(
    source: Any,
    attributes: tuple[str, ...],
    *,
    default: Any = 'ND'
) -> Any:
    """Return the first non-empty field from a metadata object."""
    for attribute in attributes:
        value = _get_value(source, attribute, default=None)
        if value not in (None, ''):
            return value
    return default


def _format_value(value: Any) -> str:
    """Convert metadata values into stable, tab-safe report text."""
    if value in (None, ''):
        return 'ND'
    if isinstance(value, (dict, list, tuple, set)) and not value:
        return 'ND'
    if isinstance(value, dict):
        return ';'.join(
            f'{key}={_format_value(item)}'
            for key, item in sorted(
                value.items(), key=lambda pair: str(pair[0])
            )
        )
    if isinstance(value, (list, tuple, set)):
        return ';'.join(_format_value(item) for item in value)
    if isinstance(value, str) and value.strip().casefold() in {'na', 'n/a'}:
        return 'ND'
    return str(value).replace('\t', ' ').replace('\n', ' ')


def _database_download_date(*, reference_file_path: str) -> str:
    """Read the database download date, if the database records one."""
    try:
        with open(
            os.path.join(reference_file_path, 'download_date'),
            'r',
            encoding='utf-8'
        ) as date_file:
            return date_file.readline().strip() or 'ND'
    except (FileNotFoundError, OSError):
        return 'ND'


def database_version_from_path(*, reference_file_path: str) -> str:
    """Return the date suffix from a suite-version folder when present."""
    folder_name = os.path.basename(os.path.normpath(reference_file_path))
    suite, separator, version = folder_name.rpartition('-')
    if (
        separator
        and suite.casefold() in {'cowbat', 'teacup'}
        and len(version) == 6
        and version.isdigit()
    ):
        return version
    return folder_name


def _rmlst_sequence_type(*, sample: CustomBox, allele_calls: Any) -> str:
    """Extract the best rST, or mark samples with calls as novel profiles."""
    rmlst = _get_value(sample, 'rmlst', default=None)
    sequence_type = _get_first_value(
        rmlst, ('sequencetype', 'sequence_type'), default=None
    )
    if sequence_type in (None, '', []):
        matches = _get_value(rmlst, 'matches', default=None)
        sequence_type = _get_first_value(
            matches, ('rSTs', 'sequence_types'), default=None
        )
    if sequence_type in (None, '', []):
        sequence_type = 'new' if allele_calls else 'ND'
    return _format_value(sequence_type)


def _rmlst_matching_alleles(*, sample: CustomBox) -> str:
    """Return the best profile's matched/total allele count."""
    match_details = _get_value(
        sample, 'rmlst', 'matches', 'match_details', default=None
    )
    if match_details:
        best_match = match_details[0]
        if isinstance(best_match, dict):
            matched = best_match.get('matches')
            total = best_match.get('total')
        else:
            matched = getattr(best_match, 'matches', None)
            total = getattr(best_match, 'total', None)
        if matched is not None:
            return f'{matched}/{total}' if total is not None else str(matched)

    allele_calls = _get_value(sample, 'rmlst', 'allele_calls', default=None)
    if isinstance(allele_calls, dict):
        count = sum(
            len(alleles) if isinstance(alleles, (list, tuple, set))
            else int(bool(alleles))
            for alleles in allele_calls.values()
        )
        return str(count) if count else 'ND'
    return 'ND'


def _confindr_status(confindr: Any) -> str:
    """Normalize ConFindr status while preserving failed analyses."""
    genus = _get_first_value(
        confindr, ('genus', 'Genus'), default=None
    )
    if isinstance(genus, str) and genus.strip().casefold() == \
            'error processing sample':
        return 'Error'

    status = _get_first_value(
        confindr,
        ('contamination_status', 'ContamStatus', 'status'),
        default=None,
    )
    if status is False or (
        isinstance(status, str) and status.strip().casefold() == 'false'
    ):
        return 'Clean'
    if status is True or (
        isinstance(status, str) and status.strip().casefold() == 'true'
    ):
        return 'Contaminated'
    if isinstance(status, str) and status.strip().casefold() in {
        'clean', 'contaminated', 'error'
    }:
        return status.strip().title()
    return _format_value(status)


def _sample_row(
    *,
    commit: str,
    database_name: str,
    download_date: str,
    sample: CustomBox,
) -> List[str]:
    """Extract the Teacup report values for one sample."""
    run_data = _get_value(sample, 'run', 'Data', default=None)
    quast = _get_value(sample, 'quast', default=None)
    qualimap = _get_value(sample, 'qualimap', default=None)
    bakta = _get_value(sample, 'bakta', default=None)
    confindr = _get_value(sample, 'confindr', default=None)
    confindr_status = _confindr_status(confindr)
    confindr_contamination = _get_value(
        confindr, 'num_contaminated_snvs', default=None
    )
    if confindr_status == 'Error':
        confindr_contamination = 'ND'
    stec_profile = _get_first_value(
        _get_value(sample, 'stec', default=None),
        ('stx_profile', 'stx_profiles'),
        default=None,
    )
    if stec_profile in (None, '', []):
        stec_profile = _get_value(
            sample, 'verotoxin', 'verotoxin_subtypes_set'
        )
    rmlst_calls = _get_value(sample, 'rmlst', 'allele_calls', default=None)
    mlst_calls = _get_value(sample, 'mlst', 'allele_calls', default=None)
    mlst_matches = _get_value(sample, 'mlst', 'matches', default=None)
    mlst_types = _get_value(mlst_matches, 'sequence_types', default='ND')
    rmlst_sequence_type = _rmlst_sequence_type(
        sample=sample,
        allele_calls=rmlst_calls,
    )

    return [
        _format_value(_get_value(sample, 'name')),
        _format_value(_get_first_value(
            run_data, ('Sample_Name', 'Sample_ID')
        )),
        _format_value(_get_value(run_data, 'Sample_Plate')),
        _format_value(_get_value(sample, 'general', 'reference_genus')),
        _format_value(_get_value(sample, 'mash', 'closest_refseq')),
        _format_value(_get_value(sample, 'mash', 'num_matches')),
        _format_value(_get_first_value(
            _get_value(sample, 'sixteens', default=None),
            ('sixteens_match', 'best_subject'),
        )),
        _format_value(_get_value(
            sample, 'sixteens', 'percent_identity',
            default=_get_value(sample, 'sixteens', 'percent_id'),
        )),
        _format_value(confindr_contamination),
        _format_value(_get_value(quast, 'N50')),
        _format_value(_get_value(quast, 'num_contigs')),
        _format_value(_get_value(quast, 'Total_length')),
        _format_value(_get_value(quast, 'mean_insert')),
        _format_value(_get_value(quast, 'std_insert')),
        _format_value(_get_value(qualimap, 'MeanCoveragedata')),
        _format_value(_get_value(qualimap, 'StdCoveragedata')),
        _format_value(_get_value(quast, 'GC')),
        _format_value(_get_value(bakta, 'predicted_genes_total')),
        _format_value(_get_value(bakta, 'predicted_genes_over_3000bp')),
        _format_value(_get_value(bakta, 'predicted_genes_over_1000bp')),
        _format_value(_get_value(bakta, 'predicted_genes_over_500bp')),
        _format_value(_get_value(bakta, 'predicted_genes_under_500bp')),
        rmlst_sequence_type,
        _rmlst_matching_alleles(sample=sample),
        _format_value(_get_value(sample, 'mlst', 'status')),
        _format_value(mlst_types),
        _format_value(mlst_calls),
        _format_value(_get_value(sample, 'geneseekr', 'status')),
        _format_value(_get_value(sample, 'geneseekr', 'presence')),
        _format_value(_get_value(sample, 'ectyper', 'serotype')),
        _format_value(_get_value(sample, 'sistr', 'serovar')),
        _format_value(_get_value(sample, 'sistr', 'serogroup')),
        _format_value(_get_value(sample, 'sistr', 'h1')),
        _format_value(_get_value(sample, 'sistr', 'h2')),
        _format_value(_get_value(sample, 'sistr', 'serovar_cgmlst')),
        _format_value(stec_profile),
        _format_value(_get_value(sample, 'gdcs', 'core_results')),
        datetime.now().strftime('%Y-%m-%d'),
        commit,
        database_name,
        download_date,
        confindr_status,
    ]


def legacy_metadata_values(*, sample: CustomBox) -> dict[str, str]:
    """Extract legacy-only fields from a sample metadata object."""
    sample_run = _get_value(sample, 'run', default=None)
    run_data = _get_value(sample_run, 'Data', default=None)
    read_lengths = _get_value(sample_run, 'Reads', default=None)

    def run_value(*attributes: str) -> str:
        value = _get_first_value(sample_run, attributes, default=None)
        if value is None:
            value = _get_first_value(run_data, attributes, default=None)
        return _format_value(value)

    forward_length = _get_first_value(
        sample_run, ('forwardlength', 'forward_length'), default=None
    )
    if forward_length is None:
        forward_length = _get_first_value(
            read_lengths, ('forward_read_length', 'forward_length'),
            default=None,
        )
    reverse_length = _get_first_value(
        sample_run, ('reverselength', 'reverse_length'), default=None
    )
    if reverse_length is None:
        reverse_length = _get_first_value(
            read_lengths, ('reverse_read_length', 'reverse_length'),
            default=None,
        )

    confindr = _get_value(sample, 'confindr', default=None)
    confindr_status = _confindr_status(confindr)
    sample_purity = _get_first_value(
        confindr, ('sample_purity', 'is_pure', 'pure'), default=None
    )
    if confindr_status == 'Error':
        sample_purity = None
    elif sample_purity is None:
        if confindr_status == 'Clean':
            sample_purity = False
        elif confindr_status == 'Contaminated':
            sample_purity = True
    if sample_purity is None:
        sample_purity = _get_first_value(
            sample_run, ('SamplePurity', 'sample_purity'), default=None
        )
    if isinstance(sample_purity, bool):
        sample_purity = str(sample_purity).upper()

    legacy_sample_name = _get_first_value(
        sample_run, ('SamplePlate', 'Sample_Plate'), default=None
    )
    if legacy_sample_name is None:
        legacy_sample_name = _get_first_value(
            run_data, ('Sample_Plate', 'SamplePlate'), default=None
        )
    if legacy_sample_name is None:
        legacy_sample_name = _get_first_value(
            run_data, ('Sample_Name', 'Sample_ID'), default='ND'
        )

    rmlst_result = _rmlst_sequence_type(
        sample=sample,
        allele_calls=_get_value(sample, 'rmlst', 'allele_calls', default=None),
    )

    sistr = _get_value(sample, 'sistr', default=None)
    sistr_antigen = _get_first_value(
        sistr, ('serovar_antigen', 'o_antigen'), default=None
    )
    cgmlst_result = _get_first_value(
        _get_value(sample, 'cgmlst', default=None),
        ('sequencetype', 'sequence_type'), default=None,
    )

    return {
        'SampleName': _format_value(legacy_sample_name),
        'SequencingDate': run_value('Date', 'SequencingDate'),
        'Analyst': run_value('InvestigatorName', 'Analyst'),
        'SamplePurity': _format_value(sample_purity),
        'RMLSTResult': rmlst_result,
        'SISTRSerovarAntigen': _format_value(sistr_antigen),
        'NumClustersPF': run_value('NumberofClustersPF'),
        'PercentReadsPhiX': run_value('phix_aligned', 'PercentReadsPhiX'),
        'ErrorRate': run_value('error_rate', 'ErrorRate'),
        'LengthForwardRead': _format_value(forward_length),
        'LengthReverseRead': _format_value(reverse_length),
        'RealTimeStrain': run_value('Description', 'RealTimeStrain'),
        'Flowcell': run_value('flowcell', 'Flowcell'),
        'MachineName': run_value('instrument', 'MachineName'),
        'cgMLSTResult': _format_value(cgmlst_result),
    }


def _legacy_row(
    *,
    row: List[str],
    full_analysis: dict[str, str] | None = None,
) -> List[str]:
    """Map a pipeline row onto the legacy combinedMetadata schema."""
    not_available = 'ND'
    values = dict(zip(REPORT_HEADERS, row))
    full_analysis = full_analysis or {}

    genes = values['MLSTAlleles']
    allele_values = []
    if genes != not_available:
        for allele in genes.split(';'):
            gene, separator, value = allele.partition('=')
            if separator and gene and value and value != not_available:
                allele_values.append((gene, f'{gene}_{value}'))
        allele_values = [
            value for _, value in sorted(allele_values)
        ]

    rmlst_result = full_analysis.get(
        'RMLSTResult', values['RMLSTSequenceType']
    )
    if rmlst_result in (not_available, ''):
        rmlst_result = values['RMLSTSequenceType']

    mlst_result = values['MLSTSequenceTypes']
    if mlst_result in (not_available, ''):
        mlst_result = 'new' if allele_values else not_available

    return [
        values['SeqID'], full_analysis.get('SampleName', values['SampleName']),
        values['ReferenceGenus'],
        full_analysis.get('SequencingDate', not_available),
        full_analysis.get('Analyst', not_available),
        full_analysis.get('SamplePurity', not_available),
        values['N50'], values['NumContigs'],
        values['TotalLength'], values['MeanInsertSize'],
        values['InsertSizeSTD'], values['AverageCoverageDepth'],
        values['CoverageDepthSTD'], values['PercentGC'],
        values['MASHReference'], values['MASHHashes'], values['SixteensMatch'],
        values['SixteensPercentID'], rmlst_result,
        _format_value(mlst_result),
        *(allele_values[index] if index < len(allele_values) else not_available
          for index in range(7)),
        values['GDCS'], values['ECTyperSerotype'],
        full_analysis.get('SISTRSerovarAntigen', values['SISTRSerovar']),
        values['SISTRSerovarCgMLST'],
        values['SISTRSerogroup'], values['SISTRH1'], values['SISTRH2'],
        values['SISTRSerovar'], values['GeneSeekrPresence'],
        values['STECProfile'],
        full_analysis.get('AMR_Profile', not_available),
        full_analysis.get('AMR Resistant/Sensitive', not_available),
        full_analysis.get('PlasmidProfile', not_available),
        values['PredictedGenes'], values['PredictedGenesOver3000bp'],
        values['PredictedGenesOver1000bp'], values['PredictedGenesOver500bp'],
        values['PredictedGenesUnder500bp'],
        full_analysis.get('NumClustersPF', not_available),
        full_analysis.get('PercentReadsPhiX', not_available),
        full_analysis.get('ErrorRate', not_available),
        full_analysis.get('LengthForwardRead', not_available),
        full_analysis.get('LengthReverseRead', not_available),
        full_analysis.get('RealTimeStrain', not_available),
        full_analysis.get('Flowcell', not_available),
        full_analysis.get('MachineName', not_available),
        values['PipelineVersion'], values['AssemblyDate'],
        values['ConfindrContamination'],
        full_analysis.get('cgMLSTResult', not_available),
        values['Database'],
        values['DatabaseDownloadDate'],
    ]


def write_teacup_report(
    *,
    commit: str,
    logger: logging.Logger,
    metadata: Iterable[CustomBox],
    reference_file_path: str,
    report_path: str,
) -> List[CustomBox]:
    """Write the final Teacup summary report and return the metadata."""
    os.makedirs(report_path, exist_ok=True)
    database_name = database_version_from_path(
        reference_file_path=reference_file_path
    )
    download_date = _database_download_date(
        reference_file_path=reference_file_path
    )
    report = os.path.join(report_path, 'teacup_report.tsv')
    legacy_report = os.path.join(report_path, 'legacy_combinedMetadata.csv')
    metadata = list(metadata)

    rows = []
    legacy_rows = []
    with open(report, 'w', newline='', encoding='utf-8') as report_file:
        writer = csv.writer(report_file, delimiter='\t', lineterminator='\n')
        writer.writerow(REPORT_HEADERS)
        for sample in metadata:
            row = _sample_row(
                commit=commit,
                database_name=database_name,
                download_date=download_date,
                sample=sample,
            )
            rows.append(row)
            writer.writerow(row)
            legacy_rows.append(_legacy_row(
                row=row,
                full_analysis=legacy_metadata_values(sample=sample),
            ))

    with open(legacy_report, 'w', newline='', encoding='utf-8') as report_file:
        writer = csv.writer(report_file, lineterminator='\n')
        writer.writerow(LEGACY_HEADERS)
        writer.writerows(legacy_rows)

    logger.info('Created Teacup summary report: %s', report)
    return metadata