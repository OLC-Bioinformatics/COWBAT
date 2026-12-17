"""Unit tests for the Teacup COWBAT summary report."""

# Standard library imports
import csv
import logging

# Third-party imports
from olctools.accessoryFunctions.metadata import CustomBox

# Local imports
from cowbat.teacup_report import (
    LEGACY_HEADERS,
    REPORT_HEADERS,
    _legacy_row,
    write_teacup_report,
)


def test_write_teacup_report_extracts_available_values(tmp_path):
    """Write a report from Teacup metadata and preserve missing fields."""
    report_path = tmp_path / 'reports'
    database_path = tmp_path / 'teacup-261014'
    database_path.mkdir()
    (database_path / 'download_date').write_text('2024-01-02\n')
    sample = CustomBox({
        'name': 'sample1',
        'run': CustomBox({
            'Date': '2024-03-04',
            'InvestigatorName': 'Analyst A',
            'forwardlength': 301,
            'reverselength': 301,
            'Data': CustomBox({
                'Sample_Name': 'Sample 1',
                'Sample_Plate': 'Plate1',
            })
        }),
        'general': CustomBox(reference_genus='Escherichia'),
        'mash': CustomBox(
            closest_refseq='refseq-1',
            num_matches=42,
        ),
        'sixteens': CustomBox(
            sixteens_match='',
            best_subject='gi|123|ref|NR_000001.1| Escherichia coli 16S',
            percent_identity=100.0,
        ),
        'rmlst': CustomBox(
            allele_calls={'BACT1': ['12']},
            matches={
                'rSTs': ['8019'],
                'match_details': [{'matches': 1, 'total': 53}],
            },
        ),
        'mlst': CustomBox(
            allele_calls={'aroC': ['99'], 'dnaN': ['175']},
            matches={'sequence_types': ['639']},
        ),
        'confindr': CustomBox(sample_purity=False),
        'sistr': CustomBox(
            serovar_antigen='Amager|Orion',
            serovar='Orion',
        ),
        'seqsero2': CustomBox(
            status='complete',
            o_antigen_prediction='9',
            h1_antigen_prediction='g',
            h2_antigen_prediction='-',
            predicted_subspecies='enterica',
            predicted_antigenic_profile='9:g:-',
            predicted_serotype='Typhimurium',
        ),
        'gtdbtk': CustomBox(classification='d__Bacteria;p__Proteobacteria'),
        'bakta': CustomBox(predicted_genes_total=4000),
    })

    metadata = write_teacup_report(
        commit='test-version',
        logger=logging.getLogger(__name__),
        metadata=[sample],
        reference_file_path=str(database_path),
        report_path=str(report_path),
    )

    rows = (report_path / 'teacup_report.tsv').read_text().splitlines()
    assert metadata == [sample]
    assert rows[0].split('\t') == list(REPORT_HEADERS)
    report_values = dict(zip(REPORT_HEADERS, rows[1].split('\t')))
    assert report_values['SeqID'] == 'sample1'
    assert report_values['SampleName'] == 'Sample 1'
    assert report_values['SamplePlate'] == 'Plate1'
    assert report_values['ReferenceGenus'] == 'Escherichia'
    assert report_values['MASHReference'] == 'refseq-1'
    assert report_values['MASHHashes'] == '42'
    assert not any(header.startswith('SeqSero2') for header in REPORT_HEADERS)
    assert report_values['SixteensMatch'] == (
        'gi|123|ref|NR_000001.1| Escherichia coli 16S'
    )
    assert report_values['RMLSTSequenceType'] == '8019'
    assert report_values['RMLSTMatchingAlleles'] == '1/53'
    assert report_values['Database'] == '261014'
    assert 'RMLSTAlleles' not in REPORT_HEADERS
    assert 'GTDBTKClassification' not in REPORT_HEADERS
    assert 'ResFinderGenes' not in REPORT_HEADERS
    assert report_values['DatabaseDownloadDate'] == '2024-01-02'
    with open(
        report_path / 'legacy_combinedMetadata.csv',
        newline='',
        encoding='utf-8',
    ) as legacy_file:
        legacy_rows = list(csv.reader(legacy_file))
    assert legacy_rows[0] == list(LEGACY_HEADERS)
    assert legacy_rows[0] == (
        'SeqID,SampleName,Genus,SequencingDate,Analyst,SamplePurity,N50,'
        'NumContigs,TotalLength,MeanInsertSize,InsertSizeSTD,'
        'AverageCoverageDepth,CoverageDepthSTD,PercentGC,'
        'MASH_ReferenceGenome,MASH_NumMatchingHashes,16S_result,'
        '16S_PercentID,rMLST_Result,MLST_Result,MLST_gene_1_allele,'
        'MLST_gene_2_allele,MLST_gene_3_allele,MLST_gene_4_allele,'
        'MLST_gene_5_allele,MLST_gene_6_allele,MLST_gene_7_allele,'
        'CoreGenesPresent,E_coli_Serotype,SISTR_serovar_antigen,'
        'SISTR_serovar_cgMLST,SISTR_serogroup,SISTR_h1,SISTR_h2,'
        'SISTR_serovar,GeneSeekr_Profile,Vtyper_Profile,AMR_Profile,'
        'AMR Resistant/Sensitive,PlasmidProfile,TotalPredictedGenes,'
        'PredictedGenesOver3000bp,PredictedGenesOver1000bp,'
        'PredictedGenesOver500bp,PredictedGenesUnder500bp,NumClustersPF,'
        'PercentReadsPhiX,ErrorRate,LengthForwardRead,LengthReverseRead,'
        'RealTimeStrain,Flowcell,MachineName,PipelineVersion,AssemblyDate,'
        'ConfindrContamSNVs,cgMLST_Result,Database,DatabaseDownloadDate'
    ).split(',')
    assert len(legacy_rows[1]) == len(LEGACY_HEADERS)
    legacy_values = dict(zip(LEGACY_HEADERS, legacy_rows[1]))
    assert legacy_values['rMLST_Result'] == '8019'
    assert legacy_values['MLST_Result'] == '639'
    assert legacy_values['SampleName'] == 'Plate1'
    assert legacy_values['MLST_gene_1_allele'] == 'aroC_99'
    assert legacy_values['MLST_gene_2_allele'] == 'dnaN_175'
    assert legacy_values['SamplePurity'] == 'FALSE'
    assert legacy_values['SISTR_serovar_antigen'] == 'Amager|Orion'
    assert legacy_values['LengthForwardRead'] == '301'
    assert 'BACT1=12' not in legacy_rows[1]


def test_legacy_row_maps_teacup_values():
    """Map shared Teacup fields to their canonical legacy columns."""
    row = [f'value-{index}' for index in range(len(REPORT_HEADERS))]

    legacy = _legacy_row(row=row)
    values = dict(zip(LEGACY_HEADERS, legacy))

    assert values['SeqID'] == 'value-0'
    assert values['Genus'] == 'value-3'
    assert values['N50'] == 'value-9'
    assert values['MASH_ReferenceGenome'] == 'value-4'
    assert values['16S_PercentID'] == 'value-7'
    assert values['rMLST_Result'] == 'value-22'
    assert values['MLST_Result'] == 'value-25'
    assert values['CoreGenesPresent'] == 'value-36'
    assert values['GeneSeekr_Profile'] == 'value-28'
    assert values['PipelineVersion'] == 'value-38'
    assert values['DatabaseDownloadDate'] == 'value-40'


def test_teacup_report_preserves_confindr_and_stec_results(tmp_path):
    """Report boolean ConFindr states, errors, and plural STEC profiles."""
    report_path = tmp_path / 'reports'
    clean_sample = CustomBox({
        'name': 'clean',
        'confindr': CustomBox({
            'genus': 'Citrobacter',
            'num_contaminated_snvs': 0,
            'contamination_status': False,
        }),
        'stec': CustomBox({'stx_profiles': ['stx1', 'stx2']}),
    })
    failed_sample = CustomBox({
        'name': 'failed',
        'confindr': CustomBox({
            'genus': 'Error processing sample',
            'num_contaminated_snvs': 0,
            'contamination_status': False,
        }),
    })
    empty_profile_sample = CustomBox({
        'name': 'no-toxins',
        'stec': CustomBox({'stx_profiles': []}),
    })

    write_teacup_report(
        commit='test-version',
        logger=logging.getLogger(__name__),
        metadata=[clean_sample, failed_sample, empty_profile_sample],
        reference_file_path=str(tmp_path / 'database'),
        report_path=str(report_path),
    )

    with open(
        report_path / 'teacup_report.tsv', newline='', encoding='utf-8'
    ) as report_file:
        report_rows = list(csv.DictReader(report_file, delimiter='\t'))
    with open(
        report_path / 'legacy_combinedMetadata.csv',
        newline='',
        encoding='utf-8',
    ) as report_file:
        legacy_rows = list(csv.DictReader(report_file))

    assert report_rows[0]['ConfindrStatus'] == 'Clean'
    assert report_rows[0]['ConfindrContamination'] == '0'
    assert report_rows[0]['STECProfile'] == 'stx1;stx2'
    assert legacy_rows[0]['SamplePurity'] == 'FALSE'
    assert legacy_rows[0]['Vtyper_Profile'] == 'stx1;stx2'
    assert report_rows[1]['ConfindrStatus'] == 'Error'
    assert report_rows[1]['ConfindrContamination'] == 'ND'
    assert legacy_rows[1]['SamplePurity'] == 'ND'
    assert legacy_rows[1]['ConfindrContamSNVs'] == 'ND'
    assert report_rows[2]['STECProfile'] == 'ND'


def test_teacup_report_normalizes_unavailable_name_sentinels(tmp_path):
    """Treat exact NA sentinels as unavailable in both report schemas."""
    report_path = tmp_path / 'reports'
    samples = [
        CustomBox({
            'name': 'sample-na',
            'run': CustomBox({
                'Data': CustomBox({
                    'Sample_Name': 'N/A',
                    'Sample_Plate': 'NA',
                }),
            }),
        }),
    ]

    write_teacup_report(
        commit='test-version',
        logger=logging.getLogger(__name__),
        metadata=samples,
        reference_file_path=str(tmp_path / 'database'),
        report_path=str(report_path),
    )

    with open(
        report_path / 'teacup_report.tsv', newline='', encoding='utf-8'
    ) as report_file:
        report_row = next(csv.DictReader(report_file, delimiter='\t'))
    with open(
        report_path / 'legacy_combinedMetadata.csv',
        newline='',
        encoding='utf-8',
    ) as report_file:
        legacy_row = next(csv.DictReader(report_file))

    assert report_row['SampleName'] == 'ND'
    assert report_row['SamplePlate'] == 'ND'
    assert legacy_row['SampleName'] == 'ND'


def test_teacup_report_normalizes_empty_mlst_values(tmp_path):
    """Represent empty MLST calls as ND instead of blank report cells."""
    report_path = tmp_path / 'reports'
    samples = [
        CustomBox({
            'name': 'empty-loci',
            'mlst': CustomBox(
                status='complete',
                allele_calls={'glnA': [], 'gyrB': []},
                matches=CustomBox(sequence_types=[]),
            ),
        }),
        CustomBox({
            'name': 'no-database',
            'mlst': CustomBox(
                status='skipped',
                allele_calls={},
                matches=CustomBox(sequence_types=[]),
            ),
        }),
        CustomBox({
            'name': 'novel-profile',
            'mlst': CustomBox(
                status='complete',
                allele_calls={'adk': ['1']},
                matches=CustomBox(sequence_types=[]),
            ),
        }),
    ]

    write_teacup_report(
        commit='test-version',
        logger=logging.getLogger(__name__),
        metadata=samples,
        reference_file_path=str(tmp_path / 'database'),
        report_path=str(report_path),
    )

    with open(
        report_path / 'teacup_report.tsv', newline='', encoding='utf-8'
    ) as report_file:
        report_rows = list(csv.DictReader(report_file, delimiter='\t'))
    with open(
        report_path / 'legacy_combinedMetadata.csv',
        newline='',
        encoding='utf-8',
    ) as report_file:
        legacy_rows = list(csv.DictReader(report_file))

    assert report_rows[0]['MLSTSequenceTypes'] == 'ND'
    assert report_rows[0]['MLSTAlleles'] == 'glnA=ND;gyrB=ND'
    assert report_rows[1]['MLSTSequenceTypes'] == 'ND'
    assert report_rows[1]['MLSTAlleles'] == 'ND'
    assert report_rows[2]['MLSTSequenceTypes'] == 'ND'
    assert legacy_rows[0]['MLST_Result'] == 'ND'
    assert legacy_rows[0]['MLST_gene_1_allele'] == 'ND'
    assert legacy_rows[1]['MLST_Result'] == 'ND'
    assert legacy_rows[2]['MLST_Result'] == 'new'
    assert legacy_rows[2]['MLST_gene_1_allele'] == 'adk_1'