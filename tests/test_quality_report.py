# tests/test_quality_report.py

"""
Unit tests for quality report functions in the Teacup COWBAT pipeline
"""

# Standard imports
from datetime import datetime
import logging
import os
from types import SimpleNamespace
from unittest.mock import (
    mock_open,
    patch
)

# Third-party imports
from olctools.accessoryFunctions.metadata import CustomBox

# Import functions directly from cowbat.quality_report
from cowbat.quality_report import (
    QUALITY_HEADERS,
    _determine_download_date,
    extract_attribute,
    extract_n50,
    generate_sample_data,
    write_quality_report
)

# Import version from cowbat.teacup_version
from cowbat.teacup_version import __version__


class TestQualityReport:
    """
    Unit tests for Teacup COWBAT quality report functions
    """

    @classmethod
    def setup_class(cls):
        """
        Setup method to initialize any state before tests run.
        """
        cls.commit = __version__
        cls.log_file = 'tests/testdata/log.txt'
        cls.logger = logging.getLogger()
        cls.logger.setLevel(logging.DEBUG)
        cls.reference_file_path = 'tests/testdata/reference'
        cls.report_path = 'tests/testdata/report'
        cls.sequence_path = 'tests/testdata/sequence'
        cls.metadata = [
            CustomBox({
                'name': 'sample1',
                'run': CustomBox(Data=CustomBox(Sample_Plate='Plate1')),
                'general': CustomBox(
                    reference_genus='Genus1',
                    log_out='sample1_log_out.txt'
                ),
                'confindr': CustomBox(num_contaminated_snvs=5),
                'quast': CustomBox(
                    N50=5000,
                    num_contigs=10,
                    Total_length=50000,
                    mean_insert=300,
                    std_insert=30,
                    GC=50
                ),
                'qualimap': CustomBox(
                    MeanCoveragedata=30,
                    StdCoveragedata=5
                ),
                'mash': CustomBox(
                    closest_refseq='RefSeq1',
                    num_matches=100
                ),
                'bakta': CustomBox(
                    predicted_genes_total=4000,
                    predicted_genes_over_3000bp=10,
                    predicted_genes_over_1000bp=50,
                    predicted_genes_over_500bp=100,
                    predicted_genes_under_500bp=3840
                )
            })
        ]

    def test_extract_attribute(self):
        """
        Test the extract_attribute function.
        """
        sample = self.metadata[0]
        assert extract_attribute(
            attribute='name',
            logger=self.logger,
            sample=sample
        ) == 'sample1\t'
        assert extract_attribute(
            attribute='missing',
            logger=self.logger,
            sample=sample
        ) == 'NA\t'
        assert extract_attribute(
            attribute='optional_value',
            logger=self.logger,
            sample=SimpleNamespace(optional_value=None),
            number=True
        ) == '0\t'
        assert extract_attribute(
            attribute='Sample_Plate',
            logger=self.logger,
            sample=sample.run.Data
        ) == 'Plate1\t'
        assert extract_attribute(
            attribute='reference_genus',
            logger=self.logger,
            sample=sample.general
        ) == 'Genus1\t'
        assert extract_attribute(
            attribute='num_contaminated_snvs',
            logger=self.logger,
            sample=sample.confindr,
            number=True
        ) == '5\t'
        assert extract_attribute(
            attribute='N50',
            logger=self.logger,
            sample=sample.quast,
            number=True
        ) == '5000\t'
        assert extract_attribute(
            attribute='num_contigs',
            logger=self.logger,
            sample=sample.quast,
            number=True
        ) == '10\t'
        assert extract_attribute(
            attribute='Total_length',
            logger=self.logger,
            sample=sample.quast,
            number=True
        ) == '50000\t'
        assert extract_attribute(
            attribute='mean_insert',
            logger=self.logger,
            sample=sample.quast,
            number=True
        ) == '300\t'
        assert extract_attribute(
            attribute='std_insert',
            logger=self.logger,
            sample=sample.quast,
            number=True
        ) == '30\t'
        assert extract_attribute(
            attribute='MeanCoveragedata',
            logger=self.logger,
            sample=sample.qualimap,
            number=True
        ) == '30\t'
        assert extract_attribute(
            attribute='StdCoveragedata',
            logger=self.logger,
            sample=sample.qualimap,
            number=True
        ) == '5\t'
        assert extract_attribute(
            attribute='GC',
            logger=self.logger,
            sample=sample.quast,
            number=True
        ) == '50\t'
        assert extract_attribute(
            attribute='closest_refseq',
            logger=self.logger,
            sample=sample.mash
        ) == 'RefSeq1\t'
        assert extract_attribute(
            attribute='num_matches',
            logger=self.logger,
            sample=sample.mash,
            number=True
        ) == '100\t'
        assert extract_attribute(
            attribute='predicted_genes_total',
            logger=self.logger,
            sample=sample.bakta,
            number=True
        ) == '4000\t'
        assert extract_attribute(
            attribute='predicted_genes_over_3000bp',
            logger=self.logger,
            sample=sample.bakta,
            number=True
        ) == '10\t'
        assert extract_attribute(
            attribute='predicted_genes_over_1000bp',
            logger=self.logger,
            sample=sample.bakta,
            number=True
        ) == '50\t'
        assert extract_attribute(
            attribute='predicted_genes_over_500bp',
            logger=self.logger,
            sample=sample.bakta,
            number=True
        ) == '100\t'
        assert extract_attribute(
            attribute='predicted_genes_under_500bp',
            logger=self.logger,
            sample=sample.bakta,
            number=True
        ) == '3840\t'

    def test_extract_n50(self):
        """
        Test the extract_n50 function.
        """
        sample = self.metadata[0]
        assert extract_n50(
            logger=self.logger,
            sample=sample
        ) == '5000\t'
        sample.quast.N50 = 0
        assert extract_n50(
            logger=self.logger,
            sample=sample
        ) == '0\t'
        del sample.quast.N50
        assert extract_n50(
            logger=self.logger,
            sample=sample
        ) == 'NA\t'

    @patch('builtins.open', new_callable=mock_open, read_data='2023-01-01')
    def test_determine_download_date(self, mock_open_instance):
        """
        Test the _determine_download_date function.
        """
        download_date = _determine_download_date(
            reference_file_path=self.reference_file_path
        )
        mock_open_instance.assert_called_once_with(
            os.path.join(
                self.reference_file_path, 'download_date'
            ),
            'r', encoding='utf-8'
        )
        assert download_date == '2023-01-01'

    def test_determine_download_date_returns_nd_when_missing(self, tmp_path):
        """Use ND when the database has no download-date marker."""
        assert _determine_download_date(
            reference_file_path=str(tmp_path)
        ) == 'ND'

    @patch('cowbat.quality_report._determine_download_date')
    def test_generate_sample_data(self, mock_determine_download_date):
        """
        Test the generate_sample_data function.
        """
        mock_determine_download_date.return_value = '2023-01-01'
        sample = self.metadata[0]
        sample.quast.N50 = 5000  # Ensure N50 is set correctly
        sample_data = generate_sample_data(
            commit=self.commit,
            logger=self.logger,
            reference_file_path=self.reference_file_path,
            sample=sample
        )
        expected_data = (
            'sample1\tPlate1\tGenus1\t5\t5000\t10\t50000\t300\t30\t30\t5\t50\t'
            f'RefSeq1\t100\t4000\t10\t50\t100\t3840\t'
            f'{datetime.now().strftime("%Y-%m-%d")}\t{__version__}\t'
            'reference\t2023-01-01\n'
        )
        assert sample_data == expected_data

    def test_generate_sample_data_flattens_embedded_tsv_whitespace(
        self, monkeypatch
    ):
        """Mash reference text must not create extra quality-report rows."""
        monkeypatch.setattr(
            self.metadata[0].mash,
            'closest_refseq',
            'Citrobacter braakii\nstrain\tDSM 17596',
        )

        sample_data = generate_sample_data(
            commit=self.commit,
            logger=self.logger,
            reference_file_path=self.reference_file_path,
            sample=self.metadata[0],
        )
        values = sample_data.rstrip('\n').split('\t')

        assert sample_data.count('\n') == 1
        assert len(values) == len(QUALITY_HEADERS)
        assert values[12] == 'Citrobacter braakii strain DSM 17596'

    def test_generate_sample_data_uses_folder_version(self, tmp_path):
        """Read the database version from the suite/date directory."""
        reference_file_path = tmp_path / 'teacup-261014'
        reference_file_path.mkdir()
        sample_data = generate_sample_data(
            commit=self.commit,
            logger=self.logger,
            reference_file_path=str(reference_file_path),
            sample=self.metadata[0],
        )
        values = dict(zip(
            QUALITY_HEADERS,
            sample_data.rstrip('\n').split('\t'),
        ))

        assert values['Database'] == '261014'

    @patch('cowbat.quality_report._determine_download_date', return_value='ND')
    def test_generate_sample_data_without_sample_sheet_data(self, _):
        """Basic FASTQ runs have run metadata but no run.Data object."""
        sample = CustomBox({
            'name': 'basic_sample',
            'run': {'Sample_Plate': 'NA'},
            'general': {},
            'confindr': {},
            'quast': {},
            'qualimap': {},
            'mash': {},
            'bakta': {},
        })

        sample_data = generate_sample_data(
            commit=self.commit,
            logger=self.logger,
            reference_file_path=self.reference_file_path,
            sample=sample
        )

        assert sample_data.startswith('basic_sample\tNA\t')

    @patch('builtins.open', new_callable=mock_open)
    @patch('cowbat.quality_report.generate_sample_data')
    def test_write_quality_report(
        self, mock_generate_sample_data, mock_open_instance
    ):
        """
        Test the write_quality_report function.
        """
        mock_generate_sample_data.return_value = (
            'sample1\tPlate1\tGenus1\t5\t5000\t10\t50000\t300\t30\t30\t5\t50\t'
            f'RefSeq1\t100\t4000\t10\t50\t100\t3840\t'
            f'{datetime.now().strftime("%Y-%m-%d")}\t{__version__}\t'
            'reference\t2023-01-01\n'
        )
        write_quality_report(
            commit=self.commit,
            log_file=self.log_file,
            logger=self.logger,
            metadata=self.metadata,
            reference_file_path=self.reference_file_path,
            report_path=self.report_path,
            sequence_path=self.sequence_path
        )

        # Get the actual written content
        handle = mock_open_instance()
        written_content = ''.join(
            call.args[0] for call in handle.write.call_args_list
        )

        # Assertions
        assert (
            'SeqID\tSample_Name\tGenus\tConfindr_Contaminated_SNVs\tN50\t'
            'Num_Contigs\tTotal_Length\tMean_Insert_Size\tInsert_Size_STD'
            '\tAverage_Coverage_Depth\tCoverage_Depth_STD\tPercent_GC\t'
            'MASH_Reference_Genome\tMASH_Num_Matching_Hashes\t'
            'Total_Predicted_Genes\tPredicted_Genes_Over_3000bp\t'
            'Predicted_Genes_Over_1000bp\tPredicted_Genes_Over_500bp\t'
            'Predicted_Genes_Under_500bp\tAssembly_Date\tPipeline_Version\t'
            'Database\tDatabase_Download_Date\n'
        ) in written_content
        assert (
            'sample1\tPlate1\tGenus1\t5\t5000\t10\t50000\t300\t30\t30\t5\t50'
            '\tRefSeq1\t100\t4000\t10\t50\t100\t3840\t'
        ) in written_content
        assert (
            f'{datetime.now().strftime("%Y-%m-%d")}\t{__version__}\treference'
            '\t2023-01-01\n'
        ) in written_content

    @patch('cowbat.quality_report.multi_qc')
    @patch('cowbat.quality_report.generate_sample_data', return_value='s\tNA\n')
    def test_write_quality_report_writes_file_and_cleans_na(
        self, mock_generate_sample_data, mock_multi_qc, tmp_path
    ):
        """Write a report to disk and normalize missing values to ND."""
        result = write_quality_report(
            commit=self.commit,
            log_file=self.log_file,
            logger=self.logger,
            metadata=self.metadata,
            reference_file_path=self.reference_file_path,
            report_path=str(tmp_path),
            sequence_path=self.sequence_path
        )

        report = tmp_path / 'quality_report.tsv'
        assert result is self.metadata
        assert report.read_text(encoding='utf-8').endswith('s\tND\n')
        mock_multi_qc.assert_called_once_with(
            log_file=self.log_file,
            logger=self.logger,
            metadata=self.metadata,
            report_path=str(tmp_path),
            sequence_path=self.sequence_path
        )
        mock_generate_sample_data.assert_called_once()
