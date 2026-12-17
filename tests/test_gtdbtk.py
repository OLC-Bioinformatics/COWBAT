"""
Unit tests for GTDB-Tk analysis functions in the Teacup COWBAT pipeline
"""

# Standard imports
import logging
from unittest.mock import (
    mock_open,
    patch
)

# Third-party imports
from olctools.accessoryFunctions.metadata import CustomBox

# Local imports
from cowbat.gtdbtk import (
    gtdbtk,
    _link_assemblies,
    _locate_gtdbtk_report,
    _create_gtdbtk_command,
    parse_gtbdtk_output,
    extract_taxonomic_info
)


class TestGTDBTk:
    """
    Unit tests for Teacup COWBAT GTDB-Tk functions
    """

    @classmethod
    def setup_class(cls):
        """
        Setup method to initialize any state before tests run.
        """
        cls.log_file = 'tests/testdata/log.txt'
        cls.logger = logging.getLogger()
        cls.logger.setLevel(logging.DEBUG)
        cls.assembly_path = 'tests/testdata/assemblies'
        cls.reference_file_path = 'tests/testdata/reference'
        cls.report_path = 'tests/testdata/report'
        cls.threads = 4
        cls.metadata = [
            CustomBox({
                'name': 'sample1',
                'general': CustomBox({
                    'reference_genus': 'Genus1'
                }),
                'gtdbtk': CustomBox()
            })
        ]

    @patch('cowbat.gtdbtk._link_assemblies')
    @patch('cowbat.gtdbtk._create_gtdbtk_command')
    @patch('cowbat.gtdbtk._locate_gtdbtk_report')
    @patch('cowbat.gtdbtk.run_subprocess')
    @patch('cowbat.gtdbtk.write_to_log_file')
    def test_gtdbtk(
        self, mock_write_log, mock_run_subprocess, mock_locate_report,
        mock_create_command, mock_link_assemblies
    ):
        """
        Test the gtdbtk function.
        """
        # Test when report doesn't exist initially
        mock_locate_report.side_effect = [
            None,
            'report.tsv',
            'existing_report.tsv'
        ]
        mock_create_command.return_value = [
            'gtdbtk', 'classify_wf', '--out_dir', 'path with spaces'
        ]
        mock_run_subprocess.return_value = ('output', 'error')

        result = gtdbtk(
            assembly_path=self.assembly_path,
            log_file=self.log_file,
            logger=self.logger,
            reference_file_path=self.reference_file_path,
            report_path=self.report_path,
            threads=self.threads
        )

        mock_link_assemblies.assert_called_once_with(
            assembly_path=self.assembly_path
        )
        mock_create_command.assert_called_once()
        mock_run_subprocess.assert_called_once_with(
            command="gtdbtk classify_wf --out_dir 'path with spaces'"
        )
        assert mock_write_log.call_count == 2
        assert result == 'report.tsv'

        # Test when report already exists
        mock_locate_report.reset_mock()
        mock_locate_report.return_value = 'existing_report.tsv'

        result = gtdbtk(
            assembly_path=self.assembly_path,
            log_file=self.log_file,
            logger=self.logger,
            reference_file_path=self.reference_file_path,
            report_path=self.report_path,
            threads=self.threads
        )

        assert result == 'existing_report.tsv'
        mock_run_subprocess.assert_called_once()

    @patch('os.makedirs')
    @patch('cowbat.gtdbtk.glob')
    @patch('cowbat.gtdbtk.relative_symlink')
    def test_link_assemblies(
        self, mock_relative_symlink, mock_glob, mock_makedirs
    ):
        """
        Test the _link_assemblies function.
        """
        mock_glob.return_value = ['assembly1.fasta', 'assembly2.fasta']

        _link_assemblies(assembly_path=self.assembly_path)

        mock_makedirs.assert_called_once_with(
            f'{self.assembly_path}/genomes',
            exist_ok=True
        )
        assert mock_relative_symlink.call_count == 2

    @patch('cowbat.gtdbtk.glob')
    def test_locate_gtdbtk_report(self, mock_glob):
        """
        Test the _locate_gtdbtk_report function.
        """
        # Test when report exists
        mock_glob.return_value = ['gtdbtk.summary.tsv']
        result = _locate_gtdbtk_report(report_path=self.report_path)
        assert result == 'gtdbtk.summary.tsv'

        # Test when report doesn't exist
        mock_glob.return_value = []
        result = _locate_gtdbtk_report(report_path=self.report_path)
        assert result == ''

    def test_create_gtdbtk_command(self):
        """
        Test the _create_gtdbtk_command function.
        """
        result = _create_gtdbtk_command(
            assembly_path=self.assembly_path,
            reference_file_path=self.reference_file_path,
            report_path=self.report_path,
            threads=self.threads
        )

        expected_command = [
            'env',
            f'GTDBTK_DATA_PATH={self.reference_file_path}/gtdbtk/release_data',
            'gtdbtk', 'classify_wf',
            '--genome_dir', f'{self.assembly_path}/genomes',
            '--out_dir', self.report_path,
            '-x', 'fasta',
            '--cpus', str(self.threads)
        ]

        assert result == expected_command

    @patch('builtins.open', new_callable=mock_open)
    def test_parse_gtbdtk_output(self, mock_open_fix):
        """
        Test the parse_gtbdtk_output function.
        """
        # Mock CSV data
        mock_csv_data = (
            'user_genome\tclassification\tclosest_genome_reference\t'
            'closest_genome_reference_radius\tclosest_genome_taxonomy\n'
            'sample1\td__Bacteria;p__Proteobacteria;c__Gamma;o__Order;'
            'f__Family;g__Genus1;s__species1\tref_genome\t0.5\ttaxonomy'
            '\nunknown\td__Bacteria;p__Other\tref_other\t0.1\tother_taxonomy'
        )
        mock_open_fix.return_value.__enter__.return_value = \
            mock_csv_data.splitlines()

        # Test successful parsing
        result = parse_gtbdtk_output(
            metadata=self.metadata,
            report='report.tsv'
        )

        assert result[0].gtdbtk.classification == (
            'd__Bacteria;p__Proteobacteria;c__Gamma;o__Order;f__Family;'
            'g__Genus1;s__species1'
        )
        assert result[0].gtdbtk.closest_genome_reference == 'ref_genome'
        assert result[0].gtdbtk.closest_genome_reference_radius == '0.5'
        assert result[0].gtdbtk.closest_genome_taxonomy == 'taxonomy'

        # Test with missing report
        with patch('os.path.exists', return_value=False):
            try:
                parse_gtbdtk_output(metadata=self.metadata, report=None)
            except RuntimeError as error:
                assert str(error) == 'GTDB-Tk report not found'

    def test_extract_taxonomic_info(self):
        """
        Test the extract_taxonomic_info function.
        """
        sample = self.metadata[0]
        classification_str = (
            'd__Bacteria;p__Proteobacteria;c__Gamma;o__Order;f__Family;'
            'g__Genus1;s__species1'
        )

        result = extract_taxonomic_info(
            classification_str=classification_str,
            sample=sample
        )

        assert result.gtdbtk.domain == 'Bacteria'
        assert result.gtdbtk.phylum == 'Proteobacteria'
        assert result.gtdbtk.class_ == 'Gamma'
        assert result.gtdbtk.order == 'Order'
        assert result.gtdbtk.family == 'Family'
        assert result.gtdbtk.genus == 'Genus1'
        assert result.general.reference_genus == 'Genus1'
        assert result.gtdbtk.species == 'species1'

        # Test with incomplete classification string
        classification_str = 'd__Bacteria;p__Proteobacteria'
        result = extract_taxonomic_info(
            classification_str=classification_str,
            sample=sample
        )

        assert result.gtdbtk.domain == 'Bacteria'
        assert result.gtdbtk.phylum == 'Proteobacteria'
        assert result.gtdbtk.class_ == 'ND'
        assert result.gtdbtk.order == 'ND'
        assert result.gtdbtk.family == 'ND'
        assert result.gtdbtk.genus == 'ND'
        assert result.gtdbtk.species == 'ND'

        # Test with malformed classification string
        classification_str = 'malformed_string'
        result = extract_taxonomic_info(
            classification_str=classification_str,
            sample=sample
        )

        assert result.gtdbtk.domain == 'ND'
        assert result.gtdbtk.phylum == 'ND'
        assert result.gtdbtk.class_ == 'ND'
        assert result.gtdbtk.order == 'ND'
        assert result.gtdbtk.family == 'ND'
        assert result.gtdbtk.genus == 'ND'
        assert result.gtdbtk.species == 'ND'
