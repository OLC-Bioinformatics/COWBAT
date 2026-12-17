"""
Unit tests for assembly evaluation functions in the Teacup COWBAT pipeline
"""

# Standard imports
import logging
from unittest.mock import patch, MagicMock

# Third-party imports
from box import BoxList
from olctools.accessoryFunctions.metadata import CustomBox

# Local imports
from cowbat.assembly_evaluation import AssemblyEvaluation, Parser


class TestAssemblyEvaluation:
    """
    Unit tests for Teacup COWBAT assembly evaluation functions
    """

    @classmethod
    def setup_class(cls):
        """
        Setup method to initialize any state before tests run.
        """
        cls.log_file = 'tests/testdata/log.txt'
        cls.logger = logging.getLogger()
        cls.logger.setLevel(logging.DEBUG)
        cls.sequence_path = 'tests/testdata/sequence'
        cls.threads = 4
        cls.metadata = [
            CustomBox({
                'name': 'sample1',
                'general': {
                    'output_directory': 'tests/testdata/output',
                    'trimmed_corrected_fastq_files': [
                        'tests/testdata/sample1.fastq'
                    ],
                    'log_out': 'tests/testdata/output/sample1.log',
                    'log_err': 'tests/testdata/output/sample1.err'
                },
                'commands': {},
                'quast': CustomBox({
                    'output_dir': 'tests/testdata/output/quast',
                    'sorted_bam':
                        'tests/testdata/output/quast/sample1_sorted.bam'
                }),
                'qualimap': CustomBox()
            })
        ]

    @patch('cowbat.assembly_evaluation.bowtie_build')
    @patch('cowbat.assembly_evaluation.bowtie_run')
    @patch('cowbat.assembly_evaluation.indexing')
    @patch('cowbat.assembly_evaluation.run_quast')
    @patch('cowbat.assembly_evaluation.parse_quast_report')
    @patch('cowbat.assembly_evaluation.qualimapper')
    @patch('cowbat.assembly_evaluation.parse_qualimap_report')
    @patch('cowbat.assembly_evaluation.clean_quast')
    @patch('cowbat.assembly_evaluation.extract_insert_size')
    @patch('cowbat.assembly_evaluation.calculate_weighted_insert_size')
    @patch('cowbat.assembly_evaluation.pilon')
    @patch('cowbat.assembly_evaluation.filter_contigs')
    def test_main(
        self,
        mock_filter_contigs,
        mock_pilon,
        mock_calculate_weighted_insert_size,
        mock_extract_insert_size,
        mock_clean_quast,
        mock_parse_qualimap_report,
        mock_qualimapper,
        mock_parse_quast_report,
        mock_run_quast,
        mock_indexing,
        mock_bowtie_run,
        mock_bowtie_build
    ):
        """
        Test the main method of the AssemblyEvaluation class.
        """
        mock_bowtie_build.return_value = self.metadata
        mock_bowtie_run.return_value = self.metadata
        mock_indexing.return_value = self.metadata
        mock_run_quast.return_value = self.metadata
        mock_parse_quast_report.return_value = self.metadata
        mock_qualimapper.return_value = self.metadata
        mock_parse_qualimap_report.return_value = self.metadata
        mock_clean_quast.return_value = None
        mock_extract_insert_size.return_value = self.metadata
        mock_calculate_weighted_insert_size.return_value = self.metadata
        mock_pilon.return_value = self.metadata
        mock_filter_contigs.return_value = self.metadata

        assembly_eval = AssemblyEvaluation(
            log_file=self.log_file,
            logger=self.logger,
            metadata=self.metadata,
            sequence_path=self.sequence_path,
            threads=self.threads
        )

        updated_metadata = assembly_eval.main()

        mock_bowtie_build.assert_called_once()
        mock_bowtie_run.assert_called_once()
        mock_indexing.assert_called_once()
        mock_run_quast.assert_called_once()
        mock_parse_quast_report.assert_called_once()
        mock_qualimapper.assert_called_once()
        mock_parse_qualimap_report.assert_called_once()
        mock_clean_quast.assert_called_once()
        mock_extract_insert_size.assert_called_once()
        mock_calculate_weighted_insert_size.assert_called_once()
        mock_pilon.assert_called_once()
        mock_filter_contigs.assert_called_once()
        assert updated_metadata == self.metadata

    def test_clear(self):
        """
        Test the clear method of the AssemblyEvaluation class.
        """
        assembly_eval = AssemblyEvaluation(
            log_file=self.log_file,
            logger=self.logger,
            metadata=self.metadata,
            sequence_path=self.sequence_path,
            threads=self.threads
        )

        assembly_eval.clear()

        for sample in self.metadata:
            assert not hasattr(sample.qualimap, 'bases')
            assert not hasattr(sample.qualimap, 'coverage')
            assert not hasattr(sample.qualimap, 'length')
            assert not hasattr(sample.qualimap, 'stddev')

    def test_clear_removes_all_qualimap_attributes(self):
        """Remove populated temporary Qualimap attributes from metadata."""
        sample = CustomBox({
            'name': 'populated',
            'qualimap': {
                'bases': 10,
                'coverage': 20,
                'length': 30,
                'stddev': 1.5,
            }
        })
        assembly_eval = AssemblyEvaluation(
            log_file=self.log_file,
            logger=self.logger,
            metadata=[sample],
            sequence_path=self.sequence_path,
            threads=self.threads
        )

        assembly_eval.clear()

        assert not hasattr(sample.qualimap, 'bases')
        assert not hasattr(sample.qualimap, 'coverage')
        assert not hasattr(sample.qualimap, 'length')
        assert not hasattr(sample.qualimap, 'stddev')

    def test_process_queue(self):
        """
        Test the process_queue method of the AssemblyEvaluation class.
        """
        assembly_eval = AssemblyEvaluation(
            log_file=self.log_file,
            logger=self.logger,
            metadata=self.metadata,
            sequence_path=self.sequence_path,
            threads=self.threads
        )

        mock_task = MagicMock()
        assembly_eval.index_queue.put(mock_task)
        assembly_eval.index_queue.put(None)  # Sentinel value

        assembly_eval.process_queue()

        assert assembly_eval.index_queue.empty()


class TestParser:
    """
    Unit tests for the Parser class in the Teacup COWBAT assembly evaluation
    """

    @patch('cowbat.assembly_evaluation.glob')
    @patch('cowbat.assembly_evaluation.AssemblyEvaluation')
    @patch('cowbat.assembly_evaluation.ArgumentParser')
    def test_parser(self, mock_arg_parser, mock_assembly_eval, mock_glob):
        """
        Test the Parser class.
        """
        mock_args = MagicMock()
        mock_args.path = 'tests/testdata'
        mock_args.assemblies = None
        mock_args.fastq = None
        mock_args.threads = 4
        mock_arg_parser.return_value.parse_args.return_value = mock_args

        mock_glob.side_effect = [
            ['tests/testdata/sample1.fa'],
            ['tests/testdata/sample1.fastq.gz']
        ]

        parser = Parser()

        assert parser.sequence_path == 'tests/testdata/'
        assert parser.assembly_path == 'tests/testdata/'
        assert parser.fastq_path == 'tests/testdata/'
        assert parser.threads == 4
        assert len(parser.metadata) == 1
        assert parser.metadata[0].name == 'sample1'
        assert parser.metadata[0].general.best_assemblies_path == \
            'tests/testdata/'
        assert parser.metadata[0].general.trimmed_fastq_files == BoxList(
            ['tests/testdata/sample1.fastq.gz']
        )
        assert parser.metadata[0].general.output_directory == \
            'tests/testdata/sample1'
        assert mock_assembly_eval.called

    @patch('cowbat.assembly_evaluation.glob')
    @patch('cowbat.assembly_evaluation.AssemblyEvaluation')
    @patch('cowbat.assembly_evaluation.ArgumentParser')
    def test_parser_with_assemblies_and_fastq(
        self,
        mock_arg_parser,
        mock_assembly_eval,
        mock_glob
    ):
        """
        Test the Parser class with specified assemblies and fastq paths.
        """
        mock_args = MagicMock()
        mock_args.path = 'tests/testdata'
        mock_args.assemblies = 'tests/testdata/assemblies'
        mock_args.fastq = 'tests/testdata/fastq'
        mock_args.threads = 4
        mock_arg_parser.return_value.parse_args.return_value = mock_args

        mock_glob.side_effect = [
            ['tests/testdata/assemblies/sample1.fa'],
            ['tests/testdata/fastq/sample1.fastq.gz']
        ]

        parser = Parser()

        assert parser.sequence_path == 'tests/testdata/'
        assert parser.assembly_path == 'tests/testdata/assemblies/'
        assert parser.fastq_path == 'tests/testdata/fastq/'
        assert parser.threads == 4
        assert len(parser.metadata) == 1
        assert parser.metadata[0].name == 'sample1'
        assert parser.metadata[0].general.best_assemblies_path == \
            'tests/testdata/assemblies/'
        assert parser.metadata[0].general.trimmed_fastq_files == [
            'tests/testdata/fastq/sample1.fastq.gz'
        ]
        assert parser.metadata[0].general.output_directory == \
            'tests/testdata/sample1'
        assert mock_assembly_eval.called
