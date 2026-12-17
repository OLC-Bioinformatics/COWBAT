"""
Unit tests for assembly functions in the Teacup COWBAT pipeline
"""

# Standard imports
import logging
from queue import Empty
from unittest.mock import patch, MagicMock
from io import StringIO

# Third-party imports
from olctools.accessoryFunctions.metadata import CustomBox

# Local imports
from cowbat.assemble import (
    Skesa,
    bakta,
    AssemblyEvaluation,
    assemble,
)


class TestAssemble:
    """
    Unit tests for Teacup COWBAT assembly functions
    """

    @classmethod
    def setup_class(cls):
        """
        Setup method to initialize any state before tests run.
        """
        cls.logger = logging.getLogger()
        cls.logger.setLevel(logging.DEBUG)
        handler = logging.StreamHandler()
        handler.setLevel(logging.DEBUG)
        formatter = logging.Formatter(
            '%(asctime)s - %(name)s - %(levelname)s - %(message)s'
        )
        handler.setFormatter(formatter)
        cls.logger.addHandler(handler)

        cls.log_file = 'tests/testdata/log.txt'
        cls.reference_file_path = 'tests/testdata/reference'
        cls.sequence_path = 'tests/testdata/sequence'
        cls.report_path = 'tests/testdata/report'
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
                'rmlst': CustomBox({
                    'output_dir': 'tests/testdata/output/rmlst',
                })
            })
        ]

    @patch('cowbat.skesa.run_subprocess', return_value=('output', 'error'))
    @patch('cowbat.skesa.write_to_log_file')
    @patch('os.path.getsize', return_value=100)
    @patch('shutil.copyfile')
    @patch('os.path.isfile', side_effect=[False, False, True, True, True])
    def test_skesa_assemble(
        self, _, __, ___, mock_write_log, mock_run_subprocess
    ):
        """
        Test the Skesa class and its methods.
        """
        skesa = Skesa(
            log_file=self.log_file,
            logger=self.logger,
            metadata=self.metadata,
            report_path=self.report_path,
            sequence_path=self.sequence_path,
            threads=self.threads
        )

        skesa.main()

        mock_run_subprocess.assert_called()
        mock_write_log.assert_called()

    def test_skesa_marks_sample_without_fastq_as_unassembled(self, tmp_path):
        """Skip samples that do not provide corrected FASTQ files."""
        sample = CustomBox({
            'name': 'missing_reads',
            'general': CustomBox(output_directory=str(tmp_path)),
            'commands': CustomBox(),
        })
        skesa = Skesa(
            log_file=str(tmp_path / 'pipeline.log'),
            logger=self.logger,
            metadata=[sample],
            report_path=str(tmp_path / 'reports'),
            sequence_path=str(tmp_path / 'sequences'),
            threads=2,
        )

        assert skesa._initialize_sample_assembly(sample=sample) is False
        assert sample.general.assembly_output == 'NA'
        assert sample.general.best_assembly_file == 'NA'

    @patch('cowbat.bakta.run_subprocess')
    @patch('cowbat.bakta.write_to_log_file')
    def test_bakta(self, mock_write_log, mock_run_subprocess, tmp_path):
        """
        Test the bakta function.
        """
        sample = CustomBox({
            'name': 'sample1',
            'general': {
                'output_directory': str(tmp_path / 'sample1'),
                'best_assembly_file': str(tmp_path / 'sample1.fasta'),
                'log_out': str(tmp_path / 'sample1.log'),
                'log_err': str(tmp_path / 'sample1.err'),
            },
            'commands': {},
        })
        (tmp_path / 'sample1.fasta').touch()

        def run_bakta(*, command):
            output_dir = tmp_path / 'sample1' / 'bakta'
            output_dir.mkdir(parents=True, exist_ok=True)
            (output_dir / 'annotation.gff3').write_text('')
            return 'output', 'error'

        mock_run_subprocess.side_effect = run_bakta
        with patch('cowbat.bakta._validate_bakta_database'):
            updated_metadata = bakta(
                log_file=self.log_file,
                logger=self.logger,
                metadata=[sample],
                reference_file_path=str(tmp_path / 'references'),
                sequence_path=str(tmp_path),
            )

        mock_run_subprocess.assert_called()
        mock_write_log.assert_called()
        assert updated_metadata == [sample]

    @patch('cowbat.assemble.write_metadata_to_file')
    @patch('cowbat.assemble.bakta')
    @patch('cowbat.assemble.AssemblyEvaluation')
    @patch('cowbat.assemble.Skesa')
    def test_assemble_orchestrates_stages(
        self, mock_skesa, mock_evaluation, mock_bakta, mock_write_metadata
    ):
        """Forward metadata through assembly, evaluation, and Bakta stages."""
        skesa_metadata = [CustomBox({'name': 'after-skesa'})]
        evaluation_metadata = [CustomBox({'name': 'after-evaluation'})]
        bakta_metadata = [CustomBox({'name': 'after-bakta'})]
        mock_skesa.return_value.main.return_value = skesa_metadata
        mock_evaluation.return_value.main.return_value = evaluation_metadata
        mock_bakta.return_value = bakta_metadata

        result = assemble(
            error_logger=self.logger,
            log_file=self.log_file,
            logger=self.logger,
            metadata=self.metadata,
            reference_file_path=self.reference_file_path,
            report_path=self.report_path,
            sequence_path=self.sequence_path,
            threads=self.threads,
        )

        assert result == bakta_metadata
        mock_skesa.assert_called_once_with(
            log_file=self.log_file,
            logger=self.logger,
            metadata=self.metadata,
            report_path=self.report_path,
            sequence_path=self.sequence_path,
            threads=self.threads,
        )
        mock_evaluation.assert_called_once_with(
            log_file=self.log_file,
            logger=self.logger,
            metadata=skesa_metadata,
            sequence_path=self.sequence_path,
            threads=self.threads,
        )
        mock_bakta.assert_called_once_with(
            log_file=self.log_file,
            logger=self.logger,
            metadata=evaluation_metadata,
            reference_file_path=self.reference_file_path,
            sequence_path=self.sequence_path,
        )
        assert [call.kwargs['metadata'] for call in
                mock_write_metadata.call_args_list] == [
                    skesa_metadata,
                    evaluation_metadata,
                    bakta_metadata,
                ]

    @patch('queue.Queue', return_value=MagicMock())
    def test_assembly_evaluation(self, mock_queue):
        """
        Test the AssemblyEvaluation class and its methods.
        """
        mock_queue_instance = mock_queue.return_value
        mock_queue_instance.get.side_effect = [MagicMock(), Empty]
        mock_queue_instance.task_done = MagicMock()
        mock_queue_instance.put = MagicMock()
        mock_queue_instance.join = MagicMock()

        log_stream = StringIO()
        stream_handler = logging.StreamHandler(log_stream)
        stream_handler.setLevel(logging.DEBUG)
        self.logger.addHandler(stream_handler)

        with patch(
            'cowbat.assembly_evaluation.Queue',
            return_value=mock_queue_instance
        ):
            assembly_eval = AssemblyEvaluation(
                log_file=self.log_file,
                logger=self.logger,
                metadata=self.metadata,
                sequence_path=self.sequence_path,
                threads=self.threads
            )

            updated_metadata = assembly_eval.main()

            # Verify that the bowtie_build function was called by checking the
            # log messages
            log_stream.seek(0)
            log_messages = log_stream.getvalue().splitlines()

            assert any(
                "Running bowtie2-build" in message for message in log_messages
            )
            assert any(
                "Completed bowtie_build" in message for message in log_messages
            )
            assert any(
                "Completed bowtie_run" in message for message in log_messages
            )
            assert any(
                "Completed indexing" in message for message in log_messages
            )
            assert any(
                "Running quast and qualimap for assembly evaluation"
                in message for message in log_messages
            )
            assert any(
                "Running Quast on assemblies"
                in message for message in log_messages
            )
            assert any(
                "Parsing Quast reports" in message for message in log_messages
            )
            assert any(
                "Running qualimap on samples"
                in message for message in log_messages
            )
            assert any(
                "Parsing Qualimap reports"
                in message for message in log_messages
            )
            assert any(
                "Cleaning Quast temporary files"
                in message for message in log_messages
            )
            assert any(
                "Calculating insert size"
                in message for message in log_messages
            )
            assert any(
                "Calculating weighted insert size"
                in message for message in log_messages
            )
            assert any(
                "Improving quality of assembly with pilon"
                in message for message in log_messages
            )
            assert any(
                "Filtering contigs" in message for message in log_messages)
            assert any(
                "Starting to process the queue."
                in message for message in log_messages
            )
            assert any(
                "Finished processing the queue."
                in message for message in log_messages
            )

            mock_queue_instance.task_done.assert_called()
            mock_queue_instance.join.assert_called()
            assert updated_metadata == self.metadata
