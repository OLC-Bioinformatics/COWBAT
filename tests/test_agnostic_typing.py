"""
Unit tests for agnostic typing functions in the Teacup COWBAT pipeline
"""

# Standard imports
import logging
from unittest.mock import patch

# Third-party imports
import pytest
from olctools.accessoryFunctions.metadata import CustomBox

# Local imports
from cowbat.agnostic_typing import agnostic_typing


class TestAgnosticTyping:
    """
    Unit tests for Teacup COWBAT agnostic typing functions
    """

    @classmethod
    def setup_class(cls):
        """
        Setup method to initialize any state before tests run.
        """
        cls.logger = logging.getLogger()
        cls.logger.setLevel(logging.DEBUG)  # Set logging level to DEBUG
        handler = logging.StreamHandler()
        handler.setLevel(logging.DEBUG)
        formatter = logging.Formatter(
            '%(asctime)s - %(name)s - %(levelname)s - %(message)s'
        )
        handler.setFormatter(formatter)
        cls.logger.addHandler(handler)

        cls.log_file = 'tests/testdata/log.txt'
        cls.reference_file_path = 'tests/testdata/reference'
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
                'rmlst': CustomBox(
                    {
                        'output_dir': 'tests/testdata/output/rmlst',
                    }
                )
            })
        ]

    @patch('cowbat.agnostic_typing.write_metadata_to_file')
    @patch('cowbat.agnostic_typing.rmlst')
    @patch('cowbat.agnostic_typing.resfinder')
    @patch('cowbat.agnostic_typing.mobrecon')
    @patch('cowbat.agnostic_typing.phastest')
    @patch('cowbat.agnostic_typing.virulence')
    def test_agnostic_typing(
        self, mock_virulence, mock_phastest, mock_mobrecon,
        mock_resfinder, mock_rmlst, mock_write_metadata
    ):
        """
        Test the agnostic_typing function.
        """
        mock_rmlst.return_value = self.metadata
        mock_resfinder.return_value = self.metadata
        mock_mobrecon.return_value = self.metadata
        mock_phastest.return_value = self.metadata
        mock_virulence.return_value = self.metadata

        updated_metadata = agnostic_typing(
            error_logger=self.logger,
            log_file=self.log_file,
            logger=self.logger,
            metadata=self.metadata,
            reference_file_path=self.reference_file_path,
            report_path=self.report_path,
            threads=self.threads
        )

        mock_rmlst.assert_called_once_with(
            log_file=self.log_file,
            logger=self.logger,
            metadata=self.metadata,
            reference_file_path=self.reference_file_path,
            report_path=self.report_path,
            threads=self.threads
        )
        mock_write_metadata.assert_any_call(
            error_logger=self.logger,
            logger=self.logger,
            metadata=self.metadata
        )
        assert updated_metadata == self.metadata

    def test_agnostic_typing_runs_all_stages_in_order(self):
        """Pass each stage's metadata to the next stage and persist it."""
        stage_metadata = [
            [CustomBox({'name': 'rmlst'})],
            [CustomBox({'name': 'resfinder'})],
            [CustomBox({'name': 'mobrecon'})],
            [CustomBox({'name': 'phastest'})],
            [CustomBox({'name': 'virulence'})],
        ]
        with patch.dict('os.environ', {
            'COWBAT_PHASTEST_APP_PATH': '/opt/phastest/app',
            'COWBAT_PHASTEST_COMPOSE_PATH': '/opt/phastest/compose.yml',
        }), patch('cowbat.agnostic_typing.rmlst') as mock_rmlst, \
                patch('cowbat.agnostic_typing.resfinder') as mock_resfinder, \
                patch('cowbat.agnostic_typing.mobrecon') as mock_mobrecon, \
                patch('cowbat.agnostic_typing.phastest') as mock_phastest, \
                patch('cowbat.agnostic_typing.virulence') as mock_virulence, \
                patch(
                    'cowbat.agnostic_typing.write_metadata_to_file'
                ) as mock_write:
            mock_rmlst.return_value = stage_metadata[0]
            mock_resfinder.return_value = stage_metadata[1]
            mock_mobrecon.return_value = stage_metadata[2]
            mock_phastest.return_value = stage_metadata[3]
            mock_virulence.return_value = stage_metadata[4]

            result = agnostic_typing(
                error_logger=self.logger,
                log_file=self.log_file,
                logger=self.logger,
                metadata=self.metadata,
                reference_file_path=self.reference_file_path,
                report_path=self.report_path,
                threads=self.threads,
            )

        assert result is stage_metadata[-1]
        assert mock_resfinder.call_args.kwargs['metadata'] is stage_metadata[0]
        assert mock_mobrecon.call_args.kwargs['metadata'] is stage_metadata[1]
        assert mock_phastest.call_args.kwargs['metadata'] is stage_metadata[2]
        assert mock_virulence.call_args.kwargs['metadata'] is stage_metadata[3]
        assert mock_mobrecon.call_args.kwargs['database_path'].endswith(
            'mob_suite'
        )
        assert mock_phastest.call_args.kwargs['phastest_app_path'] == (
            '/opt/phastest/app'
        )
        assert mock_phastest.call_args.kwargs['compose_path'] == (
            '/opt/phastest/compose.yml'
        )
        assert mock_write.call_count == 5
        assert [
            call.kwargs['metadata'] for call in mock_write.call_args_list
        ] == stage_metadata

    def test_agnostic_typing_stops_after_rmlst_failure(self):
        """Do not start later analyses when rMLST raises an exception."""
        with patch(
            'cowbat.agnostic_typing.rmlst',
            side_effect=RuntimeError('rMLST failed'),
        ) as mock_rmlst, patch(
            'cowbat.agnostic_typing.resfinder'
        ) as mock_resfinder:
            with pytest.raises(RuntimeError, match='rMLST failed'):
                agnostic_typing(
                    error_logger=self.logger,
                    log_file=self.log_file,
                    logger=self.logger,
                    metadata=self.metadata,
                    reference_file_path=self.reference_file_path,
                    report_path=self.report_path,
                    threads=self.threads,
                )

        mock_rmlst.assert_called_once()
        mock_resfinder.assert_not_called()
