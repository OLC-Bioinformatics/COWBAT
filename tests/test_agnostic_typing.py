"""
Unit tests for agnostic typing functions in the Teacup COWBAT pipeline
"""

# Standard imports
import logging
from unittest.mock import patch, MagicMock

# Third-party imports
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
    def test_agnostic_typing(
        self,
        mock_rmlst,
        mock_write_metadata
    ):
        """
        Test the agnostic_typing function.
        """
        mock_rmlst.return_value = self.metadata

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
        mock_write_metadata.assert_called_once_with(
            error_logger=self.logger,
            logger=self.logger,
            metadata=self.metadata
        )
        assert updated_metadata == self.metadata
