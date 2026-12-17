"""
Unit tests for metadata reading functions in the Teacup COWBAT pipeline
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
from cowbat.metadata_reader import read_metadata


class TestMetadataReader:
    """
    Unit tests for Teacup COWBAT metadata reading functions
    """

    @classmethod
    def setup_class(cls):
        """
        Setup method to initialize any state before tests run.
        """
        cls.logger = logging.getLogger()
        cls.logger.setLevel(logging.DEBUG)
        cls.sample = CustomBox({
            'name': 'sample1',
            'json_file': 'tests/testdata/sample1.json'
        })

    @patch('os.path.isfile')
    @patch('os.stat')
    @patch('builtins.open', new_callable=mock_open)
    def test_read_metadata_success(
        self,
        mock_open_fix,
        mock_stat,
        mock_isfile
    ):
        """
        Test read_metadata with valid JSON file.
        """
        # Mock file existence and size checks
        mock_isfile.return_value = True
        mock_stat.return_value.st_size = 100

        # Mock JSON content
        json_data = '''{
            "name": "sample1",
            "general": {
                "fastq_files": ["file1.fastq", "file2.fastq"],
                "output_directory": "output/dir"
            },
            "commands": {
                "assembly": "assembly command",
                "mapping": "mapping command"
            },
            "simple_value": "test"
        }'''
        mock_open_fix.return_value.__enter__.return_value.read.return_value = \
            json_data

        # Call the function
        result = read_metadata(sample=self.sample)

        # Verify results
        assert isinstance(result, CustomBox)
        assert result.name == "sample1"
        assert isinstance(result.general, CustomBox)
        assert result.general.fastq_files == ["file1.fastq", "file2.fastq"]
        assert result.general.output_directory == "output/dir"
        assert isinstance(result.commands, CustomBox)
        assert result.commands.assembly == "assembly command"
        assert result.commands.mapping == "mapping command"
        assert result.simple_value == "test"

    @patch('os.path.isfile', return_value=True)
    @patch('os.stat')
    def test_read_metadata_normalizes_legacy_log_keys(
        self, mock_stat, mock_isfile
    ):
        """Make persisted legacy log names available to current stages."""
        mock_stat.return_value.st_size = 100
        with patch(
            'builtins.open',
            mock_open(read_data=(
                '{"name":"sample1","general":'
                '{"logout":"stdout.log","logerr":"stderr.log"}}'
            )),
        ):
            result = read_metadata(sample=self.sample)

        mock_isfile.assert_called_once_with(self.sample.json_file)
        assert result.general.log_out == 'stdout.log'
        assert result.general.log_err == 'stderr.log'

    @patch('os.path.isfile')
    @patch('os.stat')
    def test_read_metadata_empty_file(self, mock_stat, mock_isfile):
        """
        Test read_metadata with empty JSON file.
        """
        # Mock file existence but with zero size
        mock_isfile.return_value = True
        mock_stat.return_value.st_size = 0

        # Call the function
        result = read_metadata(sample=self.sample)

        # Verify results
        assert result is None

    @patch('os.path.isfile')
    def test_read_metadata_missing_file(self, mock_isfile):
        """
        Test read_metadata with missing JSON file.
        """
        # Mock file not existing
        mock_isfile.return_value = False

        # Call the function
        result = read_metadata(sample=self.sample)

        # Verify results
        assert result is None

    @patch('os.path.isfile')
    @patch('os.stat')
    @patch('builtins.open', new_callable=mock_open)
    def test_read_metadata_invalid_json(
        self, mock_open_fix, mock_stat, mock_isfile
    ):
        """
        Test read_metadata with invalid JSON content.
        """
        # Mock file existence and size checks
        mock_isfile.return_value = True
        mock_stat.return_value.st_size = 100

        # Mock invalid JSON content
        mock_open_fix.return_value.__enter__.return_value.read.return_value = (
            'invalid json content'
        )

        # Call the function
        result = read_metadata(sample=self.sample)

        # Verify results
        assert result == self.sample
