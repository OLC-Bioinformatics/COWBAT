"""
Unit tests for FASTQ moving functions in the Teacup COWBAT pipeline
"""

# Standard imports
import logging
import os
from unittest.mock import patch

# Third-party imports
from olctools.accessoryFunctions.metadata import CustomBox

# Local imports
from cowbat.fastq_mover import FastqMover


class TestFastqMover:
    """
    Unit tests for Teacup COWBAT FASTQ moving functions
    """

    @classmethod
    def setup_class(cls):
        """
        Setup method to initialize any state before tests run.
        """
        cls.logger = logging.getLogger()
        cls.logger.setLevel(logging.DEBUG)
        cls.path = 'tests/testdata/fastq'
        cls.metadata = [
            CustomBox({
                'name': 'sample1',
                'general': {
                    'fastq_files': []
                }
            })
        ]

    @patch('cowbat.fastq_mover.FastqMover.filter_fastq_files')
    @patch('cowbat.fastq_mover.FastqMover.symlink_fastq_files')
    @patch('cowbat.fastq_mover.FastqMover.find_fastq_files')
    @patch('cowbat.fastq_mover.make_path')
    def test_move_fastq_with_files(
        self, mock_make_path, mock_find_fastq, mock_symlink, mock_filter
    ):
        """
        Test move_fastq method when fastq files are found.
        """
        # Setup mock returns
        fastq_files = ['test1.fastq.gz', 'test2.fastq.gz']
        filtered_files = ['test1.fastq.gz']
        mock_find_fastq.return_value = fastq_files
        mock_filter.return_value = filtered_files

        # Create FastqMover instance
        FastqMover(
            logger=self.logger,
            metadata=self.metadata,
            path=self.path
        )

        # Verify the calls
        mock_find_fastq.assert_called_once_with(
            path=self.path,
            sample_name='sample1'
        )
        mock_make_path.assert_called_once_with(
            os.path.join(self.path, 'sample1')
        )
        mock_symlink.assert_called_once_with(
            fastq_files=fastq_files,
            logger=self.logger,
            output_dir=os.path.join(self.path, 'sample1')
        )
        mock_filter.assert_called_once_with(
            output_dir=os.path.join(self.path, 'sample1'),
            sample_name='sample1'
        )
        assert self.metadata[0].general.fastq_files == filtered_files

    @patch('cowbat.fastq_mover.FastqMover.filter_fastq_files')
    @patch('cowbat.fastq_mover.FastqMover.find_fastq_files')
    def test_move_fastq_without_files(self, mock_find_fastq, mock_filter):
        """
        Test move_fastq method when no fastq files are found.
        """
        # Setup mock returns
        mock_find_fastq.return_value = []
        mock_filter.return_value = []

        # Create FastqMover instance
        FastqMover(
            logger=self.logger,
            metadata=self.metadata,
            path=self.path
        )

        # Verify the calls
        mock_find_fastq.assert_called_once_with(
            path=self.path,
            sample_name='sample1'
        )
        mock_filter.assert_called_once_with(
            output_dir=os.path.join(self.path, 'sample1'),
            sample_name='sample1')
        assert self.metadata[0].general.fastq_files == []

    @patch('cowbat.fastq_mover.glob')
    def test_find_fastq_files(self, mock_glob, capsys):
        """
        Test find_fastq_files method with various file patterns.
        """
        # Setup test cases
        test_files = [
            'sample1.fastq',
            'sample1.fastq.gz',
            'sample1_R1.fastq.gz',
            'sample1_R2.fq.gz',
            'sample1.fq',
            'other_sample.fastq.gz'
        ]
        mock_glob.return_value = test_files

        # Test finding fastq files
        found_files = FastqMover.find_fastq_files(
            path=self.path,
            sample_name='sample1'
        )
        expected_files = [
            'sample1.fastq',
            'sample1.fastq.gz',
            'sample1_R1.fastq.gz',
            'sample1_R2.fq.gz',
            'sample1.fq'
        ]
        assert sorted(found_files) == sorted(expected_files)
        assert capsys.readouterr().out == ''

    @patch('os.symlink')
    def test_symlink_fastq_files(self, mock_symlink):
        """
        Test symlink_fastq_files method with various scenarios.
        """
        # Setup test files
        fastq_files = [
            '/path/to/test1.fastq.gz',
            '/path/to/test2.fastq.gz'
        ]
        output_dir = '/output/dir'

        # Test successful symlink creation
        FastqMover.symlink_fastq_files(
            fastq_files=fastq_files,
            logger=self.logger,
            output_dir=output_dir
        )
        assert mock_symlink.call_count == 2

        # Test FileExistsError handling
        mock_symlink.reset_mock()
        mock_symlink.side_effect = FileExistsError()
        FastqMover.symlink_fastq_files(
            fastq_files=fastq_files,
            logger=self.logger,
            output_dir=output_dir
        )
        assert mock_symlink.call_count == 2

        # Test OSError handling
        mock_symlink.reset_mock()
        mock_symlink.side_effect = OSError()
        FastqMover.symlink_fastq_files(
            fastq_files=fastq_files,
            logger=self.logger,
            output_dir=output_dir
        )
        assert mock_symlink.call_count == 2

    @patch('cowbat.fastq_mover.glob')
    def test_filter_fastq_files(self, mock_glob):
        """
        Test filter_fastq_files method with various file patterns.
        """
        # Setup test files
        test_files = [
            'sample1.fastq.gz',
            'sample1_trimmed.fastq.gz',
            'sample1_normalised.fastq.gz',
            'sample1_corrected.fastq.gz',
            'sample1_paired.fastq.gz',
            'sample1_unpaired.fastq.gz',
            'sample1_R1.fastq.gz'
        ]
        mock_glob.return_value = test_files

        # Test filtering
        filtered_files = FastqMover.filter_fastq_files(
            output_dir='/output/dir',
            sample_name='sample1'
        )
        expected_files = [
            'sample1.fastq.gz',
            'sample1_R1.fastq.gz'
        ]
        assert sorted(filtered_files) == sorted(expected_files)
