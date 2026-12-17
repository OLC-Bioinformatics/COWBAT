# tests/test_filter_contigs.py

"""
Unit tests for contig filtering functions in the Teacup COWBAT pipeline
"""

# Standard imports
import logging
import os
from unittest.mock import patch, mock_open, MagicMock

# Third-party imports
from olctools.accessoryFunctions.metadata import CustomBox

# Import functions directly from cowbat.filter
from cowbat.filter import (
    _copy_filtered_file,
    _filter_contigs,
    _initialize_sample_filter,
    _is_valid_filter_sample,
    _run_filter,
    filter_contigs,
)


class TestFilterContigs:
    """
    Unit tests for Teacup COWBAT contig filtering functions
    """

    @classmethod
    def setup_class(cls):
        """
        Setup method to initialize any state before tests run.
        """
        cls.sequence_path = 'tests/testdata/sequence'
        cls.logger = logging.getLogger()
        cls.logger.setLevel(logging.DEBUG)
        cls.metadata = CustomBox({
            'name': 'sample1',
            'general': {
                'best_assembly_file': 'tests/testdata/sample1_assembly.fa',
                'assembly_file': 'tests/testdata/sample1_assembly.fa',
                'filtered_file': 'tests/testdata/sample1_filtered.fa'
            },
            'qualimap': {
                'coverage': {'contig1': '30.0'},
                'std_dev': {'contig1': '5.0'}
            }
        })

    def test_is_valid_filter_sample(self):
        """
        Test the _is_valid_filter_sample function.
        """
        assert _is_valid_filter_sample(
            logger=self.logger,
            sample=self.metadata
        ) is True

        invalid_sample = CustomBox({
            'name': 'sample2',
            'general': {'best_assembly_file': 'NA'}
        })
        assert _is_valid_filter_sample(
            logger=self.logger,
            sample=invalid_sample
        ) is False

        missing_assembly = CustomBox({
            'name': 'sample3',
            'general': {'best_assembly_file': 'assembly.fasta'},
        })
        assert _is_valid_filter_sample(
            logger=self.logger,
            sample=missing_assembly
        ) is False

    def test_initialize_sample_filter(self):
        """
        Test the _initialize_sample_filter function.
        """
        updated_sample = _initialize_sample_filter(
            logger=self.logger,
            sample=self.metadata
        )
        assert updated_sample.general.contigs_file == (
            self.metadata.general.assembly_file
        )

    @patch('os.path.isfile')
    @patch('cowbat.filter._copy_filtered_file')
    @patch('cowbat.filter._filter_contigs')
    def test_run_filter(
        self, mock_filter_contigs, mock_copy_filtered_file, mock_isfile
    ):
        """
        Test the _run_filter function.
        """
        mock_isfile.return_value = True
        mock_copy_filtered_file.return_value = self.metadata

        updated_sample = _run_filter(
            logger=self.logger,
            sample=self.metadata,
            sequence_path=self.sequence_path
        )
        mock_isfile.assert_called_once_with(self.metadata.general.contigs_file)
        mock_filter_contigs.assert_called_once_with(
            logger=self.logger,
            sample=self.metadata
        )
        mock_copy_filtered_file.assert_called_once_with(
            logger=self.logger,
            sample=self.metadata,
            sequence_path=self.sequence_path
        )
        assert updated_sample == self.metadata

    @patch('cowbat.filter.os.path.isfile', return_value=False)
    def test_run_filter_marks_missing_contigs_as_unassembled(
        self, mock_isfile
    ):
        """Set the best assembly to NA when the source contigs are absent."""
        self.metadata.general.contigs_file = 'missing.fasta'

        updated_sample = _run_filter(
            logger=self.logger,
            sample=self.metadata,
            sequence_path=self.sequence_path
        )

        assert updated_sample.general.best_assembly_file == 'NA'
        mock_isfile.assert_called_once_with('missing.fasta')

    def test_filter_contigs_writes_passing_records(self, tmp_path):
        """Keep long contigs and rewrite their IDs for the sample."""
        contigs = tmp_path / 'contigs.fasta'
        filtered = tmp_path / 'filtered.fasta'
        contigs.write_text('>Contig1_pilon\n' + 'A' * 601 + '\n')
        sample = CustomBox({
            'name': 'sample1',
            'general': {
                'best_assembly_file': 'assembly.fasta',
                'assembly_file': str(contigs),
                'contigs_file': str(contigs),
                'filtered_file': str(filtered),
            },
            'qualimap': {
                'coverage': {'Contig1': '30'},
                'std_dev': {'Contig1': '5'},
            },
        })

        _filter_contigs(logger=self.logger, sample=sample)

        assert filtered.read_text().startswith('>sample11_pilon')

    @patch('cowbat.filter._run_filter')
    def test_filter_contigs_skips_invalid_samples(self, mock_run_filter):
        """Only submit valid samples to the filtering worker."""
        invalid = CustomBox({
            'name': 'invalid',
            'general': {'best_assembly_file': 'NA'},
        })

        result = filter_contigs(
            logger=self.logger,
            metadata=[invalid],
            sequence_path=self.sequence_path,
            threads=1,
        )

        assert result == []
        mock_run_filter.assert_not_called()

    @patch('cowbat.filter._run_filter')
    def test_filter_contigs_submits_valid_samples(self, mock_run_filter):
        """Submit valid samples and return worker results."""
        sample = CustomBox({
            'name': 'valid',
            'general': {
                'best_assembly_file': 'assembly.fasta',
                'assembly_file': 'assembly.fasta',
            },
        })
        mock_run_filter.return_value = sample

        result = filter_contigs(
            logger=self.logger,
            metadata=[sample],
            sequence_path=self.sequence_path,
            threads=1,
        )

        assert result == [sample]
        mock_run_filter.assert_called_once()

    @patch(
        'builtins.open', new_callable=mock_open, read_data='>contig1\nATGC\n'
    )
    @patch('Bio.SeqIO.parse')
    def test_filter_contigs(self, mock_seqio_parse, mock_open_instance):
        """
        Test the _filter_contigs function.
        """
        mock_seqio_parse.return_value = [
            MagicMock(id='contig1_pilon', seq='ATGC')
        ]

        _filter_contigs(
            logger=self.logger,
            sample=self.metadata
        )
        mock_open_instance.assert_called_once_with(
            self.metadata.general.contigs_file, 'r', encoding='utf-8'
        )
        mock_seqio_parse.assert_called_once_with(mock_open_instance(), 'fasta')

    @patch('os.path.isfile')
    @patch('shutil.copyfile')
    def test_copy_filtered_file(self, mock_copyfile, mock_isfile):
        """
        Test the _copy_filtered_file function.
        """
        mock_isfile.side_effect = [True, False]

        updated_sample = _copy_filtered_file(
            logger=self.logger,
            sample=self.metadata,
            sequence_path=self.sequence_path
        )
        mock_isfile.assert_any_call(self.metadata.general.filtered_file)
        mock_isfile.assert_any_call(self.metadata.general.best_assembly_file)
        mock_copyfile.assert_called_once_with(
            self.metadata.general.filtered_file,
            self.metadata.general.best_assembly_file
        )
        assert updated_sample.general.best_assembly_file == os.path.join(
            self.sequence_path, 'BestAssemblies', f'{self.metadata.name}.fasta'
        )

    @patch('os.path.isfile', return_value=False)
    def test_copy_filtered_file_marks_missing_filtered_output(self, mock_isfile):
        """Mark the assembly unavailable when filtering produced no file."""
        updated_sample = _copy_filtered_file(
            logger=self.logger,
            sample=self.metadata,
            sequence_path=self.sequence_path,
        )

        assert updated_sample.general.best_assembly_file == 'NA'
        mock_isfile.assert_called_once_with(
            self.metadata.general.filtered_file
        )
