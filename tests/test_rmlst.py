"""
Unit tests for rMLST analysis functions in the Teacup COWBAT pipeline
"""

# Standard imports
import logging
import os
from unittest.mock import call, patch, MagicMock, mock_open

# Third-party imports
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from olctools.accessoryFunctions.metadata import CustomBox
import pytest

# Local imports
from cowbat.rmlst import (
    _create_and_run_kma_gene_command,
    _create_and_run_kma_index,
    _create_and_run_kma_sub_index,
    _create_kma_sub_command,
    _create_sub_databases,
    _extract_alleles,
    _extract_sequences,
    _filter_database,
    _gene_specific_rmlst_database,
    _get_allele_calls,
    _get_rmlst_genes,
    _identify_unmapped_genes,
    _parse_kma_results,
    _parse_results_and_get_profiles,
    _process_sub_databases,
    _run_kma_analyses,
    _run_kma_command,
    _run_kma_commands_in_parallel,
    _run_kma_search,
    _set_metadata_attributes,
    _update_report,
    _write_alleles_to_sub_database,
    rmlst
)


class TestRMLST:
    """
    Unit tests for Teacup COWBAT rMLST functions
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

    @patch('cowbat.rmlst._sqlite_database')
    @patch('cowbat.rmlst._get_rmlst_genes')
    @patch('cowbat.rmlst._run_kma_analyses')
    @patch('cowbat.rmlst._parse_results_and_get_profiles')
    @patch('sqlite3.connect')
    def test_rmlst(
        self,
        mock_connect,
        mock_parse_results,
        mock_run_kma,
        mock_get_genes,
        mock_sqlite_db
    ):
        """
        Test the rmlst function.
        """
        mock_sqlite_db.return_value = ('rmlst.sqlite', 'profile.txt')
        mock_get_genes.return_value = {'BACT1', 'BACT2'}
        mock_connect.return_value = MagicMock()

        updated_metadata = rmlst(
            log_file=self.log_file,
            logger=self.logger,
            metadata=self.metadata,
            reference_file_path=self.reference_file_path,
            report_path=self.report_path,
            threads=self.threads
        )

        mock_sqlite_db.assert_called_once_with(
            logger=self.logger,
            reference_file_path=self.reference_file_path
        )
        mock_get_genes.assert_called_once_with(
            profile_path='profile.txt'
        )
        mock_run_kma.assert_called_once_with(
            log_file=self.log_file,
            logger=self.logger,
            metadata=self.metadata,
            rmlst_genes={'BACT1', 'BACT2'},
            rmlst_database_path=os.path.join(
                self.reference_file_path, 'rmlst'
            ),
            threads=self.threads
        )
        mock_parse_results.assert_called_once_with(
            conn=mock_connect.return_value,
            logger=self.logger,
            metadata=self.metadata,
            report=os.path.join(self.report_path, 'rmlst.tsv')
        )
        mock_connect.return_value.close.assert_called_once()
        assert updated_metadata == self.metadata

    @patch('cowbat.rmlst._update_report')
    @patch('cowbat.rmlst._gene_specific_rmlst_database')
    @patch('cowbat.rmlst._identify_unmapped_genes')
    @patch('cowbat.rmlst._run_kma_command')
    @patch('cowbat.rmlst._set_metadata_attributes')
    def test_run_kma_analyses(
        self,
        mock_set_attrs,
        mock_run_kma_cmd,
        mock_identify_genes,
        mock_gene_specific_database,
        mock_update_report,
    ):
        """
        Test the _run_kma_analyses function.
        """
        mock_set_attrs.return_value = self.metadata[0]
        mock_identify_genes.return_value = {'BACT1'}
        mock_gene_specific_database.return_value = {
            'BACT000001_5776': 'BACT000001_5776\t63672\t12\t1674\t100.00'
            '\t100.00\t100.00\t100.00\t38.14\t63633.45\t1.0e-26\n'
        }

        _run_kma_analyses(
            log_file=self.log_file,
            logger=self.logger,
            metadata=self.metadata,
            rmlst_genes={'BACT1', 'BACT2'},
            rmlst_database_path=self.reference_file_path,
            threads=self.threads
        )

        mock_set_attrs.assert_called_once_with(
            reference_file_path=self.reference_file_path,
            sample=self.metadata[0],
            threads=self.threads
        )
        mock_run_kma_cmd.assert_called_once_with(
            log_file=self.log_file,
            logger=self.logger,
            sample=self.metadata[0]
        )
        mock_identify_genes.assert_called_once_with(
            logger=self.logger,
            rmlst_genes={'BACT1', 'BACT2'},
            sample=self.metadata[0]
        )
        mock_update_report.assert_called_once_with(
            best_alleles={
                'BACT000001_5776': (
                    'BACT000001_5776\t63672\t12\t1674\t100.00\t100.00\t100.00'
                    '\t100.00\t38.14\t63633.45\t1.0e-26\n'
                )
            },
            logger=self.logger,
            sample=self.metadata[0]
        )

    @patch('cowbat.rmlst.run_subprocess')
    @patch('cowbat.rmlst.write_to_log_files')
    def test_run_kma_command(
        self, mock_write_log, mock_run_subprocess, tmp_path
    ):
        """
        Test the _run_kma_command function.
        """
        sample = self.metadata[0]
        sample.commands.rmlst = ['kma', 'command']
        sample.rmlst.report = str(tmp_path / 'fake_report')

        def create_report(*, command):
            with open(sample.rmlst.report, 'w', encoding='utf-8'):
                pass
            return 'output', 'error'

        mock_run_subprocess.side_effect = create_report

        _run_kma_command(
            log_file=self.log_file,
            logger=self.logger,
            sample=sample
        )

        mock_run_subprocess.assert_called_once_with(
            command='kma command'
        )
        mock_write_log.assert_any_call(
            command='kma command',
            err='error',
            log_file=self.log_file,
            logger=self.logger,
            out='output',
            program='rmlst',
            sample=sample
        )

    @patch('cowbat.rmlst.run_subprocess', return_value=('output', 'error'))
    @patch('cowbat.rmlst.write_to_log_files')
    def test_run_kma_command_requires_report(
        self, mock_write_log, mock_run_subprocess, tmp_path
    ):
        """Raise an explicit error if KMA does not create its result file."""
        sample = self.metadata[0]
        sample.commands.rmlst = ['kma', 'command']
        sample.rmlst.report = str(tmp_path / 'missing_report')

        with pytest.raises(
            FileNotFoundError, match='KMA completed without creating'
        ):
            _run_kma_command(
                log_file=self.log_file,
                logger=self.logger,
                sample=sample
            )

        mock_run_subprocess.assert_called_once_with(command='kma command')
        mock_write_log.assert_called_once()

    @patch('cowbat.rmlst.run_subprocess')
    @patch('cowbat.rmlst.write_to_log_files')
    def test_create_and_run_kma_index(
        self, mock_write_log, mock_run_subprocess, tmp_path
    ):
        """Create a gene-specific KMA index using the shell helper."""
        sample = self.metadata[0]
        gene_database_name = str(tmp_path / 'BACT000007')
        gene_alleles = str(tmp_path / 'BACT000007.fasta')

        def create_index(*, command):
            for suffix in ('.name', '.length.b', '.seq.b', '.comp.b'):
                with open(
                    f'{gene_database_name}{suffix}',
                    'w',
                    encoding='utf-8'
                ):
                    pass
            return 'output', 'error'

        mock_run_subprocess.side_effect = create_index

        _create_and_run_kma_index(
            gene_database_name=gene_database_name,
            gene_alleles=gene_alleles,
            log_file=self.log_file,
            logger=self.logger,
            sample=sample
        )

        command = f'kma index -i {gene_alleles} -o {gene_database_name}'
        mock_run_subprocess.assert_called_once_with(command=command)
        mock_write_log.assert_called_once_with(
            command=command,
            err='error',
            log_file=self.log_file,
            logger=self.logger,
            out='output',
            program='rmlst',
            sample=sample
        )

    @patch('cowbat.rmlst.run_subprocess', return_value=('', 'index error'))
    @patch('cowbat.rmlst.write_to_log_files')
    def test_create_and_run_kma_index_requires_index_files(
        self, mock_write_log, mock_run_subprocess, tmp_path
    ):
        """Fail clearly when KMA does not create its gene-specific index."""
        sample = self.metadata[0]
        gene_database_name = str(tmp_path / 'BACT000007')

        with pytest.raises(
            FileNotFoundError, match='required gene-specific index files'
        ):
            _create_and_run_kma_index(
                gene_database_name=gene_database_name,
                gene_alleles=str(tmp_path / 'BACT000007.fasta'),
                log_file=self.log_file,
                logger=self.logger,
                sample=sample
            )

        mock_run_subprocess.assert_called_once_with(
            command=(
                f'kma index -i {tmp_path / "BACT000007.fasta"} '
                f'-o {gene_database_name}'
            )
        )
        mock_write_log.assert_called_once()

    @patch('cowbat.rmlst.run_subprocess')
    @patch('cowbat.rmlst.write_to_log_files')
    def test_create_and_run_kma_gene_command_requires_report(
        self, mock_write_log, mock_run_subprocess, tmp_path
    ):
        """Fail clearly when gene-specific KMA does not create a report."""
        sample = self.metadata[0]
        gene_database_name = str(tmp_path / 'BACT000007')
        gene_database_path = str(tmp_path)
        mock_run_subprocess.return_value = ('output', 'KMA error')

        with pytest.raises(
            FileNotFoundError, match='expected gene-specific rMLST report'
        ):
            _create_and_run_kma_gene_command(
                gene_database_name=gene_database_name,
                gene_database_path=gene_database_path,
                log_file=self.log_file,
                logger=self.logger,
                sample=sample,
                threads=self.threads
            )

        mock_run_subprocess.assert_called_once()
        mock_write_log.assert_called_once()

    def test_get_rmlst_genes(self):
        """
        Test the _get_rmlst_genes function.
        """
        with patch('builtins.open', mock_open(read_data='BACT1\tBACT2\n')):
            genes = _get_rmlst_genes(profile_path='profile.txt')
            assert genes == {'BACT1', 'BACT2'}

    def test_set_metadata_attributes(self):
        """
        Test the _set_metadata_attributes function.
        """
        sample = self.metadata[0]
        updated_sample = _set_metadata_attributes(
            reference_file_path=self.reference_file_path,
            sample=sample,
            threads=self.threads
        )
        assert updated_sample.rmlst.output_dir == \
            'tests/testdata/output/rmlst'
        assert updated_sample.rmlst.report == \
            'tests/testdata/output/rmlst/rmlst.res'
        assert updated_sample.rmlst.outputs == \
            'tests/testdata/output/rmlst/rmlst'
        assert updated_sample.commands.rmlst[:2] == ['kma', '-ipe']

    def test_identify_unmapped_genes(self):
        """
        Test the _identify_unmapped_genes function.
        """
        sample = self.metadata[0]
        sample.rmlst.report = 'tests/testdata/rmlst.res'
        sample.rmlst.allele_calls = {'BACT000001': ['allele1']}
        with patch(
            'builtins.open', mock_open(
                read_data='header\nBACT000001_5776\t63672\t12\t1674\t100.00\t'
                '100.00\t100.00\t100.00\t38.14\t63633.45\t1.0e-26\n'
            )
        ):
            unmapped_genes = _identify_unmapped_genes(
                logger=self.logger,
                rmlst_genes={'BACT000001', 'BACT000002'},
                sample=sample
            )
            assert unmapped_genes == {'BACT000002'}

    @patch('cowbat.rmlst._link_rmlst_gene_file')
    @patch('cowbat.rmlst._create_and_run_kma_index')
    @patch('cowbat.rmlst._create_and_run_kma_gene_command')
    @patch('cowbat.rmlst._filter_database')
    def test_gene_specific_rmlst_database(
        self,
        mock_filter_db,
        mock_create_gene_cmd,
        mock_create_index,
        mock_link_gene_file
    ):
        """
        Test the _gene_specific_rmlst_database function.
        """
        mock_link_gene_file.return_value = ('gene_db_path', 'gene_alleles')
        mock_create_gene_cmd.return_value = 'gene_specific_report'
        mock_filter_db.return_value = ('best_alleles', 'best_line')

        best_alleles = _gene_specific_rmlst_database(
            log_file=self.log_file,
            logger=self.logger,
            rmlst_database_path=self.reference_file_path,
            sample=self.metadata[0],
            threads=self.threads,
            unmapped_genes={'BACT1'}
        )

        mock_link_gene_file.assert_called_once_with(
            gene='BACT1',
            logger=self.logger,
            sample=self.metadata[0],
            rmlst_database_path=self.reference_file_path
        )
        mock_create_index.assert_called_once_with(
            gene_database_name='gene_db_path/BACT1',
            gene_alleles='gene_alleles',
            log_file=self.log_file,
            logger=self.logger,
            sample=self.metadata[0]
        )
        mock_create_gene_cmd.assert_called_once_with(
            gene_database_name='gene_db_path/BACT1',
            gene_database_path='gene_db_path',
            log_file=self.log_file,
            logger=self.logger,
            sample=self.metadata[0],
            threads=self.threads
        )
        mock_filter_db.assert_called_once_with(
            gene='BACT1',
            gene_alleles='gene_alleles',
            gene_database_path='gene_db_path',
            gene_specific_report='gene_specific_report',
            log_file=self.log_file,
            logger=self.logger,
            sample=self.metadata[0],
            threads=self.threads
        )
        assert best_alleles == {'best_alleles': 'best_line'}

    @patch(
        'builtins.open',
        new_callable=mock_open,
        read_data='header\nBACT000001_5776\t63672\t12\t1674\t100.00\t100.00\t'
        '100.00\t100.00\t38.14\t63633.45\t1.0e-26\n'
    )
    @patch('os.path.isfile')
    @patch('cowbat.rmlst._process_sub_databases')
    @patch('cowbat.rmlst._create_sub_databases')
    @patch('cowbat.rmlst._extract_sequences')
    def test_filter_database(
        self,
        mock_extract_sequences,
        mock_create_sub_databases,
        mock_process_sub_databases,
        mock_isfile,
        mock_open_instance
    ):
        """
        Test the _filter_database function.
        """
        sample = self.metadata[0]
        sample.general.log_out = 'fake_log'

        mock_isfile.return_value = True
        mock_extract_sequences.return_value = [
            MagicMock(id='BACT000001_5776')
        ]
        mock_create_sub_databases.return_value = (
            ['kma_command'], ['report_file']
        )
        mock_process_sub_databases.return_value = (
            'BACT000001_5776',
            'BACT000001_5776\t63672\t12\t1674\t100.00\t100.00\t100.00\t'
            '100.00\t38.14\t63633.45\t1.0e-26\n'
        )

        # Ensure the mock_open_instance is correctly set up
        mock_open_instance.return_value.__enter__.return_value = \
            mock_open_instance.return_value

        best_allele, best_line = _filter_database(
            gene='BACT000001',
            gene_alleles='gene_alleles',
            gene_database_path='gene_db_path',
            gene_specific_report='gene_specific_report',
            log_file=self.log_file,
            logger=self.logger,
            sample=sample,
            threads=self.threads
        )

        assert best_allele == 'BACT000001_5776'
        assert best_line == (
            'BACT000001_5776\t63672\t12\t1674\t100.00\t'
            '100.00\t100.00\t100.00\t38.14\t63633.45\t1.0e-26\n'
        )

    def test_extract_alleles(self):
        """
        Test the _extract_alleles function.
        """
        with patch(
            'builtins.open',
            mock_open(read_data='header\ntemplate\t0.0\t0.0\t0.0\t1.0e-30\n')
        ):
            alleles = _extract_alleles(
                gene_specific_report='gene_specific_report',
                p_value_threshold=1.0e-20
            )
            assert alleles == {'template'}

    def test_extract_sequences(self):
        """
        Test the _extract_sequences function.
        """
        with patch('builtins.open', mock_open(read_data='>template\nATGC\n')):
            sequences = _extract_sequences(
                gene_alleles='gene_alleles',
                alleles={'template'}
            )
            assert len(sequences) == 1
            assert sequences[0].id == 'template'

    @patch('cowbat.rmlst._write_alleles_to_sub_database')
    @patch('cowbat.rmlst._create_and_run_kma_sub_index')
    @patch('cowbat.rmlst._create_kma_sub_command')
    def test_create_sub_databases(
        self,
        mock_create_kma_sub_command,
        _,
        mock_write_alleles_to_sub_database
    ):
        """
        Test the _create_sub_databases function.
        """
        sample = self.metadata[0]
        sequences = [MagicMock(id='template1'), MagicMock(id='template2')]
        mock_create_kma_sub_command.return_value = ['kma', 'sub-command']

        kma_commands, report_files = _create_sub_databases(
            gene='BACT1',
            gene_database_path='gene_db_path',
            sequences=sequences,
            max_alleles=1,
            log_file=self.log_file,
            logger=self.logger,
            sample=sample
        )

        expected_calls = [
            call(
                sub_database='gene_db_path/BACT1_0.fasta',
                sequences=[sequences[0]],
            ),
            call(
                sub_database='gene_db_path/BACT1_1.fasta',
                sequences=[sequences[1]],
            )
        ]
        mock_write_alleles_to_sub_database.assert_has_calls(
            expected_calls,
            any_order=True
        )
        assert kma_commands == [
            ['kma', 'sub-command'], ['kma', 'sub-command']
        ]
        assert report_files == [
            'gene_db_path/BACT1_0.res',
            'gene_db_path/BACT1_1.res'
        ]

    @patch('cowbat.rmlst.run_subprocess')
    def test_run_kma_commands_in_parallel(self, mock_run_subprocess):
        """
        Test the _run_kma_commands_in_parallel function.
        """
        kma_commands = ['kma_command']
        report_files = ['report_file']
        mock_run_subprocess.return_value = ('output', 'error')

        _run_kma_commands_in_parallel(
            kma_commands=kma_commands,
            report_files=report_files,
            threads=self.threads
        )

        mock_run_subprocess.assert_called_once_with(command='kma_command')

    def test_process_sub_databases(self):
        """
        Test the _process_sub_databases function.
        """
        with patch('cowbat.rmlst.os.path.isfile', return_value=True), patch(
            'builtins.open',
            mock_open(read_data='header\ntemplate\t0.0\t0.0\t0.0\t1.0e-30\n')
        ):
            best_allele, best_line = _process_sub_databases(
                gene='BACT1',
                gene_database_path='gene_db_path',
                num_sub_databases=1,
                logger=self.logger
            )
            assert best_allele == 'template'
            assert best_line == 'template\t0.0\t0.0\t0.0\t1.0e-30\n'

    @patch('cowbat.rmlst.run_subprocess')
    def test_run_kma_search(self, mock_run_subprocess):
        """
        Test the _run_kma_search function.
        """
        mock_run_subprocess.return_value = ('output', 'error')

        _run_kma_search(
            kma_command='kma_command'
        )

        mock_run_subprocess.assert_called_once_with(command='kma_command')

    @patch('builtins.open', new_callable=mock_open, read_data='header\n')
    def test_update_report(self, mock_open_instance):
        """
        Test the _update_report function.
        """
        sample = self.metadata[0]
        sample.rmlst.report = 'tests/testdata/rmlst.res'
        best_alleles = {'BACT1': 'BACT1\tallele1'}
        _update_report(
            best_alleles=best_alleles,
            logger=self.logger,
            sample=sample
        )
        # Check that the file was opened twice
        assert mock_open_instance.call_count == 2
        # Check that the file was written to with the expected content
        handle = mock_open_instance()
        handle.writelines.assert_any_call(['header\n', 'BACT1\tallele1\n'])

    @patch('cowbat.rmlst.SeqIO.write')
    @patch('builtins.open', new_callable=mock_open)
    def test_write_alleles_to_sub_database(self, mock_open_instance, mock_write):
        """
        Test the _write_alleles_to_sub_database function.
        """
        sequences = [SeqRecord(Seq('ATGC'), id='template')]
        _write_alleles_to_sub_database(
            sub_database='sub_database.fasta',
            sequences=sequences
        )
        mock_open_instance.assert_called_once_with(
            'sub_database.fasta', 'w', encoding='utf-8'
        )
        mock_write.assert_called_once_with(
            sequences, mock_open_instance.return_value, 'fasta'
        )

    @patch('cowbat.rmlst.run_subprocess')
    @patch('cowbat.rmlst.write_to_log_files')
    def test_create_and_run_kma_sub_index(
        self,
        mock_write_log,
        mock_run_subprocess
    ):
        """
        Test the _create_and_run_kma_sub_index function.
        """
        sample = self.metadata[0]
        mock_run_subprocess.return_value = ('output', 'error')

        _create_and_run_kma_sub_index(
            sub_database='sub_database.fasta',
            sub_database_index='sub_database_index',
            log_file=self.log_file,
            logger=self.logger,
            sample=sample
        )

        mock_run_subprocess.assert_called_once_with(
            command='kma index -i sub_database.fasta -o sub_database_index'
        )
        mock_write_log.assert_any_call(
            command='kma index -i sub_database.fasta -o sub_database_index',
            err='error',
            log_file=self.log_file,
            logger=self.logger,
            out='output',
            program='rmlst',
            sample=sample
        )

    @patch('cowbat.rmlst.run_subprocess')
    @patch('cowbat.rmlst.write_to_log_files')
    def test_create_kma_sub_command(self, _, mock_run_subprocess):
        """
        Test the _create_kma_sub_command function.
        """
        sample = self.metadata[0]
        mock_run_subprocess.return_value = ('output', 'error')

        kma_sub_command = _create_kma_sub_command(
            sub_database_index='sub_database_index',
            sample=sample
        )

        assert kma_sub_command == [
            'kma', '-ipe', 'tests/testdata/sample1.fastq', '-o',
            'sub_database_index', '-t_db', 'sub_database_index', '-t', '1',
            '-ID', '99', '-mem_mode',
        ]

    def test_get_allele_calls(self):
        """
        Test the _get_allele_calls function.
        """
        sample = self.metadata[0]
        sample.rmlst.results = {
            'BACT1': {'allele1': {'identity': 100.0, 'depth': 30.0}},
            'BACT2': {'allele2': {'identity': 100.0, 'depth': 30.0}}
        }
        allele_calls = _get_allele_calls(sample=sample)
        assert allele_calls == {'BACT1': ['allele1'], 'BACT2': ['allele2']}

    def test_parse_kma_results(self):
        """
        Test the _parse_kma_results function.
        """
        sample = self.metadata[0]
        with patch(
            'builtins.open',
            mock_open(
                read_data='head\ntemplate_0\t0.0\t0.0\t0.0\t100.0\t0.0\t0.0\t'
                '0.0\t30.0\n'
            )
        ):
            updated_sample = _parse_kma_results(
                logger=self.logger,
                sample=sample
            )
            assert updated_sample.rmlst.allele_calls == {
                'template': ['0']
            }

    @patch('cowbat.rmlst._get_rmlst_profiles')
    @patch('cowbat.rmlst._parse_kma_results')
    def test_parse_results_and_get_profiles(
        self,
        mock_parse_kma,
        mock_get_profiles
    ):
        """
        Test the _parse_results_and_get_profiles function.
        """
        mock_parse_kma.return_value = self.metadata[0]
        mock_get_profiles.return_value = self.metadata[0]
        mock_conn = MagicMock()

        _parse_results_and_get_profiles(
            conn=mock_conn,
            logger=self.logger,
            metadata=self.metadata,
            report='tests/testdata/report.tsv'
        )

        mock_parse_kma.assert_called_once_with(
            logger=self.logger,
            sample=self.metadata[0]
        )
        mock_get_profiles.assert_called_once_with(
            conn=mock_conn,
            logger=self.logger,
            report='tests/testdata/report.tsv',
            sample=self.metadata[0]
        )
