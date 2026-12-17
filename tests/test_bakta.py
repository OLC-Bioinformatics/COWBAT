"""Unit tests for Bakta setup and gene-count parsing."""

# Standard library imports
import logging

# Third-party imports
from olctools.accessoryFunctions.metadata import CustomBox

# Local imports
from cowbat.bakta import (
    BAKTA_IMAGE,
    _create_attributes,
    _populate_bakta_gene_counts,
    _validate_bakta_database,
)
import pytest


def test_create_attributes_builds_docker_command(tmp_path):
    """Prepare Bakta paths and the container command for a sample."""
    database_path = tmp_path / 'references' / 'bakta' / 'db'
    database_path.mkdir(parents=True)
    (database_path / 'version.json').write_text(
        '{"major":6,"minor":0,"type":"full"}',
        encoding='utf-8',
    )
    sample = CustomBox({
        'name': 'sample1',
        'general': CustomBox(
            output_directory=str(tmp_path / 'sample1'),
            best_assembly_file='assembly.fasta',
        ),
        'commands': CustomBox(),
    })

    result = _create_attributes(
        logger=logging.getLogger('bakta'),
        metadata=[sample],
        reference_file_path=str(tmp_path / 'references'),
        sequence_path='/sequences',
    )

    assert result == [sample]
    assert sample.bakta.output_dir.endswith('/sample1/bakta')
    assert sample.bakta.docker_assembly_file == '/data/BestAssemblies/sample1.fasta'
    assert BAKTA_IMAGE in sample.commands.bakta
    assert f'-v {database_path}:/db' in sample.commands.bakta
    assert '--complete' not in sample.commands.bakta


def test_validate_bakta_database_rejects_schema_5(tmp_path):
    """Reject the old database schema used by the prior runtime."""
    database_path = tmp_path / 'db'
    database_path.mkdir()
    (database_path / 'version.json').write_text(
        '{"major":5,"minor":1,"type":"full"}',
        encoding='utf-8',
    )

    with pytest.raises(RuntimeError, match='expected full schema 6'):
        _validate_bakta_database(database_path=str(database_path))


def test_populate_bakta_gene_counts_buckets_cds_lengths(tmp_path):
    """Count CDS features into the configured length buckets."""
    output_dir = tmp_path / 'bakta'
    output_dir.mkdir()
    (output_dir / 'annotation.GFF3').write_text(
        '##gff-version 3\n'
        'contig\tBakta\tCDS\t1\t3001\t.\t+\t.\tID=long\n'
        'contig\tBakta\tCDS\t1\t1001\t.\t+\t.\tID=medium\n'
        'contig\tBakta\tCDS\t1\t501\t.\t+\t.\tID=short\n'
        'contig\tBakta\tCDS\t10\t20\t.\t+\t.\tID=tiny\n'
        'contig\tBakta\ttRNA\t1\t5000\t.\t+\t.\tID=ignored\n'
        'malformed\n'
    )
    sample = CustomBox({
        'name': 'sample1',
        'bakta': CustomBox(output_dir=str(output_dir)),
    })

    _populate_bakta_gene_counts(
        sample=sample, logger=logging.getLogger('bakta')
    )

    assert sample.bakta.predicted_genes_total == 4
    assert sample.bakta.predicted_genes_over_3000bp == 1
    assert sample.bakta.predicted_genes_over_1000bp == 1
    assert sample.bakta.predicted_genes_over_500bp == 1
    assert sample.bakta.predicted_genes_under_500bp == 1
