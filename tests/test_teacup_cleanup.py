"""Tests for safe cleanup of pipeline intermediates."""

import logging

from olctools.accessoryFunctions.metadata import CustomBox

from cowbat.teacup_cleanup import cleanup_intermediate_files


def test_cleanup_preserves_declared_inputs_and_corrected_reads(tmp_path):
    """Remove transient FASTQs without deleting original source reads."""
    output = tmp_path / 'sample'
    output.mkdir()
    original = output / 'original.fastq.gz'
    original.write_text('input')
    transient = output / 'trimmed.fastq.gz'
    transient.write_text('intermediate')
    corrected = output / 'trimmed_corrected_R1.fastq.gz'
    corrected.write_text('corrected')
    bam = output / 'mapping.bam'
    bam.write_text('alignment')
    sample = CustomBox({
        'general': {
            'output_directory': str(output),
            'fastq_files': [str(original)],
        },
    })

    cleanup_intermediate_files(
        logger=logging.getLogger('cleanup'), metadata=[sample]
    )

    assert original.exists()
    assert corrected.exists()
    assert not transient.exists()
    assert not bam.exists()
