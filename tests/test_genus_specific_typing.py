"""Unit tests for Teacup genus-specific typing orchestration."""

# Standard library imports
import logging
from unittest.mock import patch

# Third-party imports
from olctools.accessoryFunctions.metadata import CustomBox

# Local imports
from cowbat.genus_specific_typing import genus_specific_typing


def _sample():
    """Create the minimal metadata object used by the orchestration test."""
    return CustomBox({'name': 'sample1'})


def test_genus_specific_typing_runs_stages_and_returns_metadata():
    """Return updated metadata for the pipeline's final report stage."""
    metadata = [_sample()]
    stage_metadata = [
        [CustomBox({'name': 'mlst'})],
        [CustomBox({'name': 'geneseekr'})],
        [CustomBox({'name': 'sistr'})],
        [CustomBox({'name': 'seqsero2'})],
        [CustomBox({'name': 'ectyper'})],
        [CustomBox({'name': 'gdcs'})],
    ]
    with patch('cowbat.genus_specific_typing.mlst') as mock_mlst, \
            patch(
                'cowbat.genus_specific_typing.geneseekr'
            ) as mock_geneseekr, \
            patch('cowbat.genus_specific_typing.sistr') as mock_sistr, \
            patch(
                'cowbat.genus_specific_typing.seqsero2'
            ) as mock_seqsero2, \
            patch(
                'cowbat.genus_specific_typing.ectyper'
            ) as mock_ectyper, \
            patch('cowbat.genus_specific_typing.gdcs') as mock_gdcs, \
            patch(
                'cowbat.genus_specific_typing.write_metadata_to_file'
            ) as mock_write, \
            patch('builtins.quit', side_effect=AssertionError) as mock_quit:
        for mock_stage, result in zip(
            (
                mock_mlst, mock_geneseekr, mock_sistr,
                mock_seqsero2, mock_ectyper, mock_gdcs
            ),
                stage_metadata
        ):
            mock_stage.return_value = result

        result = genus_specific_typing(
            error_logger=logging.getLogger('error'),
            log_file='pipeline.log',
            logger=logging.getLogger('pipeline'),
            metadata=metadata,
            reference_file_path='/references',
            report_path='/reports',
            threads=4,
        )

    assert [mock.call_count for mock in (
        mock_mlst, mock_geneseekr, mock_sistr, mock_seqsero2,
        mock_ectyper, mock_gdcs
    )] == [1] * 6
    assert mock_write.call_count == 6
    assert result is stage_metadata[-1]
    mock_quit.assert_not_called()


def test_genus_specific_typing_propagates_stage_failure():
    """Do not run later typing or finalization after an MLST failure."""
    with patch(
        'cowbat.genus_specific_typing.mlst',
        side_effect=RuntimeError('MLST failed'),
    ) as mock_mlst, patch(
        'cowbat.genus_specific_typing.geneseekr'
    ) as mock_geneseekr:
        try:
            genus_specific_typing(
                error_logger=logging.getLogger('error'),
                log_file='pipeline.log',
                logger=logging.getLogger('pipeline'),
                metadata=[_sample()],
                reference_file_path='/references',
                report_path='/reports',
                threads=4,
            )
        except RuntimeError as exc:
            assert str(exc) == 'MLST failed'

    mock_mlst.assert_called_once()
    mock_geneseekr.assert_not_called()