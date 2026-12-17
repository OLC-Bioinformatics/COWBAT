"""Tests for final report selection and cleanup dispatch."""

from unittest.mock import patch

from cowbat.report_and_cleanup import report_and_cleanup


def test_report_and_cleanup_selects_teacup_report():
    """Teacup mode writes the Teacup report and always cleans up."""
    with patch('cowbat.report_and_cleanup.write_teacup_report') as teacup, \
            patch('cowbat.report_and_cleanup.write_cowbat_report') as full, \
            patch(
                'cowbat.report_and_cleanup.cleanup_intermediate_files'
            ) as cleanup:
        report_and_cleanup(
            logger='logger', metadata=['sample'], reference_file_path='/db',
            report_path='/reports', teacup=True,
        )

    teacup.assert_called_once()
    full.assert_not_called()
    cleanup.assert_called_once_with(logger='logger', metadata=['sample'])


def test_report_and_cleanup_selects_full_report():
    """Full mode writes the full report and always cleans up."""
    with patch('cowbat.report_and_cleanup.write_teacup_report') as teacup, \
            patch('cowbat.report_and_cleanup.write_cowbat_report') as full, \
            patch(
                'cowbat.report_and_cleanup.cleanup_intermediate_files'
            ) as cleanup:
        report_and_cleanup(
            logger='logger', metadata=['sample'], reference_file_path='/db',
            report_path='/reports', teacup=False,
        )

    teacup.assert_not_called()
    full.assert_called_once()
    cleanup.assert_called_once_with(logger='logger', metadata=['sample'])
