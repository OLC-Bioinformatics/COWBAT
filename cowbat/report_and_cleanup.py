#! /usr/bin/env python3

"""
Write the final reports and clean up intermediate files for the pipeline.
"""

# Local imports
from cowbat.teacup_cleanup import cleanup_intermediate_files
from cowbat.teacup_report import write_teacup_report
from cowbat.cowbat_report import write_cowbat_report
from cowbat.teacup_version import __version__


def report_and_cleanup(
    *,  # Enforce keyword-only arguments
    logger,
    metadata,
    reference_file_path,
    report_path,
    teacup: bool = False
):
    """
    Write the final reports and clean up intermediate files for the pipeline.

    Args:
        logger: Logger for general messages.
        metadata: List of metadata sample objects.
        reference_file_path: Path to the reference file directory.
        report_path: Path to the report directory.
        teacup: Boolean indicating whether the pipeline is being run in
        TEACUP mode.

    Returns:
        None
    """
    if teacup:
        write_teacup_report(
            commit=__version__,
            logger=logger,
            metadata=metadata,
            reference_file_path=reference_file_path,
            report_path=report_path,
        )
    else:
        write_cowbat_report(
            logger=logger,
            metadata=metadata,
            reference_file_path=reference_file_path,
            report_path=report_path,
        )
    cleanup_intermediate_files(logger=logger, metadata=metadata)
