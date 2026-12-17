#!/usr/bin/env python3

"""
Perform genus-specific and genus-agnostic typing analyses.
"""

# Standard library imports
import logging

# Third-party imports
from olctools.accessoryFunctions.accessoryFunctions import (
    write_metadata_to_file,
)
from olctools.accessoryFunctions.metadata import CustomBox

# Local imports
from cowbat.ectyper import ectyper
from cowbat.gdcs import gdcs
from cowbat.geneseekr import geneseekr
from cowbat.mlst import mlst
from cowbat.seqsero2 import seqsero2
from cowbat.sistr import sistr


def genus_specific_typing(
    *,
    error_logger: logging.Logger,
    log_file: str,
    logger: logging.Logger,
    metadata: list[CustomBox],
    reference_file_path: str,
    report_path: str,
    threads: int,
) -> list[CustomBox]:
    """
    Perform genus-specific typing.

    Args:
        error_logger: Logger used for error messages.
        log_file: Main pipeline log file.
        logger: Logger used for status messages.
        metadata: Sample metadata objects.
        reference_file_path: Root database path.
        report_path: Combined report directory.
        threads: Number of threads available to typing analyses.

    Returns:
        Updated sample metadata.
    """
    logger.info("Starting genus-specific MLST typing")

    metadata = mlst(
        log_file=log_file,
        logger=logger,
        metadata=metadata,
        reference_file_path=reference_file_path,
        report_path=report_path,
        threads=threads,
    )

    logger.debug(
        "Writing metadata after MLST typing"
    )
    write_metadata_to_file(
        error_logger=error_logger,
        logger=logger,
        metadata=metadata,
    )
    logger.info("Starting genus-specific target mapping")

    metadata = geneseekr(
        log_file=log_file,
        logger=logger,
        metadata=metadata,
        reference_file_path=reference_file_path,
        report_path=report_path,
        threads=threads,
    )
    logger.debug(
        "Writing metadata after genus-specific target mapping"
    )

    write_metadata_to_file(
        error_logger=error_logger,
        logger=logger,
        metadata=metadata,
    )

    logger.info("Starting SISTR analyses")

    metadata = sistr(
        log_file=log_file,
        logger=logger,
        metadata=metadata,
        report_path=report_path,
        threads=threads,
    )

    logger.debug(
        "Writing metadata after SISTR analyses"
    )

    write_metadata_to_file(
        error_logger=error_logger,
        logger=logger,
        metadata=metadata,
    )

    logger.info("Starting SeqSero2 analyses")

    metadata = seqsero2(
        log_file=log_file,
        logger=logger,
        metadata=metadata,
        report_path=report_path,
        threads=threads,
    )

    logger.debug(
        "Writing metadata after SeqSero2 analyses"
    )

    write_metadata_to_file(
        error_logger=error_logger,
        logger=logger,
        metadata=metadata,
    )

    logger.info("Starting ECtyper analyses")

    metadata = ectyper(
        log_file=log_file,
        logger=logger,
        metadata=metadata,
        report_path=report_path,
        threads=threads,
    )

    logger.debug(
        "Writing metadata after ECtyper analyses"
    )

    write_metadata_to_file(
        error_logger=error_logger,
        logger=logger,
        metadata=metadata,
    )

    logger.info("Starting GDCS calculations")

    metadata = gdcs(
        logger=logger,
        metadata=metadata,
        reference_file_path=reference_file_path,
        report_path=report_path,
    )

    logger.debug(
        "Writing metadata after GDCS calculations"
    )

    write_metadata_to_file(
        error_logger=error_logger,
        logger=logger,
        metadata=metadata,
    )

    return metadata
