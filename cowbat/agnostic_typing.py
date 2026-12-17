#!/usr/env/python3

"""
Collection of functions to performing typing on bacterial sequences
"""

# Standard imports
import logging
import os
from typing import List

# Third-party imports
from olctools.accessoryFunctions.accessoryFunctions import (
    write_metadata_to_file
)
from olctools.accessoryFunctions.metadata import CustomBox

# Local imports
from cowbat.mobrecon import mobrecon
from cowbat.phastest import phastest
from cowbat.resfinder import resfinder
from cowbat.rmlst import rmlst
from cowbat.virulence import virulence

__author__ = 'adamkoziol'


def agnostic_typing(
    error_logger: logging.Logger,
    log_file: str,
    logger: logging.Logger,
    metadata: List[CustomBox],
    reference_file_path: str,
    report_path: str,
    threads: int
) -> List[CustomBox]:
    """
    Perform genus-specific and agnostic typing of bacterial sequences

    Args:
        error_logger (logging.Logger): Logger for recording errors.
        log_file (str): Path to the log file.
        logger (logging.Logger): Logger for recording information.
        metadata (List[CustomBox]): List of metadata objects for the samples.
        reference_file_path (str): Path to the reference database.
        report_path (str): Path to save the report.
        threads (int): Number of threads to use for the analyses

    Returns:
        List[CustomBox]: Updated metadata after all processing steps.

    Raises:
        IOError: If there is an issue with file operations.
        RuntimeError: If there is an issue with the assembly or quality
            analyses.
    """
    logger.debug("Starting rMLST typing")
    metadata = rmlst(
        log_file=log_file,
        logger=logger,
        metadata=metadata,
        reference_file_path=reference_file_path,
        report_path=report_path,
        threads=threads
    )

    logger.debug("Writing metadata to file after rMLST typing")

    # Write the metadata to file
    write_metadata_to_file(
        error_logger=error_logger,
        logger=logger,
        metadata=metadata
    )

    logger.info("Starting ResFinder analyses")

    metadata = resfinder(
        log_file=log_file,
        logger=logger,
        metadata=metadata,
        reference_file_path=reference_file_path,
        report_path=report_path,
        threads=threads,
    )

    logger.debug(
        "Writing metadata after ResFinder analyses"
    )

    write_metadata_to_file(
        error_logger=error_logger,
        logger=logger,
        metadata=metadata,
    )

    logger.info("Starting MOB-recon analyses")

    metadata = mobrecon(
        log_file=log_file,
        logger=logger,
        metadata=metadata,
        reference_file_path=reference_file_path,
        report_path=report_path,
        threads=threads,
        database_path=os.path.join(reference_file_path, "mob_suite"),
    )

    logger.debug(
        "Writing metadata after MOB-recon analyses"
    )

    write_metadata_to_file(
        error_logger=error_logger,
        logger=logger,
        metadata=metadata,
    )

    logger.info("Starting PHASTEST analyses")

    metadata = phastest(
        log_file=log_file,
        logger=logger,
        metadata=metadata,
        report_path=report_path,
        threads=threads,
        phastest_app_path=os.environ.get(
            "COWBAT_PHASTEST_APP_PATH",
            "/docker/phastest/phastest-app-docker",
        ),
        compose_path=os.environ.get(
            "COWBAT_PHASTEST_COMPOSE_PATH",
            "/docker/phastest/docker-compose.yml",
        ),
    )

    logger.debug(
        "Writing metadata after PHASTEST analyses"
    )

    write_metadata_to_file(
        error_logger=error_logger,
        logger=logger,
        metadata=metadata,
    )

    logger.info("Starting virulence analyses")
    metadata = virulence(
        log_file=log_file,
        logger=logger,
        metadata=metadata,
        reference_file_path=reference_file_path,
        report_path=report_path,
        threads=threads,
    )

    write_metadata_to_file(
        error_logger=error_logger,
        logger=logger,
        metadata=metadata,
    )

    return metadata
