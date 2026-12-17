#!/usr/env/python3

"""
Collection of functions to assemble bacterial genomes
"""

# Standard imports
import logging
from typing import List

# Third-party imports
from olctools.accessoryFunctions.accessoryFunctions import (
    write_metadata_to_file
)
from olctools.accessoryFunctions.metadata import CustomBox

# Local imports
from cowbat.assembly_evaluation import AssemblyEvaluation
from cowbat.bakta import bakta
from cowbat.skesa import Skesa

__author__ = 'adamkoziol'


def assemble(
    error_logger: logging.Logger,
    log_file: str,
    logger: logging.Logger,
    metadata: List[CustomBox],
    reference_file_path: str,
    report_path: str,
    sequence_path: str,
    threads: int
) -> List[CustomBox]:
    """
    Assemble genomes and perform basic quality analyses.

    This function orchestrates the genome assembly process, performs quality
    analyses, and detects open reading frames (ORFs). It updates the metadata
    at each step and writes it to a file.

    Args:
        error_logger (logging.Logger): Logger for recording errors.
        log_file (str): Path to the log file.
        logger (logging.Logger): Logger for recording information.
        metadata (List[CustomBox]): List of metadata objects for the samples.
        reference_file_path (str): Path to the reference database.
        report_path (str): Path to save the report.
        sequence_path (str): Path to the sequence files.
        threads (int): Number of threads to use for processing.

    Returns:
        List[CustomBox]: Updated metadata after all processing steps.

    Raises:
        IOError: If there is an issue with file operations.
        RuntimeError: If there is an issue with the assembly or quality
            analyses.
    """
    try:
        logger.debug("Starting genome assembly with SKESA")
        # Assemble genomes
        assembly = Skesa(
            log_file=log_file,
            logger=logger,
            metadata=metadata,
            report_path=report_path,
            sequence_path=sequence_path,
            threads=threads
        )
        metadata = assembly.main()

        logger.debug("Writing metadata to file after SKESA assembly")
        # Write the metadata to file
        write_metadata_to_file(
            error_logger=error_logger,
            logger=logger,
            metadata=metadata
        )

        logger.debug("Starting assembly evaluation with AssemblyEvaluation")
        # Calculate assembly metrics on raw assemblies
        qual = AssemblyEvaluation(
            log_file=log_file,
            logger=logger,
            metadata=metadata,
            sequence_path=sequence_path,
            threads=threads
        )
        metadata = qual.main()

        logger.debug("Writing metadata to file after assembly evaluation")
        # Write the metadata to file
        write_metadata_to_file(
            error_logger=error_logger,
            logger=logger,
            metadata=metadata
        )

        logger.debug("Starting Bakta analyses")
        # Run Bakta analyses
        metadata = bakta(
            log_file=log_file,
            logger=logger,
            metadata=metadata,
            reference_file_path=reference_file_path,
            sequence_path=sequence_path,
        )

        logger.debug("Writing metadata to file after Bakta analyses")
        # Write the metadata to file
        write_metadata_to_file(
            error_logger=error_logger,
            logger=logger,
            metadata=metadata
        )

        return metadata

    except (IOError, OSError) as file_error:
        error_logger.error("File operation error: %s", file_error)
        raise
    except RuntimeError as runtime_error:
        error_logger.error(
            "Runtime error during processing: %s", runtime_error
        )
        raise
    except Exception as exc:
        error_logger.error("An unexpected error occurred: %s", exc)
        raise
