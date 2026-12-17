#!/usr/bin/env python3

"""Agnostic typing stages included in the reduced Teacup pipeline."""

import logging
from typing import List

from olctools.accessoryFunctions.accessoryFunctions import (
    write_metadata_to_file,
)
from olctools.accessoryFunctions.metadata import CustomBox

from cowbat.rmlst import rmlst


def teacup_agnostic_typing(
    *,
    error_logger: logging.Logger,
    log_file: str,
    logger: logging.Logger,
    metadata: List[CustomBox],
    reference_file_path: str,
    report_path: str,
    threads: int,
) -> List[CustomBox]:
    """Run only rMLST in the Teacup agnostic-typing stage."""
    metadata = rmlst(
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
