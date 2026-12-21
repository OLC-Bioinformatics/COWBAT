#!/usr/bin/env python3

"""Taxonomy stages included in the reduced Teacup pipeline."""

import logging
from typing import List

from genemethods.assemblypipeline.mash import run_mash_analyses
from olctools.accessoryFunctions.accessoryFunctions import (
    write_metadata_to_file,
)
from olctools.accessoryFunctions.metadata import CustomBox

from cowbat.sixteens import sixteens
from cowbat.sixteens_kma import sixteens_kma


def teacup_taxonomy(
    *,
    error_logger: logging.Logger,
    log_file: str,
    logger: logging.Logger,
    metadata: List[CustomBox],
    reference_file_path: str,
    report_path: str,
    threads: int,
) -> List[CustomBox]:
    """Run only Mash and 16S taxonomy analyses."""
    metadata = run_mash_analyses(
        analysis_type="mash",
        error_logger=error_logger,
        log_file=log_file,
        logger=logger,
        metadata=metadata,
        reference_file_path=reference_file_path,
        report_path=report_path,
        threads=threads,
    )
    for sample in metadata:
        mash_results = getattr(sample, 'mash', {})
        sample.general.reference_genus = getattr(
            mash_results, 'closest_refseq_genus', 'NA'
        )
    write_metadata_to_file(
        error_logger=error_logger,
        logger=logger,
        metadata=metadata,
    )
    metadata = sixteens(
        log_file=log_file,
        logger=logger,
        metadata=metadata,
        reference_file_path=reference_file_path,
        report_path=report_path,
        threads=threads,
    )
    metadata = sixteens_kma(
        log_file=log_file,
        logger=logger,
        metadata=metadata,
        reference_file_path=reference_file_path,
        report_path=report_path,
        threads=threads,
        reference_database="sixteens_refseq",
        analysis_name="sixteens_kma",
    )
    write_metadata_to_file(
        error_logger=error_logger,
        logger=logger,
        metadata=metadata,
    )
    return metadata
