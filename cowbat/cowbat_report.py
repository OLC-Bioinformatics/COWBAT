#!/usr/bin/env python3

"""Write the final report for the full COWBAT pipeline."""

import csv
import logging
import os
from typing import Iterable

from olctools.accessoryFunctions.metadata import CustomBox

from .teacup_report import (
    LEGACY_HEADERS,
    REPORT_HEADERS,
    _format_value,
    _legacy_row,
    _sample_row,
    database_version_from_path,
    legacy_metadata_values,
)
from .version import __version__


FULL_REPORT_HEADERS = REPORT_HEADERS + (
    "ResFinderGenes",
    "AMRPhenotypes",
    "MOBReconPlasmids",
    "PhastestStatus",
    "VirulenceGenes",
)


def _full_analysis_values(*, sample: CustomBox) -> dict[str, str]:
    """Extract full-pipeline fields not present in the Teacup report."""
    resfinder = getattr(sample, "resfinder", None)
    mobrecon = getattr(sample, "mobrecon", None)
    resistance_results = getattr(resfinder, "pipelineresults", None)
    resistance_status = (
        "ND" if resistance_results is None
        else "Resistant" if resistance_results
        else "Sensitive"
    )
    return {
        **legacy_metadata_values(sample=sample),
        "ResFinderGenes": _format_value(
            getattr(resfinder, "resistance_genes", None)
        ),
        "AMR_Profile": _format_value(
            getattr(resfinder, "pipelineresults", None)
        ),
        "AMRPhenotypes": _format_value(
            getattr(resfinder, "predicted_phenotypes", None)
        ),
        "AMR Resistant/Sensitive": _format_value(
            resistance_status
        ),
        "MOBReconPlasmids": _format_value(
            getattr(mobrecon, "pipelineresults", None)
        ),
        "PlasmidProfile": _format_value(
            getattr(mobrecon, "pipelineresults", None)
        ),
        "PhastestStatus": _format_value(
            getattr(getattr(sample, "phastest", None), "status", None)
        ),
        "VirulenceGenes": _format_value(
            getattr(getattr(sample, "virulence", None), "results", None)
        ),
    }


def write_cowbat_report(
    *,
    logger: logging.Logger,
    metadata: Iterable[CustomBox],
    reference_file_path: str,
    report_path: str,
) -> list[CustomBox]:
    """Write full TSV and legacy-compatible CSV reports."""
    os.makedirs(report_path, exist_ok=True)
    metadata = list(metadata)
    database_name = database_version_from_path(
        reference_file_path=reference_file_path
    )
    date_path = os.path.join(reference_file_path, "download_date")
    try:
        with open(date_path, "r", encoding="utf-8") as date_file:
            download_date = date_file.readline().strip() or "ND"
    except OSError:
        download_date = "ND"

    tsv_path = os.path.join(report_path, "combinedMetadata.tsv")
    csv_path = os.path.join(report_path, "combinedMetadata.csv")
    with open(tsv_path, "w", newline="", encoding="utf-8") as tsv_file, \
            open(csv_path, "w", newline="", encoding="utf-8") as csv_file:
        tsv_writer = csv.writer(
            tsv_file, delimiter="\t", lineterminator="\n"
        )
        csv_writer = csv.writer(csv_file, lineterminator="\n")
        tsv_writer.writerow(FULL_REPORT_HEADERS)
        csv_writer.writerow(LEGACY_HEADERS)

        for sample in metadata:
            extra = _full_analysis_values(sample=sample)
            row = _sample_row(
                commit=__version__,
                database_name=database_name,
                download_date=download_date,
                sample=sample,
            )
            tsv_writer.writerow([
                *row,
                extra["ResFinderGenes"],
                extra["AMRPhenotypes"],
                extra["MOBReconPlasmids"],
                extra["PhastestStatus"],
                extra["VirulenceGenes"],
            ])
            csv_writer.writerow(_legacy_row(row=row, full_analysis=extra))

    logger.info("Created full COWBAT reports: %s and %s", tsv_path, csv_path)
    return metadata
