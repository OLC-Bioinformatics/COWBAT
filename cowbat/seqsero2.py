#!/usr/bin/env python3

"""Run SeqSero2 read-based serotype prediction for Salmonella samples."""

from __future__ import annotations

import csv
import logging
import os
import re
import shlex
from typing import Any

from olctools.accessoryFunctions.accessoryFunctions import run_subprocess
from olctools.accessoryFunctions.metadata import CustomBox

from cowbat.methods import write_to_log_files


SEQSERO2_HEADERS = (
    "Sample",
    "Status",
    "OAntigenPrediction",
    "H1AntigenPrediction",
    "H2AntigenPrediction",
    "PredictedSubspecies",
    "PredictedAntigenicProfile",
    "PredictedSerotype",
    "Note",
    "Reason",
)

FIELD_ALIASES = {
    "o_antigen_prediction": "o_antigen_prediction",
    "h1_antigen_prediction_flic": "h1_antigen_prediction",
    "h1_antigen_prediction": "h1_antigen_prediction",
    "h2_antigen_prediction_fljb": "h2_antigen_prediction",
    "h2_antigen_prediction": "h2_antigen_prediction",
    "predicted_subspecies": "predicted_subspecies",
    "predicted_antigenic_profile": "predicted_antigenic_profile",
    "predicted_serotype": "predicted_serotype",
    "note": "note",
}

REPORT_FIELDS = (
    ("o_antigen_prediction", "OAntigenPrediction"),
    ("h1_antigen_prediction", "H1AntigenPrediction"),
    ("h2_antigen_prediction", "H2AntigenPrediction"),
    ("predicted_subspecies", "PredictedSubspecies"),
    ("predicted_antigenic_profile", "PredictedAntigenicProfile"),
    ("predicted_serotype", "PredictedSerotype"),
    ("note", "Note"),
)


def seqsero2(
    *,
    log_file: str,
    logger: logging.Logger,
    metadata: list[CustomBox],
    report_path: str,
    threads: int,
) -> list[CustomBox]:
    """Run SeqSero2 on trimmed reads and write a run-level TSV report."""
    if threads < 1:
        raise ValueError(
            f"SeqSero2 threads must be at least one; received {threads}."
        )

    os.makedirs(report_path, exist_ok=True)
    combined_report = os.path.join(report_path, "seqsero.tsv")
    if os.path.isfile(combined_report):
        os.remove(combined_report)

    report_rows: list[list[str]] = []
    for sample in metadata:
        try:
            row = _process_sample(
                log_file=log_file,
                logger=logger,
                sample=sample,
                threads=threads,
            )
        except (
            FileNotFoundError,
            OSError,
            RuntimeError,
            TypeError,
            ValueError,
        ) as exc:
            logger.exception(
                "SeqSero2 analysis failed for sample %s",
                sample.name,
            )
            if not sample.key_exists("seqsero2"):
                sample.seqsero2 = CustomBox()
            sample.seqsero2.status = "failed"
            sample.seqsero2.error = str(exc)
            row = _report_row(sample=sample)
        report_rows.append(row)

    _write_combined_report(
        report=combined_report,
        rows=report_rows,
    )
    return metadata


def _process_sample(
    *,
    log_file: str,
    logger: logging.Logger,
    sample: CustomBox,
    threads: int,
) -> list[str]:
    """Run SeqSero2 for one Salmonella sample, or record why it was skipped."""
    reference_genus = _get_reference_genus(sample=sample)
    if reference_genus.casefold() != "salmonella":
        _skip_sample(
            logger=logger,
            reason=(
                "SeqSero2 is restricted to Salmonella samples; reference "
                f"genus was {reference_genus or 'unavailable'}."
            ),
            sample=sample,
        )
        return _report_row(sample=sample)

    read_files = _get_read_files(sample=sample)
    if not read_files:
        _skip_sample(
            logger=logger,
            reason="No trimmed/corrected read FASTQ files were available.",
            sample=sample,
        )
        return _report_row(sample=sample)

    for read_file in read_files:
        if not os.path.isfile(read_file) or os.path.getsize(read_file) == 0:
            raise FileNotFoundError(
                f"SeqSero2 input FASTQ is missing or empty: {read_file}"
            )

    _set_metadata_attributes(
        read_files=read_files,
        sample=sample,
    )

    read_type = "2" if len(read_files) == 2 else "3"
    sample.commands.seqsero2 = [
        "SeqSero2_package.py",
        "-m",
        "a",
        "-p",
        str(threads),
        "-t",
        read_type,
        "-i",
        *read_files,
        "-d",
        sample.seqsero2.output_dir,
    ]

    _run_seqsero2_command(
        log_file=log_file,
        logger=logger,
        sample=sample,
    )
    result = _parse_seqsero2_result(
        result_file=sample.seqsero2.result_file,
    )
    _store_result(
        result=result,
        sample=sample,
    )
    sample.seqsero2.status = "complete"
    sample.seqsero2.error = ""
    _write_sample_report(
        report=sample.seqsero2.report,
        row=_report_row(sample=sample),
    )

    logger.info(
        "SeqSero2 result for sample %s: serotype=%s",
        sample.name,
        sample.seqsero2.predicted_serotype,
    )
    return _report_row(sample=sample)


def _set_metadata_attributes(
    *,
    read_files: list[str],
    sample: CustomBox,
) -> None:
    """Create per-sample SeqSero2 metadata and output paths."""
    if not sample.key_exists("seqsero2"):
        sample.seqsero2 = CustomBox()
    if not sample.key_exists("commands"):
        sample.commands = CustomBox()

    sample.seqsero2.read_files = read_files
    sample.seqsero2.output_dir = os.path.join(
        sample.general.output_directory,
        "seqsero2",
    )
    os.makedirs(sample.seqsero2.output_dir, exist_ok=True)
    sample.seqsero2.result_file = os.path.join(
        sample.seqsero2.output_dir,
        "SeqSero_result.txt",
    )
    sample.seqsero2.report = os.path.join(
        sample.seqsero2.output_dir,
        f"{sample.name}.tsv",
    )
    sample.seqsero2.status = "prepared"


def _run_seqsero2_command(
    *,
    log_file: str,
    logger: logging.Logger,
    sample: CustomBox,
) -> None:
    """Run SeqSero2 unless its expected result file already exists."""
    if os.path.isfile(sample.seqsero2.result_file):
        logger.info(
            "Reusing existing SeqSero2 result for sample %s: %s",
            sample.name,
            sample.seqsero2.result_file,
        )
        return

    command = sample.commands.seqsero2
    command_text = " ".join(command)
    logger.debug(
        "SeqSero2 command for sample %s: %s",
        sample.name,
        command_text,
    )

    out, err = run_subprocess(command=shlex.join(command))
    write_to_log_files(
        command=command_text,
        err=err,
        log_file=log_file,
        logger=logger,
        out=out,
        program="SeqSero2",
        sample=sample,
    )

    if not os.path.isfile(sample.seqsero2.result_file):
        raise FileNotFoundError(
            "SeqSero2 completed without producing the expected result file: "
            f"{sample.seqsero2.result_file}"
        )


def _parse_seqsero2_result(*, result_file: str) -> dict[str, str]:
    """Parse SeqSero2's tab-delimited text result."""
    result: dict[str, str] = {}
    with open(result_file, "r", encoding="utf-8") as result_handle:
        for line in result_handle:
            stripped = line.strip()
            if not stripped:
                continue
            if stripped.casefold().startswith("note:"):
                result["note"] = _normalize_result_value(
                    stripped.partition(":")[2]
                )
                continue

            columns = stripped.split("\t", maxsplit=1)
            if len(columns) != 2:
                continue
            field_name = re.sub(
                r"[^a-z0-9]+",
                "_",
                columns[0].strip().casefold(),
            ).strip("_")
            result_field = FIELD_ALIASES.get(field_name)
            if result_field:
                result[result_field] = _normalize_result_value(columns[1])

    if not result:
        raise ValueError(
            f"SeqSero2 result contains no recognized fields: {result_file}"
        )
    if "predicted_serotype" not in result:
        raise ValueError(
            "SeqSero2 result does not contain a predicted serotype: "
            f"{result_file}"
        )
    return result


def _store_result(
    *,
    result: dict[str, str],
    sample: CustomBox,
) -> None:
    """Store parsed SeqSero2 values in sample metadata."""
    sample.seqsero2.result = result
    for attribute, _header in REPORT_FIELDS:
        setattr(
            sample.seqsero2,
            attribute,
            _normalize_result_value(result.get(attribute, "NA")),
        )


def _report_row(*, sample: CustomBox) -> list[str]:
    """Return one SeqSero2 run-report row for a sample."""
    seqsero_data = getattr(sample, "seqsero2", None)
    row = [
        _normalize_result_value(sample.name),
        _normalize_result_value(
            getattr(seqsero_data, "status", "skipped")
        ),
    ]
    for attribute, _header in REPORT_FIELDS:
        row.append(
            _normalize_result_value(
                getattr(seqsero_data, attribute, "NA")
            )
        )
    row.append(
        _normalize_result_value(
            getattr(seqsero_data, "reason", "NA")
        )
    )
    return row


def _get_read_files(*, sample: CustomBox) -> list[str]:
    """Return one single-end or two paired-end trimmed FASTQ paths."""
    value = getattr(
        getattr(sample, "general", None),
        "trimmed_corrected_fastq_files",
        None,
    )
    if value is None:
        return []
    if isinstance(value, (str, os.PathLike)):
        values = [value]
    elif isinstance(value, (list, tuple)):
        values = list(value)
    else:
        raise TypeError(
            "SeqSero2 trimmed read paths must be a path or a list of paths; "
            f"received {type(value).__name__}."
        )

    read_files: list[str] = []
    for read_file in values:
        if read_file is None:
            continue
        if not isinstance(read_file, (str, os.PathLike)):
            raise TypeError(
                "SeqSero2 read paths must be strings or path-like objects; "
                f"received {type(read_file).__name__}."
            )
        normalized_path = os.fspath(read_file).strip()
        if not normalized_path or normalized_path.casefold() in {
            "na",
            "none",
            "false",
        }:
            continue
        read_files.append(os.path.abspath(normalized_path))
    if len(read_files) > 2:
        raise ValueError(
            "SeqSero2 supports one single-end or two paired-end FASTQ files; "
            f"received {len(read_files)} paths for sample {sample.name}."
        )
    return read_files


def _get_reference_genus(*, sample: CustomBox) -> str:
    """Extract the sample reference genus using current and legacy fields."""
    if hasattr(sample, "general"):
        for attribute in ("reference_genus", "referencegenus"):
            value = getattr(sample.general, attribute, "")
            if value:
                return str(value).strip()
        for attribute in ("closest_refseq_genus", "closestrefseqgenus"):
            value = getattr(sample.general, attribute, "")
            if value:
                return str(value).strip()
    return str(getattr(sample, "general_reference_genus", "") or "").strip()


def _normalize_result_value(value: Any) -> str:
    """Convert result fields into deterministic, TSV-safe strings."""
    if value is None:
        return "NA"
    if isinstance(value, (dict, list, tuple, set)):
        value = str(value)
    normalized = str(value).replace("\t", " ").replace("\r", " ")
    normalized = normalized.replace("\n", " ").strip()
    return normalized if normalized else "NA"


def _write_sample_report(
    *,
    report: str,
    row: list[str],
) -> None:
    """Write one sample-specific SeqSero2 TSV report."""
    with open(report, "w", newline="", encoding="utf-8") as report_handle:
        writer = csv.writer(report_handle, delimiter="\t", lineterminator="\n")
        writer.writerow(SEQSERO2_HEADERS)
        writer.writerow(row)


def _write_combined_report(
    *,
    report: str,
    rows: list[list[str]],
) -> None:
    """Write the run-level SeqSero2 TSV report."""
    with open(report, "w", newline="", encoding="utf-8") as report_handle:
        writer = csv.writer(report_handle, delimiter="\t", lineterminator="\n")
        writer.writerow(SEQSERO2_HEADERS)
        writer.writerows(rows)


def _skip_sample(
    *,
    logger: logging.Logger,
    reason: str,
    sample: CustomBox,
) -> None:
    """Record that SeqSero2 was intentionally skipped for a sample."""
    logger.info(
        "Skipping SeqSero2 for sample %s: %s",
        sample.name,
        reason,
    )
    if not sample.key_exists("seqsero2"):
        sample.seqsero2 = CustomBox()
    sample.seqsero2.status = "skipped"
    sample.seqsero2.reason = reason


__all__ = ["seqsero2"]
